#include "fsimple.h"

static void workspace_free(simple_workspace_t *ws)
{
    free(ws->grad_phi_f);

    free(ws->phi_hr_f);
    free(ws->phi_f);

    free(ws->D_f);
    free(ws->D_c);

    *ws = (simple_workspace_t){0};
}

static void workspace_allocate(simple_workspace_t *ws, const size_t nfaces, const size_t ncells)
{
    ws->grad_phi_f = fcalloc(nfaces, sizeof(vec3));

    ws->phi_hr_f = fcalloc(nfaces, sizeof(double));
    ws->phi_f = fcalloc(nfaces, sizeof(double));

    ws->D_f = fcalloc(nfaces, sizeof(double));
    ws->D_c = fcalloc(ncells, sizeof(double));

    ws->m_dot_corr = fcalloc(nfaces, sizeof(double));
    ws->grad_p_prime = fcalloc(ncells, sizeof(vec3));
}

static void fields_free(simple_fields_t *f)
{
    free(f->u);
    free(f->v);
    free(f->w);
    free(f->p);
    free(f->m_dot);
    free(f->p_prime);

    free(f->grad_u);
    free(f->grad_v);
    free(f->grad_w);

    *f = (simple_fields_t){0};
}

static void fields_allocate(simple_fields_t *f, size_t ncells, size_t nfaces)
{
    f->u = fcalloc(ncells, sizeof(double));
    f->v = fcalloc(ncells, sizeof(double));
    f->w = fcalloc(ncells, sizeof(double));
    f->p = fcalloc(ncells, sizeof(double));
    f->p_prime = fcalloc(ncells, sizeof(double));
    f->m_dot = fcalloc(nfaces, sizeof(double));

    f->grad_u = fcalloc(ncells, sizeof(vec3));
    f->grad_v = fcalloc(ncells, sizeof(vec3));
    f->grad_w = fcalloc(ncells, sizeof(vec3));
    f->grad_p = fcalloc(ncells, sizeof(vec3));
}

static void matrices_free(double *M, double **B)
{
    free(M);

    for (int i = 0; i < 3; i++)
        free(B[i]);
    free(B);
}

static void matrices_allocate(double **M, double ***B, size_t ncells)
{
    (*M) = fcalloc(ncells * ncells, sizeof(double));
    (*B) = fcalloc(3, sizeof(double *));
    for (int i = 0; i < 3; i++)
    {
        (*B)[i] = fcalloc(ncells, sizeof(double));
    }
}

static void fields_initialize(simple_fields_t *fields, initial_conditions_t *ic, size_t ncells)
{
    for (size_t c = 0; c < ncells; c++)
    {
        fields->u[c] = ic->u[c].x;
        fields->v[c] = ic->u[c].y;
        fields->w[c] = ic->u[c].z;
        fields->p[c] = ic->p[c];
    }
}

simple_solver_t *simple_create(const mesh_t *mesh, const simple_scene_t *scene, const solver_config_t *cfg)
{
    simple_solver_t *s = fcalloc(1, sizeof(*s));

    s->mesh = mesh;
    s->scene = scene;
    s->cfg = cfg;

    fields_allocate(&s->fields, mesh->ncells, mesh->nfaces);
    workspace_allocate(&s->ws, mesh->nfaces, mesh->ncells);
    matrices_allocate(&s->M, &s->B, mesh->ncells);

    return s;
}

void simple_free(simple_solver_t *solver)
{
    fields_free(&solver->fields);
    workspace_free(&solver->ws);
    matrices_free(solver->M, solver->B);

    free(solver);
}

static void solution_build(simple_fields_t *f, solution_t *sol)
{
}

static void vel_grad_interpol(simple_solver_t *solver, vec3 *grad_c, size_t face_idx, cartisian_direction_t e)
{
    const mesh_t *m = solver->mesh;

    size_t o_idx = m->owner[face_idx];

    if (face_idx < m->n_internal_faces)
    {
        size_t n_idx = m->neighbour[face_idx];

        vec3 d1 = vec3_sub(m->face_centers[face_idx], m->cell_centers[o_idx]);
        vec3 d2 = vec3_sub(m->face_centers[face_idx], m->cell_centers[n_idx]);
        double g = vec3_interpol_coef_calculate(d1, d2);
        solver->ws.grad_phi_f[face_idx] = vec3_linear_interpol(grad_c[o_idx], grad_c[n_idx], g);
        return;
    }
    for (size_t b = 0; b < solver->scene->nbounds; b++)
    {
        boundary_condition_t *bc = &solver->scene->bc[b];
        if (face_idx < bc->start_face || face_idx >= bc->end_face)
            continue;

        if (!(bc->bc_type_flags & FIXED_VELOCITY_GRADIENT))
        {
            solver->ws.grad_phi_f[face_idx] = grad_c[o_idx];
            continue;
        }

        switch (e)
        {
        case X:
            solver->ws.grad_phi_f[face_idx] = bc->value.grad_u[0];
            break;
        case Y:
            solver->ws.grad_phi_f[face_idx] = bc->value.grad_u[1];
            break;
        case Z:
            solver->ws.grad_phi_f[face_idx] = bc->value.grad_u[2];
            ;
            break;
        }
    }
}

static vec3 boundary_condition_vel(simple_fields_t *f, boundary_condition_t *bc, size_t owner_idx)
{
    if (bc->bc_type_flags & FIXED_VELOCITY)
        return bc->value.u;

    return (vec3){.x = f->u[owner_idx], .y = f->v[owner_idx], .z = f->w[owner_idx]};
}

static double boundary_condition_pressure(simple_fields_t *f, boundary_condition_t *bc, size_t owner_idx)
{
    if (bc->bc_type_flags & FIXED_PRESSURE)
        return bc->value.p;

    return f->p[owner_idx];
}

static double boundary_condition_p_prime(simple_fields_t *f, boundary_condition_t *bc, size_t owner_idx)
{
    if (bc->bc_type_flags & FIXED_PRESSURE)
        return bc->value.p;

    return f->p_prime[owner_idx];
}

static void vel_interpol(simple_solver_t *solver, vec3 *grad_phi, double *phi, size_t face_idx, cartisian_direction_t e)
{
    const mesh_t *m = solver->mesh;
    size_t o_idx = m->owner[face_idx];

    if (face_idx < m->n_internal_faces)
    {
        size_t n_idx = m->neighbour[face_idx];

        vec3 e = vec3_dmul(1 / vec3_mag(m->E_f[face_idx]), m->E_f[face_idx]);
        vec3 d_cf = vec3_dmul(m->d_cf[o_idx], e);
        solver->ws.phi_hr_f[face_idx] = phi[o_idx] + 0.5 * vec3_dot(vec3_sum(grad_phi[o_idx], grad_phi[n_idx]), d_cf);

        if (solver->fields.m_dot[face_idx] > 0)
            solver->ws.phi_f[face_idx] = phi[o_idx];
        else
            solver->ws.phi_f[face_idx] = phi[n_idx];

        return;
    }
    boundary_condition_t *bc;

    for (size_t b = 0; b < solver->scene->nbounds; b++)
    {
        boundary_condition_t *bc = &solver->scene->bc[b];
        if (face_idx < bc->start_face || face_idx >= bc->end_face)
            continue;

        if (!(bc->bc_type_flags & FIXED_VELOCITY))
        {
            solver->ws.phi_hr_f[face_idx] = phi[o_idx];
            solver->ws.phi_f[face_idx] = phi[o_idx];
            break;
        }

        switch (e)
        {
        case X:
            solver->ws.phi_hr_f[face_idx] = bc->value.u.x;
            solver->ws.phi_f[face_idx] = bc->value.u.x;
            break;
        case Y:
            solver->ws.phi_hr_f[face_idx] = bc->value.u.y;
            solver->ws.phi_f[face_idx] = bc->value.u.y;
            break;
        case Z:
            solver->ws.phi_hr_f[face_idx] = bc->value.u.z;
            solver->ws.phi_f[face_idx] = bc->value.u.z;
            break;
        }
        break;
    }
}

static void gradients_calculate(simple_solver_t *solver)
{
    const mesh_t *m = solver->mesh;
    simple_fields_t *f = &solver->fields;

    for (size_t c = 0; c < m->ncells; c++)
    {
        size_t n_lfaces = m->nfaces_in_cell[c];

        double lp[n_lfaces], lu[n_lfaces], lv[n_lfaces], lw[n_lfaces];
        vec3 ls_f[n_lfaces];

        for (size_t lf = 0; lf < n_lfaces; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf], o_idx = m->owner[f_idx];

            ls_f[lf] = m->S_f[f_idx];

            if (f_idx < m->n_internal_faces)
            {
                size_t n_idx = m->neighbour[f_idx];

                vec3 d1 = vec3_sub(m->face_centers[f_idx], m->cell_centers[o_idx]);
                vec3 d2 = vec3_sub(m->face_centers[f_idx], m->cell_centers[n_idx]);

                double g = vec3_interpol_coef_calculate(d1, d2);

                lu[lf] = linear_interpol(f->u[c], f->u[n_idx], g);
                lv[lf] = linear_interpol(f->v[c], f->v[n_idx], g);
                lw[lf] = linear_interpol(f->w[c], f->w[n_idx], g);
                lp[lf] = linear_interpol(f->p[c], f->p[n_idx], g);
                continue;
            }

            for (size_t b = 0; b < solver->scene->nbounds; b++)
            {
                boundary_condition_t *bc = &solver->scene->bc[b];
                if (f_idx < bc->start_face || f_idx >= bc->end_face)
                    continue;

                vec3 v_bound = boundary_condition_vel(f, bc, o_idx);
                double p_bound = boundary_condition_pressure(f, bc, o_idx);

                lp[lf] = p_bound;
                lu[lf] = v_bound.x;
                lv[lf] = v_bound.y;
                lw[lf] = v_bound.z;
                break;
            }
        }

        f->grad_p[c] = green_gauss(lp, ls_f, m->volumes[c], n_lfaces);
        f->grad_u[c] = green_gauss(lu, ls_f, m->volumes[c], n_lfaces);
        f->grad_v[c] = green_gauss(lv, ls_f, m->volumes[c], n_lfaces);
        f->grad_w[c] = green_gauss(lw, ls_f, m->volumes[c], n_lfaces);
    }
}

static void build_momentum_matrix(simple_solver_t *solver)
{
    double *mu = solver->M, **bu = solver->B;
    simple_fields_t *f = &solver->fields;
    const mesh_t *m = solver->mesh;

    for (size_t c = 0; c < m->ncells; c++)
    {
        double a_c = 0.0;
        for (size_t lf = 0; lf < m->nfaces_in_cell[c]; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf], o_idx = m->owner[f_idx];

            vec3 E_f = m->E_f[f_idx];
            double E_mag = vec3_mag(E_f);
            double a_f = -dmax(-f->m_dot[f_idx], 0) - solver->scene->mu * E_mag / m->d_cf[f_idx];
            a_c -= a_f;

            if (f_idx < m->n_internal_faces)
            {
                size_t idx = c == o_idx ? m->neighbour[f_idx] : o_idx;
                mu[IDX(c, idx, m->ncells)] = a_f;
            }

            vec3 S_f = m->S_f[f_idx];
            double S_mag = vec3_mag(S_f);
            double alpha = S_mag * S_mag / vec3_dot(S_f, E_f);
            vec3 n = vec3_dmul(S_mag, S_f);
            vec3 e = vec3_dmul(alpha, E_f);
            vec3 T_f = vec3_sub(n, e);

            vec3 *grads[3] = {f->grad_u, f->grad_v, f->grad_w};
            double *us[3] = {f->u, f->v, f->w};
            cartisian_direction_t es[3] = {X, Y, Z};

            for (size_t i = 0; i < 3; i++)
            {
                vel_grad_interpol(solver, grads[i], f_idx, es[i]);
                vel_interpol(solver, grads[i], us[i], f_idx, es[i]);
                bu[i][c] += solver->scene->mu * vec3_dot(solver->ws.grad_phi_f[f_idx], T_f) +
                            f->m_dot[f_idx] * (solver->ws.phi_hr_f[f_idx] - solver->ws.phi_f[f_idx]);
            }
        }

        bu[0][c] +=
            (1 - solver->scene->alpha_u) * a_c * f->u[c] / solver->scene->alpha_u - f->grad_p[c].x * m->volumes[c];
        bu[1][c] +=
            (1 - solver->scene->alpha_u) * a_c * f->v[c] / solver->scene->alpha_u - f->grad_p[c].y * m->volumes[c];
        bu[2][c] +=
            (1 - solver->scene->alpha_u) * a_c * f->w[c] / solver->scene->alpha_u - f->grad_p[c].z * m->volumes[c];

        mu[IDX(c, c, m->ncells)] = a_c / solver->scene->alpha_u;
        solver->ws.D_c[c] = solver->scene->alpha_u * m->volumes[c] / a_c;
    }
}

static void build_pressure_corr_matrix(simple_solver_t *solver)
{
    mesh_t *m = solver->mesh;
    double *mp = solver->M, *bp = solver->B[0];

    for (size_t c = 0; c < m->ncells; c++)
    {
        bp[c] = 0.0;
        double a_c = 0.0;
        for (size_t lf = 0; lf < m->nfaces_in_cell[c]; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf];
            double a_f = -solver->scene->rho * vec3_mag(m->E_f[f_idx]) * solver->ws.D_f[f_idx] / m->d_cf[f_idx];
            a_c -= a_f;
            bp[c] -= solver->fields.m_dot[f_idx];

            if (f_idx < m->n_internal_faces)
                mp[IDX(c, m->neighbour[c], m->ncells)];
        }

        mp[IDX(c, c, m->ncells)] = a_c;
    }
}

static void rhie_chow_interpol(simple_solver_t *solver)
{
    const mesh_t *m = solver->mesh;

    vec3 v_f, v_bar_f, grad_p_f, grad_p_bar_f;
    double D_bar;

    for (size_t f_idx = 0; f_idx < m->n_internal_faces; f_idx++)
    {
        size_t n_idx = m->neighbour[f_idx], o_idx = m->owner[f_idx];

        vec3 uc = {.x = solver->fields.u[o_idx], .y = solver->fields.v[o_idx], .z = solver->fields.w[o_idx]};
        vec3 uf = {.x = solver->fields.u[n_idx], .y = solver->fields.v[n_idx], .z = solver->fields.w[n_idx]};

        v_bar_f = vec3_dmul(0.5, vec3_sum(uc, uf));
        grad_p_bar_f = vec3_dmul(0.5, vec3_sum(solver->fields.grad_p[o_idx], solver->fields.grad_p[n_idx]));
        vec3 E_f = m->E_f[f_idx];
        vec3 e_f = vec3_dmul(1 / vec3_mag(E_f), E_f);
        double grad_corr = (solver->fields.p[o_idx] + solver->fields.p[n_idx]) / 2 - vec3_dot(grad_p_bar_f, e_f);
        grad_p_f = vec3_sum(grad_p_bar_f, vec3_dmul(grad_corr, e_f));

        D_bar = (m->volumes[o_idx] / solver->M[IDX(o_idx, o_idx, m->ncells)] +
                 m->volumes[n_idx] / solver->M[IDX(n_idx, n_idx, m->ncells)]) /
                2;

        // Fill the D_f array to be used later
        solver->ws.D_f[f_idx] = D_bar;

        v_f = vec3_sum(v_bar_f, vec3_dmul(D_bar, vec3_sub(grad_p_bar_f, grad_p_f)));
        solver->fields.m_dot[f_idx] = solver->scene->rho * vec3_dot(v_f, m->S_f[f_idx]);
    }
    for (size_t b = 0; b < solver->scene->nbounds; b++)
    {
        boundary_condition_t *bc = &solver->scene->bc[b];
        for (size_t f_idx = bc->start_face; f_idx < bc->end_face; f_idx++)
        {
            size_t o_idx = m->owner[f_idx];
            // Fill the D_f array to be used later
            solver->ws.D_f[f_idx] = solver->M[IDX(o_idx, o_idx, m->ncells)];
            v_f = boundary_condition_vel(&solver->fields, bc, o_idx);

            solver->fields.m_dot[f_idx] = solver->scene->rho * vec3_dot(v_f, m->S_f[f_idx]);
        }
    }
}

static void grad_p_prime_calculate(simple_solver_t *solver)
{
    const mesh_t *m = solver->mesh;

    for (size_t c = 0; c < m->ncells; c++)
    {
        size_t o_idx = m->owner[c], n_lface = m->nfaces_in_cell[c];
        double p_prime_f, lprime_f[n_lface];
        vec3 ls_f[n_lface];

        for (size_t lf = 0; lf < n_lface; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf];
            if (f_idx < m->n_internal_faces)
            {
                size_t n_idx = m->neighbour[c];

                vec3 d1 = vec3_sub(m->face_centers[f_idx], m->cell_centers[o_idx]);
                vec3 d2 = vec3_sub(m->face_centers[f_idx], m->cell_centers[n_idx]);
                double g = vec3_interpol_coef_calculate(d1, d2);

                p_prime_f = linear_interpol(solver->fields.p_prime[o_idx], solver->fields.p_prime[n_idx], g);
            }
            else
            {
                boundary_condition_t *bc;
                for (size_t b = 0; b < solver->scene->nbounds; b++)
                {
                    if (f_idx >= solver->scene->bc[b].start_face && f_idx < solver->scene->bc[b].start_face)
                    {
                        bc = &solver->scene->bc[b];
                        break;
                    }
                }

                p_prime_f = boundary_condition_p_prime(&solver->fields, bc, o_idx);
            }

            lprime_f[lf] = p_prime_f;
            ls_f[lf] = m->S_f[f_idx];
        }

        solver->ws.grad_p_prime[c] = green_gauss(lprime_f, ls_f, m->volumes[c], n_lface);
    }
}

static void m_dot_corr_calculate(simple_solver_t *solver)
{
    const mesh_t *m = solver->mesh;

    for (size_t f_idx = 0; f_idx < m->n_internal_faces; f_idx++)
    {
        size_t o_idx = m->owner[f_idx], n_idx = m->neighbour[f_idx];
        solver->ws.m_dot_corr[f_idx] = -solver->scene->rho * solver->ws.D_f[f_idx] * vec3_mag(m->E_f[f_idx]) /
                                       m->d_cf[f_idx] * (solver->fields.p_prime[n_idx] - solver->fields.p_prime[o_idx]);
    }
    for (size_t b = 0; solver->scene->nbounds; b++)
    {
        boundary_condition_t *bc = &solver->scene->bc[b];
        for (size_t f_idx = bc->start_face; f_idx < bc->end_face; f_idx++)
        {
            size_t o_idx = m->owner[f_idx];

            double p_prime_b = boundary_condition_p_prime(&solver->fields, bc, o_idx);
            solver->ws.m_dot_corr[f_idx] = -solver->scene->rho * solver->ws.D_f[f_idx] * vec3_mag(m->E_f[f_idx]) /
                                           m->d_cf[f_idx] * (p_prime_b - solver->fields.p_prime[o_idx]);
        }
    }
}

static void corrections_apply(simple_solver_t *solver)
{
    const mesh_t *m = solver->mesh;

    for (size_t c = 0; c < m->ncells; c++)
    {
        solver->fields.u[c] = solver->fields.u[c] - solver->ws.D_c[c] * solver->ws.grad_p_prime[c].x;
        solver->fields.v[c] = solver->fields.v[c] - solver->ws.D_c[c] * solver->ws.grad_p_prime[c].y;
        solver->fields.w[c] = solver->fields.w[c] - solver->ws.D_c[c] * solver->ws.grad_p_prime[c].z;
        solver->fields.p[c] = solver->fields.p[c] + solver->scene->alpha_p * solver->fields.p_prime[c];
    }

    for (size_t f_idx = 0; f_idx < m->nfaces; f_idx++)
    {
        solver->fields.m_dot[f_idx] = solver->fields.m_dot[f_idx] + solver->ws.m_dot_corr[f_idx];
    }
}

static double simple_run_step(simple_solver_t *solver)
{
    gradients_calculate(solver);
    build_momentum_matrix(solver);
    solver_status_t status;

    double *M = solver->M, **B = solver->B;
    simple_fields_t *f = &solver->fields;
    const mesh_t *m = solver->mesh;

    status = gauss_seidel(M, B[0], f->u, m->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    status = gauss_seidel(M, B[1], f->v, m->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    status = gauss_seidel(M, B[2], f->w, m->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    rhie_chow_interpol(solver);
    build_pressure_corr_matrix(solver);

    status = gauss_seidel(M, B[0], f->p_prime, m->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    grad_p_prime_calculate(solver);
    m_dot_corr_calculate(solver);

    corrections_apply(solver);

    return 0.0;
}

solver_status_t simple_run(simple_solver_t *solver, solution_t *sol)
{
    solver_status_t status = MAX_ITERATIONS;

    for (int iter = 0; iter < solver->cfg->max_iter; iter++)
    {
        double residue = simple_run_step(solver);

        if (!isfinite(residue))
        {
            status = DIVERGED;
            break;
        }

        if (residue < solver->cfg->tolerance)
        {
            status = CONVERGED;
            break;
        }
    }

    if (status == CONVERGED)
        solution_build(&solver->fields, sol);

    return status;
}
