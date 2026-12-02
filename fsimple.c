#include "fmsh.h"
#include "fmth.h"
#include "fsolver.h"

typedef struct simple_options_t
{
    size_t max_iter;
    double tolerance;
    double alpha_u;
    double alpha_p;
} simple_options_t;

// typedef enum bc_type_t
// {
//     GEOM_EMPTY,
//     GEOM_SYMM,
//     GEN_DIRICHLET,
//     GEN_FIXED_VAL,
//     GEN_NEUMAN,
//     GEN_MIXED,
//     INOUT_FREESTREEM_U,
//     INOUT_FREESTREEM_P,
//     WALL_NO_SLIP,
//     WALL_MOVING_VEL
// } bc_type_t;

typedef enum bc_type_t
{
    PRESSURE,
    VELOCITY,
    GRAD_PREASSURE,
    GRAD_VELOCITY,
    VELOCITY_BOTH,
    PREASSURE_BOTH,
    VELOCITY_GRAD_P,
    PRESSURE_GRAD_VEL,
    SCALAR_BOTH,
    GRAD_BOTH,
    ALL
} bc_type_t;

typedef enum func1_type_t
{
    UNIFORM,
    CONSTANT,
    ZERO
} func1_type_t;

// typedef enum func1_value_t {
//     VECTOR,
//     SCALAR
// } func1_value_t;

typedef struct func1_t
{
    func1_type_t type;
    vec3 u;
    double p;
    vec3 grad_u[3];
    vec3 grad_p;
} func1_t;

typedef struct boundary_condition_t
{
    char *patch;
    bc_type_t type;
    size_t start_face;
    size_t end_face;
    func1_t value;
} boundary_condition_t;

typedef struct simple_scene_t
{
    double rho;
    double mu;
    initial_conditions_t *ic;
    boundary_condition_t *bc;
    size_t nbounds;
} simple_scene_t;

typedef struct simple_fields_t
{
    double *u;
    double *v;
    double *w;
    double *p;
    double *m_dot;
    double *p_prime;

    double alpha_u;
    double alpha_p;

    vec3 *grad_u;
    vec3 *grad_v;
    vec3 *grad_w;
    vec3 *grad_p;

    vec3 *grad_phi_f;

    double *phi_hr_f;
    double *phi_f;

    double *D_f;
    double *D_c;
} simple_fields_t;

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

    free(f->grad_phi_f);

    free(f->phi_hr_f);
    free(f->phi_f);

    free(f->D_f);
    free(f->D_c);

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

    f->grad_phi_f = fcalloc(nfaces, sizeof(vec3));

    f->phi_hr_f = fcalloc(nfaces, sizeof(double));
    f->phi_f = fcalloc(nfaces, sizeof(double));

    f->D_f = fcalloc(nfaces, sizeof(double));
    f->D_c = fcalloc(ncells, sizeof(double));
}

static void matrices_free(double *M, double **B)
{
    free(M);

    for (int i = 0; i < 3; i++)
        free(B[i]);
    free(B);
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

static void matrices_allocate(double **M, double ***B, size_t ncells)
{
    (*M) = fcalloc(ncells * ncells, sizeof(double));
    (*B) = fcalloc(3, sizeof(double *));
    for (int i = 0; i < 3; i++)
    {
        (*B)[i] = fcalloc(ncells, sizeof(double));
    }
}

static void solution_build(simple_fields_t *f, solution_t *sol)
{
}

static void gradient_interpol(size_t idx, simple_fields_t *f, size_t face_idx, const simple_scene_t *scene,
                              const mesh_t *m)
{
    vec3 *grad_c;
    switch (idx)
    {
    case 0:
        grad_c = f->grad_u;
        break;
    case 1:
        grad_c = f->grad_v;
        break;
    case 2:
        grad_c = f->grad_w;
        break;
    }

    size_t o_idx = m->owner[face_idx];

    if (face_idx < m->n_neighbours)
    {
        size_t n_idx = m->neighbour[face_idx];

        vec3 d1 = vec3_sub(m->face_centers[face_idx], m->cell_centers[o_idx]);
        vec3 d2 = vec3_sub(m->face_centers[face_idx], m->cell_centers[n_idx]);
        double g = vec3_interpol_coef_calculate(d1, d2);
        f->grad_phi_f[face_idx] = vec3_linear_interpol(grad_c[o_idx], grad_c[n_idx], g);
    }
    else
    {
        for (size_t b = 0; b < scene->nbounds; b++)
        {
            boundary_condition_t bc = scene->bc[b];
            if (face_idx < bc.start_face || face_idx >= bc.end_face)
                continue;

            switch (bc.type)
            {
            case GRAD_VELOCITY:
            case PRESSURE_GRAD_VEL:
            case VELOCITY_BOTH:
            case GRAD_BOTH:
            case ALL:
                f->grad_phi_f[face_idx] = bc.value.grad_u[idx];
                break;
            default:
                f->grad_phi_f[face_idx] = grad_c[o_idx];
            }
        }
    }
}

static vec3 boundary_condition_vel(simple_fields_t *f, const simple_scene_t *s, size_t owner_idx, size_t face_idx)
{
    for (size_t b = 0; b < s->nbounds; b++)
    {
        boundary_condition_t bc = s->bc[b];
        if (face_idx < bc.start_face || face_idx >= bc.end_face)
            continue;

        switch (bc.type)
        {
        case VELOCITY:
        case VELOCITY_GRAD_P:
        case VELOCITY_BOTH:
        case SCALAR_BOTH:
        case ALL:
            return bc.value.u;
        default:
            return (vec3){.x = f->u[owner_idx], .y = f->v[owner_idx], .z = f->w[owner_idx]};
        }
    }

    return (vec3){.x = 0.0, .y = 0.0, .z = 0.0};
}

static double boundary_condition_pressure(simple_fields_t *f, const simple_scene_t *s, size_t owner_idx,
                                          size_t face_idx)
{
    for (size_t b = 0; b < s->nbounds; b++)
    {
        boundary_condition_t bc = s->bc[b];
        if (face_idx < bc.start_face || face_idx >= bc.end_face)
            continue;

        switch (bc.type)
        {
        case PRESSURE:
        case PRESSURE_GRAD_VEL:
        case PREASSURE_BOTH:
        case SCALAR_BOTH:
        case ALL:
            return bc.value.p;
        default:
            return f->p[owner_idx];
        }
    }

    return 0.0;
}

static double boundary_condition_p_prime(simple_fields_t *f, const simple_scene_t *s, size_t owner_idx, size_t face_idx)
{
    for (size_t b = 0; b < s->nbounds; b++)
    {
        boundary_condition_t bc = s->bc[b];
        if (face_idx < bc.start_face || face_idx >= bc.end_face)
            continue;

        switch (bc.type)
        {
        case PRESSURE:
        case PRESSURE_GRAD_VEL:
        case SCALAR_BOTH:
        case ALL:
            return 0.0;
            break;
        default:
            return f->p_prime[owner_idx];
        }
    }

    return 0.0;
}

static void vel_interpol(size_t idx, simple_fields_t *f, size_t face_idx, const simple_scene_t *scene, const mesh_t *m)
{
    double *phi;
    vec3 *grad_phi;
    size_t o_idx = m->owner[face_idx];

    switch (idx)
    {
    case 0:
        phi = f->u;
        grad_phi = f->grad_u;
        break;
    case 1:
        phi = f->v;
        grad_phi = f->grad_v;
        break;
    case 2:
        phi = f->w;
        grad_phi = f->grad_w;
        break;
    }

    if (face_idx < m->n_neighbours)
    {
        size_t n_idx = m->neighbour[face_idx];

        vec3 e = vec3_dmul(1 / vec3_mag(m->E_f[face_idx]), m->E_f[face_idx]);
        vec3 d_cf = vec3_dmul(m->d_cf[o_idx], e);
        f->phi_hr_f[face_idx] = phi[o_idx] + 0.5 * vec3_dot(vec3_sum(grad_phi[o_idx], grad_phi[n_idx]), d_cf);
        if (f->m_dot[face_idx] > 0)
        {
            f->phi_f[face_idx] = phi[o_idx];
        }
        else
        {
            f->phi_f[face_idx] = phi[n_idx];
        }
    }
    else
    {
        vec3 v_bound = boundary_condition_vel(f, scene, o_idx, face_idx);

        switch (idx)
        {
        case 0:
            f->phi_hr_f[face_idx] = v_bound.x;
            f->phi_f[face_idx] = v_bound.x;
            break;
        case 1:
            f->phi_hr_f[face_idx] = v_bound.y;
            f->phi_f[face_idx] = v_bound.y;
            break;
        case 2:
            f->phi_hr_f[face_idx] = v_bound.z;
            f->phi_f[face_idx] = v_bound.z;
            break;
        }
    }
}

static void gradients_calculate(simple_fields_t *f, const mesh_t *m, const simple_scene_t *scene)
{
    for (size_t c = 0; c < m->ncells; c++)
    {
        size_t n_lfaces = m->nfaces_in_cell[c];

        double lp[n_lfaces], lu[n_lfaces], lv[n_lfaces], lw[n_lfaces];
        vec3 ls_f[n_lfaces];

        for (size_t lf = 0; lf < n_lfaces; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf];

            ls_f[lf] = m->S_f[f_idx];

            if (f_idx < m->n_neighbours)
            {
                size_t n_idx = m->neighbour[f_idx];

                vec3 d1 = vec3_sub(m->face_centers[f_idx], m->cell_centers[c]);
                vec3 d2 = vec3_sub(m->face_centers[f_idx], m->cell_centers[n_idx]);

                double g = vec3_interpol_coef_calculate(d1, d2);

                lu[lf] = linear_interpol(f->u[c], f->u[n_idx], g);
                lv[lf] = linear_interpol(f->v[c], f->v[n_idx], g);
                lw[lf] = linear_interpol(f->w[c], f->w[n_idx], g);
                lp[lf] = linear_interpol(f->p[c], f->p[n_idx], g);
            }
            else
            {
                vec3 v_bound = boundary_condition_vel(f, scene, c, f_idx);
                double p_bound = boundary_condition_pressure(f, scene, c, f_idx);

                lp[lf] = p_bound;
                lu[lf] = v_bound.x;
                lv[lf] = v_bound.x;
                lw[lf] = v_bound.x;
            }
        }

        f->grad_p[c] = green_gauss(lp, ls_f, m->volumes[c], n_lfaces);
        f->grad_u[c] = green_gauss(lu, ls_f, m->volumes[c], n_lfaces);
        f->grad_v[c] = green_gauss(lv, ls_f, m->volumes[c], n_lfaces);
        f->grad_w[c] = green_gauss(lw, ls_f, m->volumes[c], n_lfaces);
    }
}

static void build_momentum_matrix(double *mu, double **bu, simple_fields_t *f, const simple_scene_t *scene,
                                  const mesh_t *m)
{
    for (size_t c = 0; c < m->ncells; c++)
    {
        double a_c = 0.0;
        for (size_t lf = 0; lf < m->nfaces_in_cell[c]; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf];

            vec3 E_f = m->E_f[f_idx];
            double E_mag = vec3_mag(E_f);
            double a_f = -dmax(-f->m_dot[f_idx], 0) - scene->mu * E_mag / m->d_cf[c];
            a_c -= a_f;

            vec3 S_f = m->S_f[f_idx];
            double S_mag = vec3_mag(S_f);
            double alpha = S_mag * S_mag / vec3_dot(S_f, E_f);
            vec3 n = vec3_dmul(S_mag, S_f);
            vec3 e = vec3_dmul(alpha, E_f);
            vec3 T_f = vec3_sub(n, e);

            for (size_t i = 0; i < 3; i++)
            {
                gradient_interpol(i, f, f_idx, scene, m);
                vel_interpol(i, f, f_idx, scene, m);
                bu[i][c] +=
                    scene->mu * vec3_dot(f->grad_phi_f[f_idx], T_f) + f->m_dot[f_idx] * (f->phi_hr_f - f->phi_f);
            }
        }

        bu[0][c] += (1 - f->alpha_u) * a_c * f->u[c] / f->alpha_u - f->grad_p[c].x * m->volumes[c];
        bu[1][c] += (1 - f->alpha_u) * a_c * f->v[c] / f->alpha_u - f->grad_p[c].y * m->volumes[c];
        bu[2][c] += (1 - f->alpha_u) * a_c * f->w[c] / f->alpha_u - f->grad_p[c].z * m->volumes[c];

        mu[IDX(c, c, m->ncells)] = a_c / f->alpha_u;
        f->D_c[c] = f->alpha_u * m->volumes[c] / a_c;
    }
}

static void build_pressure_corr_matrix(double *mp, double *bp, simple_fields_t *f, const simple_scene_t *s,
                                       const mesh_t *m)
{
    for (size_t c = 0; c < m->ncells; c++)
    {
        bp[c] = 0.0;
        double a_c = 0.0;
        for (size_t lf = 0; lf < m->nfaces_in_cell[c]; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf];
            double a_f = -s->rho * vec3_mag(m->E_f[f_idx]) * f->D_f[f_idx] / m->d_cf[f_idx];
            a_c -= a_f;
            bp[c] -= f->m_dot[f_idx];

            if (f_idx < m->n_neighbours)
                mp[IDX(c, m->neighbour[c], m->ncells)];
        }

        mp[IDX(c, c, m->ncells)] = a_c;
    }
}

static void rhie_chow_interpol(double *M, simple_fields_t *f, const simple_scene_t *scene, const mesh_t *m)
{
    for (size_t c = 0; c < m->ncells; c++)
    {
        for (size_t lf = 0; lf < m->nfaces_in_cell[c]; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf];
            vec3 v_f, v_bar_f, grad_p_f, grad_p_bar_f;
            double D_bar;
            if (f_idx < m->n_neighbours)
            {
                size_t n_idx = m->neighbour[f_idx];

                vec3 uc = {.x = f->u[c], .y = f->v[c], .z = f->w[c]};
                vec3 uf = {.x = f->u[n_idx], .y = f->v[n_idx], .z = f->w[n_idx]};
                v_bar_f = vec3_dmul(0.5, vec3_sum(uc, uf));
                grad_p_bar_f = vec3_dmul(0.5, vec3_sum(f->grad_p[c], f->grad_p[n_idx]));

                vec3 E_f = m->E_f[f_idx];
                vec3 e_f = vec3_dmul(1 / vec3_mag(E_f), E_f);
                double grad_corr = (f->p[c] + f->p[n_idx]) / 2 - vec3_dot(grad_p_bar_f, e_f);
                grad_p_f = vec3_sum(grad_p_bar_f, vec3_dmul(grad_corr, e_f));

                D_bar =
                    (m->volumes[c] / M[IDX(c, c, m->ncells)] + m->volumes[n_idx] / M[IDX(n_idx, n_idx, m->ncells)]) / 2;
                // Make sure to fill the D_f array to be use in the next step
                f->D_f[f_idx] = D_bar;

                v_f = vec3_sum(v_bar_f, vec3_dmul(D_bar, vec3_sub(grad_p_bar_f, grad_p_f)));
            }
            else
            {
                // Make sure to fill the D_f array to be use in the next step
                f->D_f[f_idx] = M[IDX(c, c, m->ncells)];
                v_f = boundary_condition_vel(f, scene, c, f_idx);
            }

            f->m_dot[f_idx] = scene->rho * vec3_dot(v_f, m->S_f[f_idx]);
        }
    }
}

static void grad_p_prime_calculate(vec3 *grad_p_prime, simple_fields_t *f, const simple_scene_t *s, const mesh_t *m)
{
    for (size_t c = 0; c < m->ncells; c++)
    {
        size_t o_idx = m->owner[c], n_lface = m->nfaces_in_cell[c];
        double p_prime_f, lprime_f[n_lface];
        vec3 ls_f[n_lface];

        for (size_t lf = 0; lf < n_lface; lf++)
        {
            size_t f_idx = m->faces_idx_in_cell[c][lf];
            if (f_idx < m->n_neighbours)
            {
                size_t n_idx = m->neighbour[c];

                vec3 d1 = vec3_sub(m->face_centers[f_idx], m->cell_centers[o_idx]);
                vec3 d2 = vec3_sub(m->face_centers[f_idx], m->cell_centers[n_idx]);
                double g = vec3_interpol_coef_calculate(d1, d2);

                p_prime_f = linear_interpol(f->p_prime[o_idx], f->p_prime[n_idx], g);
            }
            else
            {
                p_prime_f = boundary_condition_p_prime(f, s, o_idx, f_idx);
            }

            lprime_f[lf] = p_prime_f;
            ls_f[lf] = m->S_f[f_idx];
        }

        grad_p_prime[c] = green_gauss(lprime_f, ls_f, m->volumes[c], n_lface);
    }
}

static void m_dor_corr_calculate(double *m_dot_corr, simple_fields_t *f, const simple_scene_t *s, const mesh_t *m)
{
    for (size_t f_idx = 0; f_idx < m->nfaces; f_idx++)
    {
        size_t o_idx = m->owner[f_idx];
        if (f_idx < m->n_neighbours)
        {
            size_t n_idx = m->neighbour[f_idx];
            m_dot_corr[f_idx] = -s->rho * f->D_f[f_idx] * vec3_mag(m->E_f[f_idx]) / m->d_cf[f_idx] *
                                (f->p_prime[n_idx] - f->p_prime[o_idx]);
        }
        else
        {
            double p_prime_b = boundary_condition_p_prime(f, s, o_idx, f_idx);
            m_dot_corr[f_idx] =
                -s->rho * f->D_f[f_idx] * vec3_mag(m->E_f[f_idx]) / m->d_cf[f_idx] * (p_prime_b - f->p_prime[o_idx]);
        }
    }
}

// dumb solution but grad_p_prime is not included in fields to save memory or idk
static void corrections_apply(simple_fields_t *f, double *m_dot_corr, vec3 *grad_p_prime, const mesh_t *m)
{
    for (size_t c = 0; c < m->ncells; c++)
    {
        f->u[c] = f->u[c] - f->D_c[c] * grad_p_prime[c].x;
        f->v[c] = f->v[c] - f->D_c[c] * grad_p_prime[c].y;
        f->w[c] = f->w[c] - f->D_c[c] * grad_p_prime[c].z;
        f->p[c] = f->p[c] + f->alpha_p * f->p_prime[c];
    }

    for (size_t f_idx = 0; f_idx < m->nfaces; f_idx++)
    {
        f->m_dot[f_idx] = f->m_dot[f_idx] + m_dot_corr[f_idx];
    }
}

static double simple_run_step(double *M, double **B, simple_fields_t *f, const simple_scene_t *scene,
                              const mesh_t *mesh)
{
    gradients_calculate(f, mesh, scene);
    build_momentum_matrix(M, B, f, scene, mesh);
    solver_status_t status;

    status = gauss_seidel(M, B[0], f->u, mesh->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    status = gauss_seidel(M, B[1], f->v, mesh->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    status = gauss_seidel(M, B[2], f->w, mesh->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    rhie_chow_interpol(M, f, scene, mesh);
    build_pressure_corr_matrix(M, B[0], f, scene, mesh);

    status = gauss_seidel(M, B[0], f->p_prime, mesh->ncells);
    if (status == DIVERGED || status == MAX_ITERATIONS)
        return INFINITY;

    vec3 *grad_p_prime = fcalloc(mesh->ncells, sizeof(vec3));
    grad_p_prime_calculate(grad_p_prime, f, scene, mesh);

    double *m_dot_corr = fcalloc(mesh->nfaces, sizeof(double));
    m_dor_corr_calculate(m_dot_corr, f, scene, mesh);

    corrections_apply(f, m_dot_corr, grad_p_prime, mesh);

    free(grad_p_prime);
    free(m_dot_corr);
    return 0.0;
}

solver_status_t simple_run(const mesh_t *mesh, const simple_options_t *opt, const simple_scene_t *scene,
                           solution_t *sol)
{
    simple_fields_t fields = {.alpha_p = opt->alpha_p, .alpha_u = opt->alpha_u};
    solver_status_t status = MAX_ITERATIONS;

    fields_allocate(&fields, mesh->ncells, mesh->nfaces);
    fields_initialize(&fields, scene->ic, mesh->ncells);

    double *M, **B;
    matrices_allocate(&M, &B, mesh->ncells);

    for (int iter = 0; iter < opt->max_iter; iter++)
    {
        double residue = simple_run_step(M, B, &fields, scene, mesh);

        if (!isfinite(residue))
        {
            status = DIVERGED;
            break;
        }

        if (residue < opt->tolerance)
        {
            status = CONVERGED;
            break;
        }
    }

    if (status == CONVERGED)
        solution_build(&fields, sol);

    matrices_free(M, B);
    fields_free(&fields);

    return status;
}
