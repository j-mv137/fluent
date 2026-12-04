#ifndef FSIMPLE_H
#define FSIMPLE_H

#include "fsolver.h"

typedef struct simple_fields_t
{
    double *u;
    double *v;
    double *w;
    double *p;
    double *m_dot;
    double *p_prime;

    vec3 *grad_u;
    vec3 *grad_v;
    vec3 *grad_w;
    vec3 *grad_p;
} simple_fields_t;

typedef struct simple_workspace_t
{
    vec3 *grad_phi_f;

    double *phi_hr_f;
    double *phi_f;

    double *D_f;
    double *D_c;

    vec3 *grad_p_prime;
    double *m_dot_corr;
} simple_workspace_t;

typedef struct simple_scene_t
{
    double alpha_u;
    double alpha_p;
    double rho;
    double mu;
    initial_conditions_t *ic;
    boundary_condition_t *bc;
    size_t nbounds;
} simple_scene_t;

typedef struct simple_solver_t
{
    double *M;
    double **B;
    simple_fields_t fields;
    simple_workspace_t ws;
    const simple_scene_t *scene;
    const mesh_t *mesh;
    const solver_config_t *cfg;
} simple_solver_t;

#endif
