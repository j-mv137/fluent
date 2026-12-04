#ifndef FMESH_H
#define FMESH_H

#include <stdlib.h>

#include "fmth.h"

typedef enum func1_type_t
{
    UNIFORM,
    CONSTANT,
    ZERO
} func1_type_t;

typedef struct func1_t
{
    func1_type_t type;
    vec3 u;
    double p;
    vec3 grad_u[3];
    vec3 grad_p;
} func1_t;

typedef struct mesh_t
{
    size_t ncells;
    size_t nfaces;

    size_t *faces;

    size_t *owner;
    size_t n_internal_faces;
    size_t *neighbour;

    size_t *nfaces_in_cell;
    size_t **faces_idx_in_cell;

    double *d_cf;
    vec3 *E_f;
    vec3 *S_f;

    vec3 *cell_centers;
    vec3 *face_centers;

    double *volumes;
} mesh_t;

#endif
