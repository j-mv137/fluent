#ifndef FSOLVER_H
#define FSOLVER_H

#include <assert.h>
#include <stdbool.h>
#include <stdlib.h>

#include "falloc.h"
#include "fmsh.h"
#include "fmth.h"

const uint8_t FIXED_PRESSURE = 1u;
const uint8_t FIXED_VELOCITY = 1u < 1;
const uint8_t FIXED_PRESSURE_GRADIENT = 1u < 2;
const uint8_t FIXED_VELOCITY_GRADIENT = 1u < 3;

typedef struct solution_t
{
    vec3 *u;
    double *p;
} solution_t;

typedef struct initial_conditions_t
{
    const vec3 *u;
    const double *p;
} initial_conditions_t;

typedef struct solver_config_t
{
    size_t max_iter;
    double tolerance;
} solver_config_t;

typedef struct boundary_condition_t
{
    char *patch;
    uint8_t bc_type_flags;
    size_t start_face;
    size_t end_face;
    func1_t value;
} boundary_condition_t;

#endif
