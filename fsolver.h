#ifndef FSOLVER_H
#define FSOLVER_H

#include <assert.h>
#include <stdbool.h>
#include <stdlib.h>

#include "falloc.h"
#include "fmsh.h"
#include "fmth.h"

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

#endif
