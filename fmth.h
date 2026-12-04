#ifndef FMATH_H
#define FMATH_H

#include "falloc.h"
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#define IDX(x, y, n) x *n + y

typedef enum cartisian_direction_t
{
    X,
    Y,
    Z
} cartisian_direction_t;

typedef enum solver_status_t
{
    CONVERGED,
    MAX_ITERATIONS,
    DIVERGED,
} solver_status_t;

typedef struct vec3
{
    float x;
    float y;
    float z;
} vec3;

double dmax(double a, double b);
double vec3_mag(vec3 a);
double vec3_dot(vec3 v1, vec3 v2);
void vec3_cross(vec3 v1, vec3 v2, vec3 *out);
vec3 vec3_dmul(double s, vec3 v);
vec3 vec3_sub(vec3 v1, vec3 v2);
vec3 vec3_sum(vec3 v1, vec3 v2);
double linear_interpol(double x, double y, double g);
vec3 vec3_linear_interpol(vec3 v1, vec3 v2, double g);
vec3 green_gauss(double *phi_f, vec3 *s_f, double vol, size_t nfaces);
double vec3_interpol_coef_calculate(vec3 x1, vec3 x2);
solver_status_t gauss_seidel(double *M, double *B, double *out, size_t n);

#endif
