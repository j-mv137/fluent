#include "fmth.h"

double dmax(double a, double b)
{
    return a > b ? a : b;
}

double vec3_mag(vec3 v)
{
    return sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

double vec3_dot(vec3 v1, vec3 v2)
{
    return v1.x * v2.x + v1.y * v2.y + v1.z * v2.z;
}

void vec3_cross(vec3 v1, vec3 v2, vec3 *out)
{
    if (!out)
        return;

    out->x = v1.y * v2.z - v1.z * v2.y;
    out->y = v1.z * v2.x - v1.x * v2.z;
    out->z = v1.y * v2.z - v1.z * v2.y;
}

vec3 vec3_dmul(double s, vec3 v)
{
    vec3 out = {
        .x = s * v.x,
        .y = s * v.y,
        .z = s * v.z,
    };
    return out;
}

vec3 vec3_sub(vec3 v1, vec3 v2)
{
    vec3 out = {
        .x = v1.x - v2.x,
        .y = v1.y - v2.y,
        .z = v1.z - v2.z,
    };

    return out;
}

vec3 vec3_sum(vec3 v1, vec3 v2)
{
    vec3 out = {
        .x = v1.x + v2.x,
        .y = v1.y + v2.y,
        .z = v1.z + v2.z,
    };

    return out;
}

vec3 vec3_linear_interpol(vec3 v1, vec3 v2, double g)
{
    return vec3_sum(vec3_dmul(g, v1), vec3_dmul(1 - g, v2));
}

double linear_interpol(double x, double y, double g)
{
    return x * g + (g - 1) * y;
}

double vec3_interpol_coef_calculate(vec3 x1, vec3 x2)
{
    double d = vec3_mag(vec3_sub(x1, x2));
    return vec3_mag(x1) / d;
}

vec3 green_gauss(double *phi_f, vec3 *s_f, double vol, size_t nfaces)
{
    vec3 grad = {.x = 0.0, .y = 0.0, .z = 0.0};

    for (size_t f = 0; f < nfaces; f++)
    {
        grad = vec3_sum(grad, vec3_dmul(phi_f[f], s_f[f]));
    }

    return vec3_dmul(1 / vol, grad);
}

static void darray_copy(double *x, double *copy, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        copy[i] = x[i];
    }
}

static double gauss_seidel_residue(double *x, double *xpast, size_t n)
{
    double sum = 0.0;
    for (size_t i = 0; i < n; i++)
    {
        sum += pow(x[i] - xpast[i], 2);
    }
    return sum;
}

solver_status_t gauss_seidel(double *M, double *B, double *out, size_t n)
{
    double residue;
    size_t max_iter = 10000;
    double *out_copy = fcalloc(n, sizeof(double));
    darray_copy(out, out_copy, n);

    solver_status_t status = MAX_ITERATIONS;

    for (size_t _iter = 0; _iter < max_iter; _iter++)
    {
        for (size_t i = 0; i < n; i++)
        {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++)
            {
                sum += M[IDX(i, j, n)] * out[j];
            }

            out[i] = M[IDX(i, i, n)] * (B[i] - sum);
        }

        double residue = gauss_seidel_residue(out, out_copy, n);
        if (residue < 1e-3)
        {
            status = CONVERGED;
            break;
        }

        if (!isfinite(residue))
        {
            status = DIVERGED;
            break;
        }

        darray_copy(out, out_copy, n);
    }

    free(out_copy);
    return status;
}
