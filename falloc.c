#include "falloc.h"

static void die_oom(const char *fn, size_t count, size_t size, const char *file, int line)
{
    fprintf(stderr, "fatal: %s(%zu, %zu) failed at %s:%d\n", fn, count, size, file, line);
    exit(EXIT_FAILURE);
}

void *fcalloc_at(size_t count, size_t size, const char *file, int line)
{
    if (count == 0 || size == 0)
        return NULL;

    void *p = calloc(count, size);
    if (!p)
        die_oom("fcalloc", count, size, file, line);
    return p;
}

void *fmalloc_at(size_t size, const char *file, int line)
{
    if (size == 0)
        return NULL;

    void *p = malloc(size);
    if (!p)
        die_oom("fmalloc", 1, size, file, line);
    return p;
}
