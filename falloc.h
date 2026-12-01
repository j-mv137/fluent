#ifndef FALLOC_H
#define FALLOC_H

#include <stdio.h>
#include <stdlib.h>

void *fcalloc_at(size_t count, size_t size, const char *file, int line);
void *fmalloc_at(size_t size, const char *file, int line);

#define fcalloc(count, size) fcalloc_at((count), (size), __FILE__, __LINE__)
#define fmalloc(size) fmalloc_at((size), __FILE__, __LINE__)

#endif
