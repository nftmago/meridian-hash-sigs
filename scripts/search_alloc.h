#ifndef MERIDIAN_SEARCH_ALLOC_H
#define MERIDIAN_SEARCH_ALLOC_H

#include <stdio.h>
#include <stdlib.h>

/* A partial grid cannot support the reported result. */
static inline void *search_require_memory(void *allocation) {
    if (allocation == NULL) {
        fputs("Parameter search stopped: insufficient memory.\n", stderr);
        exit(EXIT_FAILURE);
    }
    return allocation;
}

#endif
