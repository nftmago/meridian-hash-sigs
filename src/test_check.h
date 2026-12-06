#ifndef BGS_TEST_CHECK_H
#define BGS_TEST_CHECK_H

#include <stdio.h>
#include <stdlib.h>

/* Tests and timed calls must execute even when the library is built with NDEBUG. */
#define CHECK(expr) do { \
    if (!(expr)) { \
        fprintf(stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, #expr); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

#endif
