#ifndef SS_PORT_H
#define SS_PORT_H

#include <stddef.h>

// Bounds used by the checked dimension and allocation calculations.
#define SS_INT_MAX ((int)(~0U >> 1))
#define SS_SIZE_MAX ((size_t)-1)

// C runtime interfaces used by the library. Keep platform declarations
// together so the matrix and state-space files need only the size_t type.
void *malloc(size_t size);
void *calloc(size_t count, size_t size);
void free(void *ptr);
void *memcpy(void *destination, const void *source, size_t size);
void *memmove(void *destination, const void *source, size_t size);

#endif /* SS_PORT_H */
