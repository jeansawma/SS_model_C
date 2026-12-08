#ifndef SS_PORT_H
#define SS_PORT_H

#include <stddef.h>

// Bounds used by the checked dimension and allocation calculations.
#define SS_INT_MAX ((int)(~0U >> 1))
#define SS_SIZE_MAX ((size_t)-1)

#ifdef __cplusplus
extern "C" {
#define SS_PORT_NOEXCEPT noexcept
#else
#define SS_PORT_NOEXCEPT
#endif

// C runtime interfaces used by the library. Match the C++ standard-library
// declarations when a system header also provides them.
void *malloc(size_t size) SS_PORT_NOEXCEPT;
void *calloc(size_t count, size_t size) SS_PORT_NOEXCEPT;
void free(void *ptr) SS_PORT_NOEXCEPT;
void *memcpy(void *destination, const void *source, size_t size) SS_PORT_NOEXCEPT;
void *memmove(void *destination, const void *source, size_t size) SS_PORT_NOEXCEPT;

#ifdef __cplusplus
}
#endif
#undef SS_PORT_NOEXCEPT

#endif /* SS_PORT_H */
