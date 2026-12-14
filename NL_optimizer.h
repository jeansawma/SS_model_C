#ifndef NL_OPTIMIZER_H
#define NL_OPTIMIZER_H

#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    NL_OK = 0,
    NL_INVALID_ARGUMENT,
    NL_NO_FEASIBLE_POINT,
    NL_EVALUATION_LIMIT,
    NL_NUMERIC_FAILURE
} NL_Status;

/* Minimize a finite scalar objective. Positive infinity rejects a trial.
 * NaN and negative infinity signal a numerical failure. */
typedef double (*NL_Objective)(const float *point, size_t count, void *context);

/* Per-instance storage. Treat the fields as read-only after initialization. */
typedef struct {
    size_t count, max_evaluations;
    float tolerance;
    size_t evaluations;          /* Objective calls in the last search. */
    double cost;                 /* Last successful minimum. */
    float *lower, *upper;
    float *point, *base, *trial;
} NL_Optimizer;

/* Copy a block of block_size finite bounds and repeat it blocks times.
 * Equal bounds fix a coordinate. Tolerance is a fraction of each range,
 * in (0, 1]. Use a new or freed instance and release it before reuse. */
bool NL_Optimizer_Init(NL_Optimizer *opt, size_t block_size, size_t blocks,
                       const float *lower, const float *upper,
                       size_t max_evaluations, float tolerance);

/* Run a box-constrained local pattern search without allocating memory.
 * initial and solution have count = block_size * blocks entries. Pass NULL
 * for initial to start at the midpoint. The two buffers may coincide.
 * Supply a feasible start for problems with additional domain restrictions.
 * NL_NO_FEASIBLE_POINT means no feasible trial was found. Only NL_OK writes
 * solution. An evaluation limit leaves the caller's solution intact. */
NL_Status NL_Optimize(NL_Optimizer *opt, NL_Objective objective, void *context,
                      const float *initial, float *solution, size_t count);

/* Release the optimizer's storage and clear the instance. */
void NL_Optimizer_Free(NL_Optimizer *opt);

#ifdef __cplusplus
}
#endif

#endif /* NL_OPTIMIZER_H */
