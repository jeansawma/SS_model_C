#ifndef SS_QP_H
#define SS_QP_H

#include "matrix.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    SS_QP_OK = 0,
    SS_QP_INVALID_ARGUMENT,
    SS_QP_INFEASIBLE,
    SS_QP_ITERATION_LIMIT,
    SS_QP_ALLOCATION_FAILED,
    SS_QP_NUMERIC_FAILURE
} SS_QP_Status;

/*
 * Minimize 0.5*x'*H*x + f'*x subject to A*x <= b.
 * H must be symmetric and positive definite, f must be a column vector,
 * and count must equal the order of H. Pass NULL for both A and b to solve
 * the unconstrained problem. The matrices use row-major float storage.
 *
 * The scalar case solves a feasible interval directly. The multidimensional
 * case factors H and uses a scaled dual active set with bounded work.
 * An iteration limit leaves feasibility undecided. On any failure, solution
 * retains its original contents.
 */
SS_QP_Status SS_QP_Solve(const matrix *H, const matrix *f, const matrix *A,
                         const matrix *b, float *solution, size_t count);

/* Solve the same QP with optimized kernels. Numerical failures and iteration
 * limits in the optimized path are retried with SS_QP_Solve. */
SS_QP_Status SS_QP_Solve_OPT(const matrix *H, const matrix *f, const matrix *A,
                             const matrix *b, float *solution, size_t count);

#ifdef __cplusplus
}
#endif

#endif /* SS_QP_H */
