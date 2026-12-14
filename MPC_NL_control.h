#ifndef MPC_NL_CONTROL_H
#define MPC_NL_CONTROL_H

#include "NL_optimizer.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Predict one discrete sample. Write all n entries of next from x[n] and
 * u[p]. Return false to exclude this transition, e.g. for a state limit.
 * step runs from 0 to Np-1. Both callbacks share context (model parameters,
 * sample period, reference, etc.) and must give repeatable results. */
typedef bool (*MPC_NL_Predict)(const float *x, const float *u, size_t step,
                               float *next, void *context);

/* Evaluate one transition. The objective is the sum of all Np stage costs.
 * Include any terminal penalty at step Np-1. Signed costs are supported.
 * Return positive infinity to reject a transition. NaN, negative infinity
 * or a nonfinite predicted state on a successful prediction fail the solve. */
typedef double (*MPC_NL_Cost)(const float *x, const float *u, const float *next,
                              size_t step, void *context);

/* Controllers own their work buffers. Initialize a new or freed instance.
 * Do not shallow-copy or concurrently solve with the same instance.
 * Both solvers optimize Nu moves over Np samples (1 <= Nu <= Np) and
 * hold the final move for remaining samples. The input state has n floats.
 * On NL_OK, U holds exactly p*Nu floats in time order. Apply the first p
 * entries and repeat at the next sample. Failures leave U unchanged. */
typedef struct {
    size_t n, p, Np, Nu;
    size_t max_sequences;
    double cost;                 /* Last successful minimum. */
    float *states;
    double *prefix_cost;
} FSMPC_NL;

typedef struct {
    size_t n, p, Np, Nu;
    NL_Optimizer optimizer;       /* Includes the last cost and evaluation count. */
    float *states;
} CSMPC_NL;

/* Allocate the depth-first search workspace once. max_sequences caps the
 * full number of input sequences before pruning infeasible branches. */
bool FSMPC_Init_NL(FSMPC_NL *ctrl, size_t n, size_t p, size_t Np, size_t Nu,
                   size_t max_sequences);

/* Find the minimum over a vector of one-step input choices. uset_count is
 * the number of floats in Uset. Each consecutive group of p floats forms
 * one allowed input vector. For p=2, {0,0, 0,1, 1,0, 1,1} gives four choices.
 * U and Uset must be separate buffers. A search above max_sequences
 * returns NL_EVALUATION_LIMIT before starting. */
NL_Status FSMPC_Solve_NL(FSMPC_NL *ctrl, const float *x, size_t x_count,
                         MPC_NL_Predict predict, MPC_NL_Cost cost, void *context,
                         const float *Uset, size_t uset_count, float *U, size_t u_count);

/* Release all finite-set search buffers and clear the controller. */
void FSMPC_Free_NL(FSMPC_NL *ctrl);

/* Copy p lower and upper input bounds and allocate the optimizer workspace.
 * Each objective evaluation takes up to Np predictions. See NL_Optimizer_Init
 * for the tolerance and evaluation budget. */
bool CSMPC_Init_NL(CSMPC_NL *ctrl, size_t n, size_t p, size_t Np, size_t Nu,
                   const float *lower, const float *upper,
                   size_t max_evaluations, float tolerance);

/* Minimize the rollout cost locally. initial is an optional p*Nu starting
 * plan inside the bounds. It may be U itself. NULL starts at the midpoint.
 * A feasible initial plan is recommended when callbacks reject transitions. */
NL_Status CSMPC_Solve_NL(CSMPC_NL *ctrl, const float *x, size_t x_count,
                         MPC_NL_Predict predict, MPC_NL_Cost cost, void *context,
                         const float *initial, float *U, size_t u_count);

/* Release all continuous-set search buffers and clear the controller. */
void CSMPC_Free_NL(CSMPC_NL *ctrl);

#ifdef __cplusplus
}
#endif

#endif /* MPC_NL_CONTROL_H */
