#ifndef SS_MODEL_CONTROL_H
#define SS_MODEL_CONTROL_H

#include "SS_Model.h"
#include "SS_QP.h"

#ifdef __cplusplus
extern "C" {
#endif

// Owns the row-major prediction, weight, constraint, and condensed QP matrices.
typedef struct {
    int n, p;          // States and inputs per sample.
    int Np, Nu;        // Prediction and control horizons in samples.
    int lcon;          // Inequality rows per prediction sample.
    matrix *Qt, *Rt;   // Repeated state and input weights.
    matrix *phix, *phiu; // X = phix*x + phiu*U.
    matrix *Htx, *Htu, *ht; // Htx*X + Htu*U <= ht.
    matrix *MH, *Mf;   // min 0.5*U^T*MH*U + Mf^T*U.
    matrix *MA, *Mb;   // MA*U <= Mb.
    matrix *gradient_map;         // Mf = gradient_map*x.
    matrix *constraint_state_map; // Mb = ht - constraint_state_map*x.
} CSMPC;

// Precompute a controller for a discrete SS_Model with 1 <= Nu <= Np.
// Q is n by n, R is p by p, and both must be finite and symmetric.
// For each prediction sample, enforce Hx*x[k+i+1] + Hu*u[k+i] <= h.
// Hx is lcon by n, Hu is lcon by p, and h is lcon by 1. Pass three NULLs
// for an unconstrained controller. Inputs after the Nu moves are zero.
// This state-based formulation uses only the model's A and B. An augmented
// reference state, if needed, must already be part of the provided model.
// Mf and Mb initially represent the zero state. Use an empty, new, or freed
// controller. Failure leaves it empty.
bool CSMPC_Init(CSMPC *controller, const SS_Model *model, int Np, int Nu,
                 const matrix *Q, const matrix *R, const matrix *Hx,
                 const matrix *Hu, const matrix *h);

// Release the owned matrices and clear the controller. NULL is accepted.
void CSMPC_Free(CSMPC *controller);

// Update Mf and Mb for the given state, then solve the condensed convex QP.
// x_count must equal n and u_count must equal p*Nu. Apply the first p entries
// to the plant and solve again at the next sample. MH must be positive definite.
// A failed solve leaves U unchanged. Do not use the same controller concurrently.
SS_QP_Status CSMPC_Solve(CSMPC *controller, const float *x, size_t x_count,
                          float *U, size_t u_count);

// Update Mf and Mb and solve with SS_QP_Solve_OPT. Arguments, output order,
// and status codes are the same as for CSMPC_Solve.
SS_QP_Status CSMPC_Solve_OPT(CSMPC *controller, const float *x, size_t x_count,
                              float *U, size_t u_count);

#ifdef __cplusplus
}
#endif

#endif /* SS_MODEL_CONTROL_H */
