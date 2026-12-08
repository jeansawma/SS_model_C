/**
******************************************************************************
* @file    SS_Model.h
* @author  Jean Sawma
* @version V1.0
* @date    09-21-2019
* @brief   Header file
******************************************************************************
*/

#ifndef SS_MODEL_H
#define SS_MODEL_H

#include "matrix.h"
#include "Complex.h"
#include <stdbool.h>
#include <stddef.h>


#ifdef __cplusplus
extern "C" {
#endif

// X is the state vector
// Y is the output vector
// U is the input vector
// Xdot = AX + BU
// Y = CX + DU
typedef struct {
	
	matrix *A;				// matrix A
	matrix *B;				// matrix B
	matrix *C;				// matrix C
	matrix *D;				// matrix D

	volatile int n;			// Length of the state vector
	volatile int p;			// Length of the input vector
	volatile int q;			// Length of the output vector

}SS_Model;

// Initialize a new model or one that has been deleted. Check validity after
// calling the legacy void initializer. The model owns its matrices. Do not
// shallow-copy it. Delete it before initializing it again.
void Init_SS_Model(SS_Model *SS, int n, int p, int q);
// Release owned matrices and clear the model. The dimensions are legacy arguments.
void Delete_SS_Model(SS_Model *SS, int n, int p, int q);




///////////////////////////////////////////////////////////////////////////////
///////////////////////// SS_Model_Simple /////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////

// Each row-major matrix has capacity for N elements.
#define N 36

// X is the state vector
// Y is the output vector
// U is the input vector
// Xdot = AX + BU
// Y = CX + DU
typedef struct {

	float A[N];				// matrix A
	float B[N];				// matrix B
	float C[N];				// matrix C
	float D[N];				// matrix D

	volatile int n;			// Length of the state vector
	volatile int p;			// Length of the input vector
	volatile int q;			// Length of the output vector

}SS_Model_Simple;

// Zero the inline arrays and accept dimensions that fit all four matrices.
void Init_SS_Model_Simple(SS_Model_Simple *SS, int n, int p, int q);



// All dimensions must be positive. Matrices have shapes A(n,n), B(n,p),
// C(q,n), D(q,p). The checked initializer returns false and clears the model
// on invalid dimensions or allocation failure. Use it with a new/deleted model.
bool Try_Init_SS_Model(SS_Model *model, int n, int p, int q);
// Check the dynamic model's dimensions and matrix storage.
bool Is_Valid_SS_Model(const SS_Model *model);
// Check that the declared matrix shapes fit the inline arrays.
bool Is_Valid_SS_Model_Simple(const SS_Model_Simple *model);

// Buffers must have the exact advertised lengths. Rows are stored contiguously.
// The destination may alias an input vector. Failure leaves it unchanged.
// Write the n components of A*x + B*u for a dynamic model.
bool SS_State_Equation(const SS_Model *model, const float *x, size_t x_count,
                       const float *u, size_t u_count, float *result, size_t count);
// Write the n components of A*x + B*u for a fixed-capacity model.
bool SS_State_Equation_Simple(const SS_Model_Simple *model, const float *x, size_t x_count,
                              const float *u, size_t u_count, float *result, size_t count);
// Write the q components of C*x + D*u for a dynamic model.
bool SS_Output(const SS_Model *model, const float *x, size_t x_count,
               const float *u, size_t u_count, float *y, size_t y_count);
// Write the q components of C*x + D*u for a fixed-capacity model.
bool SS_Output_Simple(const SS_Model_Simple *model, const float *x, size_t x_count,
                      const float *u, size_t u_count, float *y, size_t y_count);

typedef enum { SS_CONTINUOUS, SS_DISCRETE } SS_Time_Domain;

// Continuous uses one RK4 step with a positive finite dt and constant input.
// Discrete uses x[k+1] = Ax[k] + Bu[k] and ignores dt.
// Write the next state for a dynamic model.
bool SS_Step(const SS_Model *model, SS_Time_Domain domain, float dt,
             const float *x, size_t x_count, const float *u, size_t u_count,
             float *next, size_t next_count);
// Write the next state for a fixed-capacity model.
bool SS_Step_Simple(const SS_Model_Simple *model, SS_Time_Domain domain, float dt,
                    const float *x, size_t x_count, const float *u, size_t u_count,
                    float *next, size_t next_count);

// Discretize a continuous model for inputs held constant over a positive,
// finite sample period. C and D are copied. The distinct destination must
// be new or have released its matrices. Failure leaves it unchanged.
bool SS_Discretize_ZOH(const SS_Model *continuous, double sample_period,
                       SS_Model *discrete);

// Return newly allocated matrices. Release with deleteMatrix. NULL on failure.
// Return the controllability matrix with n block columns.
matrix *SS_Controllability_Matrix(const SS_Model *model);
// Return the observability matrix with n block rows.
matrix *SS_Observability_Matrix(const SS_Model *model);
// Rank checks use a nonnegative tolerance relative to the largest entry.
// The one-argument checks use a relative tolerance of 1e-7.
// Check controllability with the default tolerance.
bool SS_Is_Controllable(const SS_Model *model);
// Check observability with the default tolerance.
bool SS_Is_Observable(const SS_Model *model);
// Check controllability with a custom relative tolerance.
bool SS_Is_Controllable_With_Tolerance(const SS_Model *model, double tolerance);
// Check observability with a custom relative tolerance.
bool SS_Is_Observable_With_Tolerance(const SS_Model *model, double tolerance);

// G(point) = C(point*I - A)^(-1)B + D, row-major q by p.
// Use point = j*omega for continuous frequency response, or
// point = exp(j*omega*sample_period) for discrete frequency response.
// Returns false for a numerically singular solve or invalid arguments.
bool SS_Transfer_Matrix(const SS_Model *model, Complex point, Complex *result,
                        size_t count);

// Set to 0 in builds that omit the pole calculation and eigensolver.
#ifndef SS_MODEL_ENABLE_POLES
#define SS_MODEL_ENABLE_POLES 1
#endif

#if SS_MODEL_ENABLE_POLES
// Return the n eigenvalues of A, including multiplicities, in an unspecified
// order. In continuous time these are s-plane poles, and in discrete time
// they are z-plane poles. Hidden modes of a nonminimal realization are included.
// count must equal n. Failure leaves poles unchanged.
// Compute the poles of a dynamic model.
bool SS_Poles(const SS_Model *model, Complex *poles, size_t count);
// Compute the poles of a fixed-capacity model.
bool SS_Poles_Simple(const SS_Model_Simple *model, Complex *poles, size_t count);

#endif /* SS_MODEL_ENABLE_POLES */

#ifdef __cplusplus
}
#endif

#endif /* SS_MODEL_H */


