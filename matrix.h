/**
******************************************************************************
* @file    matrix.h
* @author  Jean Sawma
* @version V1.0
* @date    09-13-2019
* @brief   Real matrix operations and spectral analysis
******************************************************************************
*/


#ifndef MATRIX_H
#define MATRIX_H

#include <stdbool.h>
#include <stddef.h>

#include "ComplexMatrix.h"

#ifdef __cplusplus
extern "C" {
#endif

// Elements are stored contiguously in row-major order.
typedef struct {
	int rows;
	int cols;
	float * data;
} matrix;

// Functions returning a new matrix return NULL on failure. Release a returned
// matrix and its owned data with deleteMatrix.

// Allocate an uninitialized matrix of the given positive dimensions.
matrix * newMatrix(int rows, int cols);

// Allocate a matrix filled with zeros.
matrix * newZeros(int rows, int cols);

// Allocate a matrix filled with ones.
matrix * newOnes(int rows, int cols);

// Allocate ones on the main diagonal and zeros elsewhere, including for
// rectangular shapes.
matrix * newIdentity(int rows, int cols);

// Release a heap-allocated matrix and its data. Return 0 on success or 1
// for a NULL matrix pointer.
int deleteMatrix(matrix * mtx);

// Return an independent copy of the input matrix and its elements.
matrix * copyMatrix(matrix * mtx);

// Write one element using zero-based row and column indices. Return 0 on
// success, 1 for invalid storage, or 2 for an out-of-bounds index.
int setElement(matrix * mtx, int row, int col, float val);

// Read one element using zero-based row and column indices. Return 0 on
// success, 1 for invalid storage or a NULL output, or 2 for an invalid index.
int getElement(matrix * mtx, int row, int col, float * val);

// Send each element with two decimal places and end each row with CRLF.
// The callback receives a temporary buffer, its byte count, and 0xFFFF.
// Return 0 on success or 1 for invalid input or a formatting failure.
int TransmitMatrix(matrix * mtx, void(*transmit)(char*, unsigned int, unsigned long));

// Return the transpose, with the input's rows and columns interchanged.
matrix* transpose(matrix * in);

// Return the elementwise negation of the input matrix.
matrix * Mmatrix(matrix * mtx1);

// Return mtx1 + mtx2 for matrices of the same shape.
matrix * sum(matrix * mtx1, matrix * mtx2);

// Fill mtx1 from the leading row-major elements of mtx2. Invalid storage
// or a source with fewer elements than the destination causes no write.
void equal_mat(matrix * mtx1, matrix * mtx2);

// Return mtx1 - mtx2 for matrices of the same shape.
matrix * sub(matrix * mtx1, matrix * mtx2);

// Return mtx1 * mtx2. The first matrix must have as many columns as the
// second matrix has rows.
matrix * product(matrix * mtx1, matrix * mtx2);

// Return a new matrix with each element of mtx1 multiplied by a.
matrix * product_cst(matrix * mtx1, float a);

// Return the inverse of a square matrix using Gauss-Jordan elimination.
// A non-NULL state receives 0 on success and 1 on failure. A NULL state
// makes the operation fail.
matrix * Inv_Mat(matrix * mtx1,int * state);

// Return the eigenvalues of a finite square matrix, with algebraic multiplicity.
// Supply one element per row and pass the row count as count. The solver
// chooses the order and puts complex conjugate pairs next to each other.
// The function writes values only on success.
bool Eigenvalues(const matrix *input, Complex *values, size_t count);

// Write eigenvalues as in Eigenvalues. Each column of the row-major vectors
// matrix is a unit-norm right eigenvector
// for the corresponding eigenvalue. A defective matrix can return dependent
// eigenvectors. The values buffer must be separate from vectors->data.
// Initialize vectors with {0} before the first call and free with
// Free_Complex_Matrix when finished. The function replaces vectors on
// success and leaves both outputs unchanged on failure.
bool Eigen_Decomposition(const matrix *input, Complex *values, size_t count,
                         complex_matrix *vectors);

// Compute J and a basis P satisfying A*P = P*J within numerical precision.
// Jordan blocks have ones on the
// superdiagonal. The output objects must be distinct. Relative tolerance
// must be between 0 and 1 (exclusive) and controls numerical rank decisions.
// Initialize both matrices with {0} and free with Free_Complex_Matrix
// when finished. Success replaces both matrices. Failure leaves both
// matrices unchanged, including if the decomposition cannot be verified.
bool Jordan_Form(const matrix *input, complex_matrix *jordan, complex_matrix *basis,
                 double tolerance);

#ifdef __cplusplus
}
#endif

#endif /* MATRIX_H */



