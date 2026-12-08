/**
******************************************************************************
* @file    matrix.h
* @author  Jean Sawma
* @version V1.0
* @date    09-13-2019
* @brief   Header file
******************************************************************************
*/


#ifndef MATRIX_H
#define MATRIX_H

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
#include "ComplexMatrix.h"
#endif

typedef struct {
	int rows;
	int cols;
	float * data;
} matrix;

// Create new matrix 
matrix * newMatrix(int rows, int cols);

// Create a matrix filled with zeros
matrix * newZeros(int rows, int cols);

// Create a matrix filled with one
matrix * newOnes(int rows, int cols);

// Create an identity matrix
matrix * newIdentity(int rows, int cols);

// Delete a matrix
int deleteMatrix(matrix * mtx);

// Copy a matrix
matrix * copyMatrix(matrix * mtx);

// Set an element ina matrix
int setElement(matrix * mtx, int row, int col, float val);

//Get an element in a matrix
int getElement(matrix * mtx, int row, int col, float * val);

// Transmit a matrix
int TransmitMatrix(matrix * mtx, void(*transmit)(char*, unsigned int, unsigned long));

// Compute the transpose of a matrix
matrix* transpose(matrix * in);

// Compute - mtx1
matrix * Mmatrix(matrix * mtx1);

// Compute the sum of two matrices
matrix * sum(matrix * mtx1, matrix * mtx2);

// Compute the sum of two matrices
void equal_mat(matrix * mtx1, matrix * mtx2);

// Compute the sub of two matrices
matrix * sub(matrix * mtx1, matrix * mtx2);

// Compute the product of two matrices
matrix * product(matrix * mtx1, matrix * mtx2);

// Compute the product of two matrices
matrix * product_cst(matrix * mtx1, float a);

// Compute the inverse of a matrix
matrix * Inv_Mat(matrix * mtx1,int * state);



#ifdef __cplusplus
// Return the eigenvalues of a finite square matrix, with algebraic multiplicity.
// The values buffer must hold exactly count == input->rows entries. The solver
// chooses the order and puts complex conjugate pairs next to each other.
// The values buffer is unchanged on failure.
bool Eigenvalues(const matrix *input, Complex *values, size_t count);

// Each column of the row-major vectors matrix is a unit-norm right eigenvector
// for the corresponding eigenvalue. A defective matrix can return dependent
// eigenvectors. The values buffer must be separate from vectors->data.
// Both outputs are unchanged on failure.
bool Eigen_Decomposition(const matrix *input, Complex *values, size_t count,
                         complex_matrix *vectors);

// Compute J and a basis P with A*P = P*J. Jordan blocks have ones on the
// superdiagonal. The output objects must be distinct. Relative tolerance
// must be between 0 and 1 (exclusive) and controls numerical rank decisions.
// Returns false when a numerical decomposition cannot be verified, leaving
// both outputs unchanged.
bool Jordan_Form(const matrix *input, complex_matrix *jordan, complex_matrix *basis,
                 double tolerance = 1e-8);
#endif

#endif /* MATRIX_H */



