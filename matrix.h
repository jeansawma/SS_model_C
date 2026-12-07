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


#endif /* MATRIX_H */



