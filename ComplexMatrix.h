#ifndef COMPLEX_MATRIX_H
#define COMPLEX_MATRIX_H

#include "Complex.h"

// Owns row-major data. Initialize with {0}, then release with
// Free_Complex_Matrix. Do not shallow-copy a matrix that owns data.
typedef struct {
    int rows;
    int cols;
    Complex *data;
} complex_matrix;

// Releases the owned data and clears the matrix. NULL is accepted.
void Free_Complex_Matrix(complex_matrix *matrix);

#endif // COMPLEX_MATRIX_H
