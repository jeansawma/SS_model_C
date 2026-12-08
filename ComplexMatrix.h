#ifndef COMPLEX_MATRIX_H
#define COMPLEX_MATRIX_H

#include "Complex.h"

#ifdef __cplusplus
extern "C" {
#endif

// Owns its element buffer. Element (row, col) is at data[row * cols + col].
// Initialize with {0}, keep ownership in one object, and release the buffer
// with Free_Complex_Matrix.
typedef struct {
    int rows;
    int cols;
    Complex *data;
} complex_matrix;

// Releases the owned data and clears the matrix. NULL is accepted.
void Free_Complex_Matrix(complex_matrix *matrix);

#ifdef __cplusplus
}
#endif

#endif // COMPLEX_MATRIX_H
