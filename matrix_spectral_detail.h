#ifndef MATRIX_SPECTRAL_DETAIL_H
#define MATRIX_SPECTRAL_DETAIL_H

#include "matrix.h"

#include <complex.h>

typedef double complex spectral_scalar;

// Allocate eigenvalues and optional row-major right eigenvectors, with one
// eigenvector per column. The caller frees both arrays. On failure the output
// pointers are unchanged.
bool spectral_compute_eigenpairs(const matrix *input, spectral_scalar **values,
                                 spectral_scalar **vectors);

bool spectral_export_complex_value(spectral_scalar value, Complex *out);
bool spectral_export_complex_matrix(int rows, int cols, const spectral_scalar *data,
                                    complex_matrix *out);

#endif
