#ifndef MATRIX_SPECTRAL_DETAIL_H
#define MATRIX_SPECTRAL_DETAIL_H

#include "matrix.h"

#include <complex>
#include <vector>

namespace spectral_detail {
bool compute_eigenpairs(const matrix *input, std::vector<std::complex<double>> &values,
                        std::vector<std::complex<double>> *vectors);

bool export_complex_value(std::complex<double> value, Complex *out);
bool export_complex_matrix(int rows, int cols,
                           const std::vector<std::complex<double>> &data,
                           complex_matrix *out);
} // namespace spectral_detail

#endif
