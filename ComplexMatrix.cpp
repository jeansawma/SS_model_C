#include "matrix_spectral_detail.h"

#include <float.h>
#include <math.h>
#include <stdint.h>

void Free_Complex_Matrix(complex_matrix *matrix)
{
    if (matrix) {
        free(matrix->data);
        *matrix = (complex_matrix){0};
    }
}

bool spectral_export_complex_value(spectral_scalar value, Complex *out)
{
    const double real = creal(value);
    const double imag = cimag(value);
    if (!out || !isfinite(real) || !isfinite(imag) ||
        fabs(real) > FLT_MAX || fabs(imag) > FLT_MAX)
        return false;

    *out = createComplex((float)real, (float)imag);
    return true;
}

bool spectral_export_complex_matrix(int rows, int cols, const spectral_scalar *data,
                                    complex_matrix *out)
{
    if (!out || !data || rows <= 0 || cols <= 0 ||
        (size_t)rows > SIZE_MAX / sizeof(Complex) / (size_t)cols)
        return false;

    const size_t entries = (size_t)rows * cols;
    complex_matrix result = {rows, cols, malloc(entries * sizeof(*result.data))};
    if (!result.data)
        return false;

    for (size_t i = 0; i < entries; ++i) {
        if (!spectral_export_complex_value(data[i], &result.data[i])) {
            Free_Complex_Matrix(&result);
            return false;
        }
    }

    Free_Complex_Matrix(out);
    *out = result;
    return true;
}
