#include "matrix_spectral_detail.h"

#include <cmath>
#include <limits>
#include <utility>

namespace spectral_detail {
bool export_complex_value(std::complex<double> value, Complex *out)
{
    const double max = std::numeric_limits<float>::max();
    if (!out || !std::isfinite(value.real()) || !std::isfinite(value.imag()) ||
        std::abs(value.real()) > max || std::abs(value.imag()) > max)
        return false;
    *out = createComplex(static_cast<float>(value.real()), static_cast<float>(value.imag()));
    return true;
}

bool export_complex_matrix(int rows, int cols, const std::vector<std::complex<double>> &data,
                           complex_matrix *out)
{
    if (!out || rows <= 0 || cols <= 0)
        return false;
    const size_t width = static_cast<size_t>(cols);
    if (data.size() % width != 0 || data.size() / width != static_cast<size_t>(rows))
        return false;

    complex_matrix result;
    result.rows = rows;
    result.cols = cols;
    result.data.resize(data.size());
    for (size_t i = 0; i < data.size(); ++i)
        if (!export_complex_value(data[i], &result.data[i]))
            return false;
    *out = std::move(result);
    return true;
}
} // namespace spectral_detail
