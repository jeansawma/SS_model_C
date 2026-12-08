#include "matrix_spectral_detail.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <utility>

// LP64 LAPACK Fortran interface. The final arguments are the lengths of JOBVL
// and JOBVR in the GNU Fortran ABI.
extern "C" void dgeev_(const char *jobvl, const char *jobvr, const int *n,
                       double *a, const int *lda, double *wr, double *wi,
                       double *vl, const int *ldvl, double *vr, const int *ldvr,
                       double *work, const int *lwork, int *info,
                       size_t jobvl_length, size_t jobvr_length);

namespace spectral_detail {
bool compute_eigenpairs(const matrix *input, std::vector<std::complex<double>> &values,
                        std::vector<std::complex<double>> *vectors)
{
    if (!input || !input->data || input->rows <= 0 || input->cols != input->rows ||
        input->rows > INT_MAX / input->rows)
        return false;

    const int n = input->rows;
    const size_t entries = size_t(n) * n;
    std::vector<double> a(entries);
    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            const float value = input->data[size_t(row) * n + col];
            if (!std::isfinite(value))
                return false;
            a[size_t(col) * n + row] = value;
        }
    }

    const char jobvl = 'N';
    const char jobvr = vectors ? 'V' : 'N';
    const int ldvl = 1;
    const int ldvr = vectors ? n : 1;
    std::vector<double> wr(n), wi(n), vr(vectors ? entries : 1);
    double vl = 0.0, work_query = 0.0;
    int work_size = -1, info = 0;
    dgeev_(&jobvl, &jobvr, &n, a.data(), &n, wr.data(), wi.data(), &vl, &ldvl,
           vr.data(), &ldvr, &work_query, &work_size, &info, 1, 1);
    if (info != 0 || !std::isfinite(work_query) || work_query < 1 || work_query > INT_MAX)
        return false;

    work_size = static_cast<int>(work_query);
    std::vector<double> work(work_size);
    dgeev_(&jobvl, &jobvr, &n, a.data(), &n, wr.data(), wi.data(), &vl, &ldvl,
           vr.data(), &ldvr, work.data(), &work_size, &info, 1, 1);
    if (info != 0)
        return false;

    std::vector<std::complex<double>> computed_values(n);
    for (int col = 0; col < n; ++col) {
        if (!std::isfinite(wr[col]) || !std::isfinite(wi[col]))
            return false;
        computed_values[col] = {wr[col], wi[col]};
    }

    if (vectors) {
        for (double entry : vr)
            if (!std::isfinite(entry))
                return false;

        std::vector<std::complex<double>> computed_vectors(entries);
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                // LAPACK stores a conjugate pair in successive real columns,
                // with the real part first and the positive imaginary part second.
                auto &entry = computed_vectors[size_t(row) * n + col];
                if (wi[col] > 0)
                    entry = {vr[size_t(col) * n + row], vr[size_t(col + 1) * n + row]};
                else if (wi[col] < 0)
                    entry = {vr[size_t(col - 1) * n + row], -vr[size_t(col) * n + row]};
                else
                    entry = vr[size_t(col) * n + row];
            }
        }
        *vectors = std::move(computed_vectors);
    }
    values = std::move(computed_values);
    return true;
}
} // namespace spectral_detail

namespace {
bool compute_spectrum(const matrix *input, Complex *values, size_t count,
                      complex_matrix *vectors)
{
    if (!input || !values || input->rows <= 0 || count != size_t(input->rows))
        return false;

    std::vector<std::complex<double>> eigenvalues, eigenvectors;
    if (!spectral_detail::compute_eigenpairs(input, eigenvalues,
                                             vectors ? &eigenvectors : nullptr))
        return false;
    std::vector<Complex> converted_values(count);
    for (size_t i = 0; i < count; ++i)
        if (!spectral_detail::export_complex_value(eigenvalues[i], &converted_values[i]))
            return false;
    if (vectors && !spectral_detail::export_complex_matrix(input->rows, input->cols,
                                                            eigenvectors, vectors))
        return false;

    std::copy(converted_values.begin(), converted_values.end(), values);
    return true;
}
} // namespace

bool Eigenvalues(const matrix *input, Complex *values, size_t count)
{
    return compute_spectrum(input, values, count, nullptr);
}

bool Eigen_Decomposition(const matrix *input, Complex *values, size_t count,
                         complex_matrix *vectors)
{
    return vectors && compute_spectrum(input, values, count, vectors);
}
