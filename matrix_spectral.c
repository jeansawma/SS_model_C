#include "matrix_spectral_detail.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>

// LP64 LAPACK Fortran interface. The final arguments are the lengths of JOBVL
// and JOBVR in the GNU Fortran ABI.
extern void dgeev_(const char *jobvl, const char *jobvr, const int *n,
                   double *a, const int *lda, double *wr, double *wi,
                   double *vl, const int *ldvl, double *vr, const int *ldvr,
                   double *work, const int *lwork, int *info,
                   size_t jobvl_length, size_t jobvr_length);

bool spectral_compute_eigenpairs(const matrix *input, spectral_scalar **values,
                                 spectral_scalar **vectors)
{
    if (!input || !input->data || input->rows <= 0 || input->cols != input->rows ||
        input->rows > INT_MAX / input->rows || !values || values == vectors)
        return false;

    const int n = input->rows;
    if ((size_t)n > SIZE_MAX / sizeof(double) / (size_t)n ||
        (vectors && (size_t)n > SIZE_MAX / sizeof(spectral_scalar) / (size_t)n))
        return false;
    const size_t entries = (size_t)n * n;
    bool success = false;
    spectral_scalar *computed_values = NULL, *computed_vectors = NULL;
    double *work = NULL;
    double *a = malloc(entries * sizeof(*a));
    double *wr = malloc((size_t)n * sizeof(*wr));
    double *wi = malloc((size_t)n * sizeof(*wi));
    double right_unused = 0.0;
    double *vr = vectors ? malloc(entries * sizeof(*vr)) : &right_unused;
    if (!a || !wr || !wi || !vr)
        goto cleanup;

    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            const float value = input->data[(size_t)row * n + col];
            if (!isfinite(value))
                goto cleanup;
            a[(size_t)col * n + row] = value;
        }
    }

    const char jobvl = 'N';
    const char jobvr = vectors ? 'V' : 'N';
    const int ldvl = 1;
    const int ldvr = vectors ? n : 1;
    double vl = 0.0, work_query = 0.0;
    int work_size = -1, info = 0;
    dgeev_(&jobvl, &jobvr, &n, a, &n, wr, wi, &vl, &ldvl,
           vr, &ldvr, &work_query, &work_size, &info, 1, 1);
    if (info != 0 || !isfinite(work_query) || work_query < 1 || work_query > INT_MAX)
        goto cleanup;

    work_size = (int)work_query;
    if ((size_t)work_size > SIZE_MAX / sizeof(*work))
        goto cleanup;
    work = malloc((size_t)work_size * sizeof(*work));
    if (!work)
        goto cleanup;
    dgeev_(&jobvl, &jobvr, &n, a, &n, wr, wi, &vl, &ldvl,
           vr, &ldvr, work, &work_size, &info, 1, 1);
    if (info != 0)
        goto cleanup;

    computed_values = malloc((size_t)n * sizeof(*computed_values));
    if (!computed_values)
        goto cleanup;

    for (int col = 0; col < n; ++col) {
        if (!isfinite(wr[col]) || !isfinite(wi[col]))
            goto cleanup;
        computed_values[col] = wr[col] + wi[col] * I;
    }

    if (vectors) {
        for (size_t i = 0; i < entries; ++i)
            if (!isfinite(vr[i]))
                goto cleanup;

        computed_vectors = malloc(entries * sizeof(*computed_vectors));
        if (!computed_vectors)
            goto cleanup;

        for (int col = 0; col < n; ++col) {
            if ((wi[col] > 0 && col == n - 1) || (wi[col] < 0 && col == 0))
                goto cleanup;

            for (int row = 0; row < n; ++row) {
                // LAPACK stores a conjugate pair in successive real columns,
                // with the real part first and the imaginary part second.
                spectral_scalar entry = vr[(size_t)col * n + row];
                if (wi[col] > 0)
                    entry += vr[(size_t)(col + 1) * n + row] * I;
                else if (wi[col] < 0)
                    entry = vr[(size_t)(col - 1) * n + row] - entry * I;
                computed_vectors[(size_t)row * n + col] = entry;
            }
        }
    }
    success = true;

cleanup:
    free(a);
    free(wr);
    free(wi);
    if (vectors)
        free(vr);
    free(work);
    if (success) {
        *values = computed_values;
        if (vectors)
            *vectors = computed_vectors;
    } else {
        free(computed_values);
        free(computed_vectors);
    }
    return success;
}

static bool compute_spectrum(const matrix *input, Complex *values, size_t count,
                             complex_matrix *vectors)
{
    if (!input || !values || input->rows <= 0 || count != (size_t)input->rows)
        return false;

    spectral_scalar *eigenvalues = NULL, *eigenvectors = NULL;
    if (!spectral_compute_eigenpairs(input, &eigenvalues, vectors ? &eigenvectors : NULL))
        return false;

    Complex *converted_values = malloc(count * sizeof(*converted_values));
    bool success = false;
    if (!converted_values)
        goto cleanup;
    for (size_t i = 0; i < count; ++i)
        if (!spectral_export_complex_value(eigenvalues[i], &converted_values[i]))
            goto cleanup;
    if (vectors && !spectral_export_complex_matrix(input->rows, input->cols,
                                                   eigenvectors, vectors))
        goto cleanup;

    memcpy(values, converted_values, count * sizeof(*values));
    success = true;

cleanup:
    free(eigenvalues);
    free(eigenvectors);
    free(converted_values);
    return success;
}

bool Eigenvalues(const matrix *input, Complex *values, size_t count)
{
    return compute_spectrum(input, values, count, NULL);
}

bool Eigen_Decomposition(const matrix *input, Complex *values, size_t count,
                         complex_matrix *vectors)
{
    return vectors && compute_spectrum(input, values, count, vectors);
}
