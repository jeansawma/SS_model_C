#include "matrix.h"
#include "SS_Port.h"

#include <float.h>
#include <math.h>

// LAPACK COMPLEX*16 uses two adjacent doubles in real/imaginary order.
typedef char LapackComplexLayoutCheck[
    offsetof(ComplexDouble, real) == 0 &&
    offsetof(ComplexDouble, imag) == sizeof(double) &&
    sizeof(ComplexDouble) == 2 * sizeof(double) ? 1 : -1];

#ifdef __cplusplus
extern "C" {
#endif

// LP64 LAPACK eigensolver for nonsymmetric real matrices.
// The trailing arguments are GNU Fortran CHARACTER lengths.
extern void dgeev_(const char *jobvl, const char *jobvr, const int *n,
                   double *a, const int *lda, double *wr, double *wi,
                   double *vl, const int *ldvl, double *vr, const int *ldvr,
                   double *work, const int *lwork, int *info,
                   size_t jobvl_length, size_t jobvr_length);

// LP64 LAPACK singular-value decomposition for complex matrices.
// The trailing arguments are GNU Fortran CHARACTER lengths.
extern void zgesvd_(const char *jobu, const char *jobvt, const int *m, const int *n,
                    ComplexDouble *a, const int *lda, double *s, ComplexDouble *u,
                    const int *ldu, ComplexDouble *vt, const int *ldvt,
                    ComplexDouble *work, const int *lwork, double *rwork, int *info,
                    size_t jobu_len, size_t jobvt_len);

#ifdef __cplusplus
}
#endif

/* Complex matrix ownership and conversions. */

// Release row-major data and clear the owning output object.
void Free_Complex_Matrix(complex_matrix *matrix)
{
    if (matrix) {
        free(matrix->data);
        matrix->rows = 0;
        matrix->cols = 0;
        matrix->data = NULL;
    }
}

// Convert a finite result to the library's single-precision Complex type.
static bool spectral_export_complex_value(ComplexDouble value, Complex *out)
{
    const double real = value.real;
    const double imag = value.imag;
    if (!out || !isfinite(real) || !isfinite(imag) ||
        fabs(real) > FLT_MAX || fabs(imag) > FLT_MAX)
        return false;

    *out = createComplex((float)real, (float)imag);
    return true;
}

// Convert each row-major entry before replacing the existing output buffer.
static bool spectral_export_complex_matrix(int rows, int cols, const ComplexDouble *data,
                                    complex_matrix *out)
{
    if (!out || !data || rows <= 0 || cols <= 0 ||
        (size_t)rows > SS_SIZE_MAX / sizeof(Complex) / (size_t)cols)
        return false;

    const size_t entries = (size_t)rows * cols;
    complex_matrix result = {rows, cols, NULL};
    result.data = (Complex *)malloc(entries * sizeof(*result.data));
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

/* Eigenvalues and right eigenvectors. */

// Allocate eigenvalues and optional row-major right eigenvectors from DGEEV.
// Transfer ownership to the caller only after the computation succeeds.
static bool spectral_compute_eigenpairs(const matrix *input, ComplexDouble **values,
                                 ComplexDouble **vectors)
{
    if (!input || !input->data || input->rows <= 0 || input->cols != input->rows ||
        input->rows > SS_INT_MAX / input->rows || !values || values == vectors)
        return false;

    const int n = input->rows;
    if ((size_t)n > SS_SIZE_MAX / sizeof(double) / (size_t)n ||
        (vectors && (size_t)n > SS_SIZE_MAX / sizeof(ComplexDouble) / (size_t)n))
        return false;
    const size_t entries = (size_t)n * n;
    bool success = false;
    ComplexDouble *computed_values = NULL, *computed_vectors = NULL;
    double *work = NULL;
    double *a = (double *)malloc(entries * sizeof(*a));
    double *wr = (double *)malloc((size_t)n * sizeof(*wr));
    double *wi = (double *)malloc((size_t)n * sizeof(*wi));
    double right_unused = 0.0;
    double *vr = vectors ? (double *)malloc(entries * sizeof(*vr)) : &right_unused;
    const char jobvl = 'N';
    const char jobvr = vectors ? 'V' : 'N';
    const int ldvl = 1;
    const int ldvr = vectors ? n : 1;
    double vl = 0.0, work_query = 0.0;
    int work_size = -1, info = 0;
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

    dgeev_(&jobvl, &jobvr, &n, a, &n, wr, wi, &vl, &ldvl,
           vr, &ldvr, &work_query, &work_size, &info, 1, 1);
    if (info != 0 || !isfinite(work_query) || work_query < 1 || work_query > SS_INT_MAX)
        goto cleanup;

    work_size = (int)work_query;
    if ((size_t)work_size > SS_SIZE_MAX / sizeof(*work))
        goto cleanup;
    work = (double *)malloc((size_t)work_size * sizeof(*work));
    if (!work)
        goto cleanup;
    dgeev_(&jobvl, &jobvr, &n, a, &n, wr, wi, &vl, &ldvl,
           vr, &ldvr, work, &work_size, &info, 1, 1);
    if (info != 0)
        goto cleanup;

    computed_values = (ComplexDouble *)malloc((size_t)n * sizeof(*computed_values));
    if (!computed_values)
        goto cleanup;

    for (int col = 0; col < n; ++col) {
        if (!isfinite(wr[col]) || !isfinite(wi[col]))
            goto cleanup;
        computed_values[col] = complex_double_create(wr[col], wi[col]);
    }

    if (vectors) {
        for (size_t i = 0; i < entries; ++i)
            if (!isfinite(vr[i]))
                goto cleanup;

        computed_vectors = (ComplexDouble *)malloc(entries * sizeof(*computed_vectors));
        if (!computed_vectors)
            goto cleanup;

        for (int col = 0; col < n; ++col) {
            if ((wi[col] > 0 && col == n - 1) || (wi[col] < 0 && col == 0))
                goto cleanup;

            for (int row = 0; row < n; ++row) {
                // LAPACK stores a conjugate pair in successive real columns,
                // with the real part first and the imaginary part second.
                double real = vr[(size_t)col * n + row];
                double imag = 0;
                if (wi[col] > 0)
                    imag = vr[(size_t)(col + 1) * n + row];
                else if (wi[col] < 0) {
                    imag = -real;
                    real = vr[(size_t)(col - 1) * n + row];
                }
                computed_vectors[(size_t)row * n + col] = complex_double_create(real, imag);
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

// Convert the requested spectral results before updating the caller's outputs.
static bool compute_spectrum(const matrix *input, Complex *values, size_t count,
                             complex_matrix *vectors)
{
    if (!input || !values || input->rows <= 0 || count != (size_t)input->rows)
        return false;

    ComplexDouble *eigenvalues = NULL, *eigenvectors = NULL;
    if (!spectral_compute_eigenpairs(input, &eigenvalues, vectors ? &eigenvectors : NULL))
        return false;

    Complex *converted_values = (Complex *)malloc(count * sizeof(*converted_values));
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

// Return the spectrum of a real square matrix with algebraic multiplicity.
bool Eigenvalues(const matrix *input, Complex *values, size_t count)
{
    return compute_spectrum(input, values, count, NULL);
}

// Return eigenvalues and corresponding unit right eigenvector columns.
bool Eigen_Decomposition(const matrix *input, Complex *values, size_t count,
                         complex_matrix *vectors)
{
    return vectors && compute_spectrum(input, values, count, vectors);
}

/* Jordan form and generalized eigenvector basis. */

typedef struct {
    ComplexDouble *data;
    size_t count;
} Basis;

typedef struct {
    ComplexDouble center;
    size_t multiplicity;
    size_t left;
    size_t right;
    double radius;
} Cluster;

typedef struct {
    ComplexDouble *columns;  /* Column-major chain vectors. */
    ComplexDouble *diagonal;
    bool *linked;              /* Column k follows column k-1 in its chain. */
    size_t used;
} Chains;

// Compute singular values and, if requested, the right singular vectors.
static bool singular_values(ComplexDouble *column_major, int n, double *values,
                            ComplexDouble *right)
{
    const int one = 1;
    const char no_left = 'N';
    const char right_job = right ? 'A' : 'N';
    const int ldvt = right ? n : one;
    ComplexDouble unused = {0, 0}, query = {0, 0};
    double *real_work = (double *)malloc((size_t)5 * n * sizeof(*real_work));
    if (!real_work)
        return false;
    ComplexDouble *vt = right ? right : &unused;
    int lwork = -1, info = 0;
    zgesvd_(&no_left, &right_job, &n, &n, column_major, &n, values, &unused, &one,
            vt, &ldvt, &query, &lwork, real_work, &info, 1, 1);
    const double requested = query.real;
    if (info != 0 || !isfinite(requested) || requested < 1 || requested > SS_INT_MAX ||
        requested > SS_SIZE_MAX / sizeof(ComplexDouble)) {
        free(real_work);
        return false;
    }
    lwork = (int)requested;
    ComplexDouble *work = (ComplexDouble *)malloc((size_t)lwork * sizeof(*work));
    if (!work) {
        free(real_work);
        return false;
    }
    zgesvd_(&no_left, &right_job, &n, &n, column_major, &n, values, &unused, &one,
            vt, &ldvt, work, &lwork, real_work, &info, 1, 1);
    free(work);
    free(real_work);
    return info == 0;
}

// Compute the Euclidean norm without squaring unscaled components.
static double vector_norm(const ComplexDouble *vector, size_t length)
{
    double norm = 0;
    for (size_t i = 0; i < length; ++i)
        norm = hypot(norm, complex_double_magnitude(vector[i]));
    return norm;
}

// Check numerical column independence after normalizing column scales.
static bool independent(const ComplexDouble *columns, int order, double tolerance)
{
    const size_t n = (size_t)order;
    bool ok = false;
    ComplexDouble *normalized = (ComplexDouble *)malloc(n * n * sizeof(*normalized));
    double *values = (double *)malloc(n * sizeof(*values));
    if (!normalized || !values)
        goto cleanup;
    for (size_t j = 0; j < n; ++j) {
        double scale = 0;
        for (size_t i = 0; i < n; ++i)
            scale = fmax(scale, complex_double_magnitude(columns[j * n + i]));
        if (scale == 0 || !isfinite(scale))
            goto cleanup;
        const ComplexDouble divisor = complex_double_create(scale, 0);
        for (size_t i = 0; i < n; ++i)
            normalized[j * n + i] = complex_double_divide(columns[j * n + i], divisor);
    }
    ok = singular_values(normalized, order, values, NULL) &&
         values[n - 1] > tolerance * values[0];

cleanup:
    free(normalized);
    free(values);
    return ok;
}

// Multiply a row-major square matrix by a vector.
static void apply(const ComplexDouble *a, const ComplexDouble *x,
                  ComplexDouble *y, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        ComplexDouble total = {0, 0};
        for (size_t k = 0; k < n; ++k)
            total = complex_double_add(total, complex_double_multiply(a[i * n + k], x[k]));
        y[i] = total;
    }
}

// Multiply two row-major square matrices into a separate output buffer.
static void multiply(const ComplexDouble *a, const ComplexDouble *b,
                     ComplexDouble *result, size_t n)
{
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            ComplexDouble total = {0, 0};
            for (size_t k = 0; k < n; ++k)
                total = complex_double_add(total, complex_double_multiply(a[i * n + k], b[k * n + j]));
            result[i * n + j] = total;
        }
}

// Find an orthonormal kernel basis using right singular vectors.
static bool null_space(const ComplexDouble *power, const ComplexDouble *bounds,
                       int order, double tolerance, double noise_floor, Basis *kernel)
{
    const size_t n = (size_t)order;
    bool ok = false;
    ComplexDouble *column_major = (ComplexDouble *)malloc(n * n * sizeof(*column_major));
    ComplexDouble *vt = (ComplexDouble *)malloc(n * n * sizeof(*vt));
    double *values = (double *)malloc(n * sizeof(*values));
    double cutoff;
    size_t first = 0;
    if (!column_major || !vt || !values)
        goto cleanup;

    // Scale each row by its bound before cancellation so roundoff in
    // a zero row of a matrix power does not become a pivot.
    for (size_t i = 0; i < n; ++i) {
        double scale = 0;
        if (bounds)
            for (size_t j = 0; j < n; ++j)
                scale += bounds[i * n + j].real;
        if (scale == 0)
            scale = 1;
        const ComplexDouble divisor = complex_double_create(scale, 0);
        for (size_t j = 0; j < n; ++j)
            column_major[j * n + i] = complex_double_divide(power[i * n + j], divisor);
    }
    if (!singular_values(column_major, order, values, vt))
        goto cleanup;

    cutoff = fmax(tolerance * (bounds ? 1 : values[0]), noise_floor);
    while (first < n && values[first] > cutoff)
        ++first;
    kernel->count = n - first;
    if (kernel->count > 0) {
        kernel->data = (ComplexDouble *)malloc(kernel->count * n * sizeof(*kernel->data));
        if (!kernel->data)
            goto cleanup;
        for (size_t k = first; k < n; ++k)
            for (size_t j = 0; j < n; ++j)
                kernel->data[(k - first) * n + j] = complex_double_conjugate(vt[j * n + k]);
    }
    ok = true;

cleanup:
    free(column_major);
    free(vt);
    free(values);
    return ok;
}

// Subtract the components along the accepted orthonormal chain heads.
static void remove_projections(ComplexDouble *vector, const Basis *heads, size_t n)
{
    for (size_t k = 0; k < heads->count; ++k) {
        const ComplexDouble *head = heads->data + k * n;
        ComplexDouble projection = {0, 0};
        for (size_t i = 0; i < n; ++i) {
            const ComplexDouble component =
                complex_double_multiply(complex_double_conjugate(head[i]), vector[i]);
            projection = complex_double_add(projection, component);
        }
        for (size_t i = 0; i < n; ++i)
            vector[i] = complex_double_subtract(vector[i], complex_double_multiply(projection, head[i]));
    }
}

// Check the eigenvector and predecessor equations for one Jordan chain.
static bool chain_residual(const matrix *a, ComplexDouble eigenvalue,
                           const ComplexDouble *columns, size_t length,
                           double tolerance, double rounding)
{
    const size_t n = (size_t)a->rows;
    double *scales = (double *)malloc(n * sizeof(*scales));
    double *errors = (double *)malloc(n * sizeof(*errors));
    double *arithmetic = (double *)malloc(n * sizeof(*arithmetic));
    bool ok = false;
    if (!scales || !errors || !arithmetic)
        goto cleanup;

    for (size_t k = 0; k < length; ++k) {
        const ComplexDouble *column = columns + k * n;
        double max_scale = 0, max_component = 0;
        for (size_t i = 0; i < n; ++i)
            max_component = fmax(max_component, complex_double_magnitude(column[i]));
        for (size_t i = 0; i < n; ++i) {
            const ComplexDouble eigen_term = complex_double_multiply(eigenvalue, column[i]);
            ComplexDouble residual = complex_double_scale(eigen_term, -1);
            scales[i] = complex_double_magnitude(eigen_term);
            if (k > 0) {
                const ComplexDouble predecessor = columns[(k - 1) * n + i];
                residual = complex_double_subtract(residual, predecessor);
                scales[i] += complex_double_magnitude(predecessor);
            }
            double row_sum = complex_double_magnitude(eigenvalue);
            for (size_t j = 0; j < n; ++j) {
                const double coefficient = a->data[i * n + j];
                const ComplexDouble term = complex_double_scale(column[j], coefficient);
                row_sum += fabs(coefficient);
                residual = complex_double_add(residual, term);
                scales[i] += complex_double_magnitude(term);
            }
            errors[i] = complex_double_magnitude(residual);
            arithmetic[i] = 16 * n * DBL_EPSILON * row_sum * max_component;
            max_scale = fmax(max_scale, scales[i]);
        }
        for (size_t i = 0; i < n; ++i)
            if (!isfinite(errors[i]) ||
                errors[i] > tolerance * scales[i] + rounding * max_scale + arithmetic[i])
                goto cleanup;
    }
    ok = true;

cleanup:
    free(scales);
    free(errors);
    free(arithmetic);
    return ok;
}

// Generate predecessor vectors from a generalized eigenvector at the chain end.
static bool append_chain(const matrix *a, const ComplexDouble *shifted, const Basis *kernel,
                         size_t best, size_t length, ComplexDouble eigenvalue, double tolerance,
                         Chains *chains, size_t first)
{
    const size_t n = (size_t)a->rows;
    if (first > n || length > n - first)
        return false;
    ComplexDouble *columns = chains->columns + first * n;
    memcpy(columns + (length - 1) * n, kernel->data + best * n, n * sizeof(*columns));
    for (size_t k = length - 1; k > 0; --k) {
        apply(shifted, columns + k * n, columns + (k - 1) * n, n);
        // Scale the entire chain together to preserve N*p[k] = p[k-1].
        const double norm = vector_norm(columns + (k - 1) * n, n);
        if (norm > 1) {
            const ComplexDouble divisor = complex_double_create(norm, 0);
            for (size_t i = (k - 1) * n; i < length * n; ++i)
                columns[i] = complex_double_divide(columns[i], divisor);
        }
    }
    if (!chain_residual(a, eigenvalue, columns, length, tolerance, 32 * n * DBL_EPSILON))
        return false;
    for (size_t k = 0; k < length; ++k) {
        chains->diagonal[first + k] = eigenvalue;
        chains->linked[first + k] = k > 0;
    }
    return true;
}

// Work from the longest chain to the shortest, selecting independent heads.
static bool recover_chains(const matrix *a, const Cluster *cluster, const ComplexDouble *shifted,
                           const ComplexDouble *normalized, const Basis *kernels,
                           const size_t *increments, size_t longest, double tolerance, Chains *chains)
{
    const size_t n = (size_t)a->rows;
    bool ok = false;
    Basis heads = {NULL, 0};
    heads.data = (ComplexDouble *)malloc(cluster->multiplicity * n * sizeof(*heads.data));
    ComplexDouble *candidates = (ComplexDouble *)malloc(cluster->multiplicity * n * sizeof(*candidates));
    ComplexDouble *head = (ComplexDouble *)malloc(n * sizeof(*head));
    ComplexDouble *best_head = (ComplexDouble *)malloc(n * sizeof(*best_head));
    size_t first = chains->used;
    if (!heads.data || !candidates || !head || !best_head)
        goto cleanup;

    for (size_t length = longest; length > 0; --length) {
        const size_t count = increments[length - 1] - increments[length];
        if (count == 0)
            continue;
        const Basis *kernel = kernels + length - 1;
        double max_norm = 0;
        for (size_t i = 0; i < kernel->count; ++i) {
            ComplexDouble *candidate = candidates + i * n;
            memcpy(candidate, kernel->data + i * n, n * sizeof(*candidate));
            for (size_t k = 1; k < length; ++k) {
                apply(normalized, candidate, head, n);
                memcpy(candidate, head, n * sizeof(*candidate));
            }
            max_norm = fmax(max_norm, vector_norm(candidate, n));
        }

        for (size_t taken = 0; taken < count; ++taken) {
            size_t best = 0;
            double best_norm = 0;
            for (size_t i = 0; i < kernel->count; ++i) {
                memcpy(head, candidates + i * n, n * sizeof(*head));
                remove_projections(head, &heads, n);
                remove_projections(head, &heads, n);
                const double norm = vector_norm(head, n);
                if (norm > best_norm) {
                    best = i;
                    best_norm = norm;
                    memcpy(best_head, head, n * sizeof(*best_head));
                }
            }
            if (best_norm <= tolerance * max_norm ||
                !append_chain(a, shifted, kernel, best, length, cluster->center,
                              tolerance, chains, first))
                goto cleanup;
            const ComplexDouble divisor = complex_double_create(best_norm, 0);
            for (size_t i = 0; i < n; ++i)
                heads.data[heads.count * n + i] = complex_double_divide(best_head[i], divisor);
            ++heads.count;
            first += length;
        }
    }
    chains->used = first;
    ok = true;

cleanup:
    free(heads.data);
    free(candidates);
    free(head);
    free(best_head);
    return ok;
}

// Use successive kernel dimensions to infer block lengths within one cluster.
static bool append_chains(const matrix *a, const Cluster *cluster, double tolerance,
                          bool equilibrate, Chains *chains)
{
    const size_t n = (size_t)a->rows;
    const size_t bytes = n * n * sizeof(ComplexDouble);
    bool ok = false;
    ComplexDouble *shifted = (ComplexDouble *)malloc(bytes);
    ComplexDouble *normalized = (ComplexDouble *)malloc(bytes);
    ComplexDouble *power = (ComplexDouble *)malloc(bytes);
    ComplexDouble *work = (ComplexDouble *)malloc(bytes);
    ComplexDouble *absolute = equilibrate ? (ComplexDouble *)malloc(bytes) : NULL;
    ComplexDouble *bounds = equilibrate ? (ComplexDouble *)malloc(bytes) : NULL;
    Basis *kernels = (Basis *)calloc(cluster->multiplicity, sizeof(*kernels));
    size_t *increments = (size_t *)calloc(cluster->multiplicity + 1, sizeof(*increments));
    double scale = 0;
    ComplexDouble divisor;
    size_t nullity = 0, longest = 0;
    if (!shifted || !normalized || !power || !work || !kernels || !increments ||
        (equilibrate && (!absolute || !bounds)))
        goto cleanup;

    for (size_t i = 0; i < n; ++i) {
        double row_sum = 0;
        for (size_t j = 0; j < n; ++j) {
            ComplexDouble *entry = shifted + i * n + j;
            *entry = complex_double_create(a->data[i * n + j], 0);
            if (i == j)
                *entry = complex_double_subtract(*entry, cluster->center);
            row_sum += complex_double_magnitude(*entry);
        }
        scale = fmax(scale, row_sum);
    }
    if (scale == 0)
        scale = 1;
    divisor = complex_double_create(scale, 0);
    for (size_t i = 0; i < n * n; ++i) {
        normalized[i] = complex_double_divide(shifted[i], divisor);
        power[i] = normalized[i];
        if (equilibrate) {
            absolute[i] = complex_double_create(complex_double_magnitude(normalized[i]), 0);
            bounds[i] = absolute[i];
        }
    }

    // dim ker(N^k) - dim ker(N^(k-1)) counts blocks of size at least k.
    for (size_t k = 1; k <= cluster->multiplicity; ++k) {
        Basis *kernel = kernels + k - 1;
        if (!null_space(power, bounds, a->rows, tolerance, 16 * k * n * DBL_EPSILON, kernel) ||
            kernel->count <= nullity || kernel->count > cluster->multiplicity)
            goto cleanup;
        increments[k - 1] = kernel->count - nullity;
        if (k > 1 && increments[k - 1] > increments[k - 2])
            goto cleanup;
        nullity = kernel->count;
        if (nullity == cluster->multiplicity) {
            longest = k;
            break;
        }
        multiply(power, normalized, work, n);
        memcpy(power, work, bytes);
        if (equilibrate) {
            multiply(bounds, absolute, work, n);
            memcpy(bounds, work, bytes);
        }
    }
    if (longest > 0)
        ok = recover_chains(a, cluster, shifted, normalized, kernels, increments,
                            longest, tolerance, chains);

cleanup:
    if (kernels)
        for (size_t k = 0; k < cluster->multiplicity; ++k)
            free(kernels[k].data);
    free(kernels);
    free(increments);
    free(shifted);
    free(normalized);
    free(power);
    free(work);
    free(absolute);
    free(bounds);
    return ok;
}

// Group nearby roots in a tree so uncertain clusters can be split and retried.
static Cluster *cluster_tree(const ComplexDouble *eigenvalues, size_t n)
{
    Cluster *tree = (Cluster *)malloc((2 * n - 1) * sizeof(*tree));
    size_t *active = (size_t *)malloc(n * sizeof(*active));
    if (!tree || !active) {
        free(tree);
        free(active);
        return NULL;
    }
    size_t next = n;
    for (size_t i = 0; i < n; ++i) {
        active[i] = i;
        const Cluster leaf = {eigenvalues[i], 1, 0, 0, 0};
        tree[i] = leaf;
    }
    for (size_t count = n; count > 1; --count) {
        size_t first = 0, second = 1;
        double nearest = INFINITY;
        for (size_t i = 0; i < count; ++i) {
            for (size_t j = i + 1; j < count; ++j) {
                const ComplexDouble delta = complex_double_subtract(tree[active[i]].center,
                                                                     tree[active[j]].center);
                const double distance = complex_double_magnitude(delta);
                if (distance < nearest) {
                    first = i;
                    second = j;
                    nearest = distance;
                }
            }
        }
        const Cluster *left = tree + active[first], *right = tree + active[second];
        const size_t multiplicity = left->multiplicity + right->multiplicity;
        ComplexDouble center = left->center;
        if (left->center.real != right->center.real || left->center.imag != right->center.imag) {
            const ComplexDouble sum =
                complex_double_add(complex_double_scale(left->center, (double)left->multiplicity),
                                   complex_double_scale(right->center, (double)right->multiplicity));
            center = complex_double_divide(sum, complex_double_create((double)multiplicity, 0));
        }
        const double radius =
            fmax(left->radius + complex_double_magnitude(complex_double_subtract(left->center, center)),
                 right->radius + complex_double_magnitude(complex_double_subtract(right->center, center)));
        const Cluster merged = {center, multiplicity, active[first], active[second], radius};
        tree[next] = merged;
        active[first] = next++;
        memmove(active + second, active + second + 1, (count - second - 1) * sizeof(*active));
    }
    free(active);
    return tree;
}

// Write one ordinary eigenvector as a Jordan chain of length one.
static bool append_eigenvector(const ComplexDouble *vectors, ComplexDouble value,
                               size_t j, size_t n, Chains *chains)
{
    if (chains->used >= n)
        return false;
    const size_t column = chains->used++;
    for (size_t i = 0; i < n; ++i)
        chains->columns[column * n + i] = vectors[i * n + j];
    chains->diagonal[column] = value;
    chains->linked[column] = false;
    return true;
}

// Try the current eigenvalue cluster and recurse into its children on failure.
static bool build_chains(const matrix *a, const Cluster *tree, size_t index,
                         const ComplexDouble *vectors, double scale, double tolerance,
                         bool triangular, Chains *chains)
{
    const Cluster *cluster = tree + index;
    if (cluster->multiplicity == 1)
        return append_eigenvector(vectors, cluster->center, index, (size_t)a->rows, chains);

    // A size-k block can split by O(epsilon^(1/k)) in the eigensolver.
    // A candidate cluster must pass the numerical rank and residual checks.
    const double split = 8 * pow(DBL_EPSILON, 1.0 / cluster->multiplicity);
    const double radius_limit = triangular ? 0 : scale * (tolerance + split);
    if (cluster->radius <= radius_limit &&
        (append_chains(a, cluster, tolerance, false, chains) ||
         append_chains(a, cluster, tolerance, true, chains)))
        return true;
    return build_chains(a, tree, cluster->left, vectors, scale, tolerance, triangular, chains) &&
           build_chains(a, tree, cluster->right, vectors, scale, tolerance, triangular, chains);
}

// Switch between row-major and column-major storage in place.
static void transpose_square(ComplexDouble *data, size_t n)
{
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < i; ++j) {
            const ComplexDouble tmp = data[i * n + j];
            data[i * n + j] = data[j * n + i];
            data[j * n + i] = tmp;
        }
}

// Verify basis independence and chain residuals after single-precision rounding.
static bool is_exported_form_valid(const matrix *a, const complex_matrix *jordan,
                                   const complex_matrix *basis, Chains *chains, double tolerance)
{
    const size_t n = (size_t)a->rows;
    for (size_t j = 0; j < n; ++j)
        for (size_t i = 0; i < n; ++i) {
            const Complex entry = basis->data[i * n + j];
            chains->columns[j * n + i] = complex_double_create(entry.real, entry.imag);
        }
    if (!independent(chains->columns, a->rows, tolerance))
        return false;
    size_t first = 0;
    while (first < n) {
        size_t end = first + 1;
        while (end < n && chains->linked[end])
            ++end;
        const Complex diagonal = jordan->data[first * n + first];
        const ComplexDouble eigenvalue = complex_double_create(diagonal.real, diagonal.imag);
        if (!chain_residual(a, eigenvalue, chains->columns + first * n, end - first,
                            tolerance, 4 * n * FLT_EPSILON))
            return false;
        first = end;
    }
    return true;
}

// Compute a Jordan matrix and generalized eigenbasis, then verify both outputs.
bool Jordan_Form(const matrix *input, complex_matrix *jordan, complex_matrix *basis,
                 double tolerance)
{
    if (!jordan || !basis || jordan == basis ||
        !isfinite(tolerance) || tolerance <= 0 || tolerance >= 1)
        return false;

    ComplexDouble *values = NULL, *vectors = NULL;
    if (!spectral_compute_eigenpairs(input, &values, &vectors))
        return false;

    const size_t n = (size_t)input->rows;
    bool ok = false;
    Chains chains = {NULL, NULL, NULL, 0};
    Cluster *tree = NULL;
    ComplexDouble *j = NULL;
    complex_matrix new_j = {0, 0, NULL}, new_p = {0, 0, NULL};
    bool diagonalizable;
    if (n == 0 || n > SS_SIZE_MAX / n / sizeof(ComplexDouble) ||
        n > SS_SIZE_MAX / sizeof(*tree) / 2 || n > SS_SIZE_MAX / sizeof(double) / 5)
        goto cleanup;

    // The eigensolver wrapper returns row-major right eigenvectors.
    // Test independence in column-major storage before resolving chains.
    transpose_square(vectors, n);
    diagonalizable = independent(vectors, input->rows, sqrt(tolerance));
    transpose_square(vectors, n);
    chains.columns = (ComplexDouble *)malloc(n * n * sizeof(*chains.columns));
    chains.diagonal = (ComplexDouble *)malloc(n * sizeof(*chains.diagonal));
    chains.linked = (bool *)malloc(n * sizeof(*chains.linked));
    if (!chains.columns || !chains.diagonal || !chains.linked)
        goto cleanup;

    if (diagonalizable) {
        for (size_t i = 0; i < n; ++i)
            if (!append_eigenvector(vectors, values[i], i, n, &chains))
                goto cleanup;
    } else {
        double scale = 0;
        bool upper = true, lower = true;
        for (size_t i = 0; i < n; ++i) {
            for (size_t k = 0; k < n; ++k) {
                const double entry = input->data[i * n + k];
                scale = fmax(scale, fabs(entry));
                if (entry != 0 && i > k)
                    upper = false;
                if (entry != 0 && k > i)
                    lower = false;
            }
        }
        // Triangular matrices already have exact eigenvalues on the diagonal.
        const bool triangular = upper || lower;
        tree = cluster_tree(values, n);
        if (!tree)
            goto cleanup;
        Cluster *root = tree + (2 * n - 2);
        if (n > 1 && !triangular) {
            // The trace gives a more accurate center for the entire spectrum.
            long double trace = 0;
            for (size_t i = 0; i < n; ++i)
                trace += input->data[i * n + i];
            const ComplexDouble center = complex_double_create((double)(trace / n), 0);
            root->radius += complex_double_magnitude(complex_double_subtract(root->center, center));
            root->center = center;
        }
        if (!build_chains(input, tree, 2 * n - 2, vectors, scale, tolerance, triangular, &chains))
            goto cleanup;
    }
    if (chains.used != n)
        goto cleanup;

    j = (ComplexDouble *)calloc(n * n, sizeof(*j));
    if (!j)
        goto cleanup;
    for (size_t i = 0; i < n; ++i) {
        j[i * n + i] = chains.diagonal[i];
        if (i > 0 && chains.linked[i])
            j[(i - 1) * n + i] = complex_double_create(1, 0);
    }
    transpose_square(chains.columns, n);
    if (!spectral_export_complex_matrix(input->rows, input->cols, j, &new_j) ||
        !spectral_export_complex_matrix(input->rows, input->cols, chains.columns, &new_p) ||
        !is_exported_form_valid(input, &new_j, &new_p, &chains, tolerance))
        goto cleanup;

    Free_Complex_Matrix(jordan);
    Free_Complex_Matrix(basis);
    *jordan = new_j;
    *basis = new_p;
    ok = true;

cleanup:
    if (!ok) {
        Free_Complex_Matrix(&new_j);
        Free_Complex_Matrix(&new_p);
    }
    free(j);
    free(tree);
    free(chains.columns);
    free(chains.diagonal);
    free(chains.linked);
    free(values);
    free(vectors);
    return ok;
}
