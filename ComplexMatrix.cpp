#include "matrix.h"
#include "SS_Port.h"

#include <float.h>
#include <math.h>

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

// Divide by a positive real magnitude without forming its reciprocal.
static ComplexDouble eigen_unscale(ComplexDouble value, double magnitude)
{
    return complex_double_create(value.real / magnitude, value.imag / magnitude);
}

// Use radix-two diagonal similarities to balance off-diagonal row and column norms.
static void eigen_balance(ComplexDouble *h, size_t n, int *powers)
{
    for (unsigned int sweep = 0; sweep < 64; ++sweep) {
        bool changed = false;
        for (size_t i = 0; i < n; ++i) {
            double row = 0, col = 0, row_min = DBL_MAX, col_min = DBL_MAX;
            for (size_t j = 0; j < n; ++j) {
                if (j == i)
                    continue;
                const double x = fabs(h[i * n + j].real), y = fabs(h[j * n + i].real);
                row += x;
                col += y;
                if (x > 0)
                    row_min = fmin(row_min, x);
                if (y > 0)
                    col_min = fmin(col_min, y);
            }
            if (row == 0 || col == 0)
                continue;

            int row_exp, col_exp;
            (void)frexp(row, &row_exp);
            (void)frexp(col, &col_exp);
            const int difference = row_exp - col_exp;
            int shift = difference / 2;
            const int alternate = shift + (difference > 0 ? 1 : -1);
            double balanced = scalbn(row, -shift) + scalbn(col, shift);
            const double alternate_norm = scalbn(row, -alternate) + scalbn(col, alternate);
            if (alternate_norm < balanced) {
                balanced = alternate_norm;
                shift = alternate;
            }
            const int exponent_limit = SS_INT_MAX / 4;
            if (shift == 0 || balanced >= 0.95 * (row + col) ||
                powers[i] + shift < -exponent_limit || powers[i] + shift > exponent_limit ||
                scalbn(row_min, -shift) == 0 || scalbn(col_min, shift) == 0)
                continue;

            powers[i] += shift;
            for (size_t j = 0; j < n; ++j) {
                if (j == i)
                    continue;
                h[i * n + j].real = scalbn(h[i * n + j].real, -shift);
                h[j * n + i].real = scalbn(h[j * n + i].real, shift);
            }
            changed = true;
        }
        if (!changed)
            break;
    }
}

// Reduce the real input to Hessenberg shape by orthogonal similarity.
static void eigen_hessenberg(ComplexDouble *h, ComplexDouble *q, size_t n, double *v)
{
    for (size_t col = 0; col + 2 < n; ++col) {
        const size_t first = col + 1;
        double tail = 0;
        for (size_t row = first + 1; row < n; ++row)
            tail = hypot(tail, h[row * n + col].real);
        if (tail == 0)
            continue;
        const double head = h[first * n + col].real;
        const double norm = hypot(head, tail);
        const double sign = copysign(1.0, head);
        v[first] = head / norm + sign;
        double sum = v[first] * v[first];
        for (size_t row = first + 1; row < n; ++row) {
            v[row] = h[row * n + col].real / norm;
            sum += v[row] * v[row];
            h[row * n + col].real = 0;
        }
        h[first * n + col].real = -sign * norm;
        const double factor = 2 / sum;
        for (size_t j = first; j < n; ++j) {
            double projection = 0;
            for (size_t i = first; i < n; ++i)
                projection += v[i] * h[i * n + j].real;
            projection *= factor;
            for (size_t i = first; i < n; ++i)
                h[i * n + j].real -= projection * v[i];
        }
        for (size_t i = 0; i < n; ++i) {
            double projection = 0;
            double q_projection = 0;
            for (size_t j = first; j < n; ++j) {
                projection += h[i * n + j].real * v[j];
                if (q)
                    q_projection += q[i * n + j].real * v[j];
            }
            projection *= factor;
            q_projection *= factor;
            for (size_t j = first; j < n; ++j) {
                h[i * n + j].real -= projection * v[j];
                if (q)
                    q[i * n + j].real -= q_projection * v[j];
            }
        }
    }
}

// Check whether setting a subdiagonal to zero preserves the local spectrum.
static bool eigen_can_split(const ComplexDouble *h, size_t n, size_t row, size_t end)
{
    const ComplexDouble a = h[(row - 1) * n + row - 1];
    const ComplexDouble d = h[row * n + row];
    const double sub = complex_double_magnitude(h[row * n + row - 1]);
    if (sub <= DBL_MIN)
        return true;
    double scale = complex_double_magnitude(a) + complex_double_magnitude(d);
    if (scale == 0) {
        if (row > 1)
            scale += complex_double_magnitude(h[(row - 1) * n + row - 2]);
        if (row + 1 < end)
            scale += complex_double_magnitude(h[(row + 1) * n + row]);
    }
    if (sub > DBL_EPSILON * scale)
        return false;

    // A small subdiagonal can still matter when the superdiagonal is large.
    const double super = complex_double_magnitude(h[(row - 1) * n + row]);
    const double gap = complex_double_magnitude(complex_double_subtract(a, d));
    const double diagonal = complex_double_magnitude(d);
    const double ab = fmax(sub, super), ba = fmin(sub, super);
    const double aa = fmax(diagonal, gap), bb = fmin(diagonal, gap);
    const double total = aa + ab;
    return ba * (ab / total) <= fmax(DBL_MIN, DBL_EPSILON * (bb * (aa / total)));
}

// Return the complex square root with nonnegative real component.
static ComplexDouble eigen_square_root(ComplexDouble value)
{
    const double length = complex_double_magnitude(value);
    if (length == 0)
        return value;
    const double major = sqrt(0.5 * (length + fabs(value.real)));
    if (value.real >= 0)
        return complex_double_create(major, (value.imag / major) * 0.5);
    const double imag = copysign(major, value.imag);
    return complex_double_create((value.imag / imag) * 0.5, imag);
}

// Pick the eigenvalue of the trailing 2 by 2 block nearest its last diagonal.
static ComplexDouble eigen_shift(const ComplexDouble *h, size_t n, size_t end)
{
    const size_t last = end - 1;
    const size_t prev = last - 1;
    const ComplexDouble d = h[last * n + last];
    const ComplexDouble gap = complex_double_scale(
        complex_double_subtract(d, h[prev * n + prev]), 0.5);
    const ComplexDouble product = complex_double_multiply(h[prev * n + last], h[last * n + prev]);
    const ComplexDouble root = eigen_square_root(
        complex_double_add(complex_double_multiply(gap, gap), product));
    const ComplexDouble plus = complex_double_add(gap, root);
    const ComplexDouble minus = complex_double_subtract(gap, root);
    const double plus_norm = complex_double_magnitude(plus);
    const double minus_norm = complex_double_magnitude(minus);
    if (plus_norm == 0 && minus_norm == 0)
        return d;
    const ComplexDouble divisor = plus_norm >= minus_norm ? plus : minus;
    return complex_double_add(d, complex_double_divide(product, divisor));
}

// Apply the right half of a unitary rotation to two columns.
static void eigen_rotate_columns(ComplexDouble *a, size_t n, size_t rows, size_t col,
                                 double c, ComplexDouble s)
{
    const ComplexDouble conjugate = complex_double_conjugate(s);
    for (size_t i = 0; i < rows; ++i) {
        ComplexDouble *left = a + i * n + col;
        ComplexDouble *right = left + 1;
        const ComplexDouble x = *left, y = *right;
        *left = complex_double_add(complex_double_scale(x, c),
                                   complex_double_multiply(y, conjugate));
        *right = complex_double_subtract(complex_double_scale(y, c),
                                         complex_double_multiply(x, s));
    }
}

// Chase one bulge through a Hessenberg block using an implicit shifted QR step.
static void eigen_qr_step(ComplexDouble *h, ComplexDouble *q, size_t n,
                          size_t first, size_t end, ComplexDouble shift)
{
    for (size_t i = first; i + 1 < end; ++i) {
        const size_t start = i == first ? i : i - 1;
        const ComplexDouble diagonal = h[i * n + start];
        const ComplexDouble x = i == first ? complex_double_subtract(diagonal, shift) : diagonal;
        const ComplexDouble y = h[(i + 1) * n + start];
        const double x_norm = complex_double_magnitude(x);
        const double y_norm = complex_double_magnitude(y);
        if (y_norm == 0)
            continue;
        const double norm = hypot(x_norm, y_norm);
        const ComplexDouble phase = x_norm > 0 ? eigen_unscale(x, x_norm)
                                                : complex_double_create(1, 0);
        const double c = x_norm / norm;
        const ComplexDouble s = complex_double_multiply(
            phase, eigen_unscale(complex_double_conjugate(y), norm));
        const ComplexDouble conjugate = complex_double_conjugate(s);

        for (size_t j = start; j < n; ++j) {
            const ComplexDouble a = h[i * n + j], b = h[(i + 1) * n + j];
            h[i * n + j] = complex_double_add(complex_double_scale(a, c),
                                              complex_double_multiply(s, b));
            h[(i + 1) * n + j] = complex_double_subtract(complex_double_scale(b, c),
                                                        complex_double_multiply(conjugate, a));
        }
        if (i != first)
            h[(i + 1) * n + start] = complex_double_create(0, 0);
        eigen_rotate_columns(h, n, i + 3 < end ? i + 3 : end, i, c, s);
        if (q)
            eigen_rotate_columns(q, n, n, i, c, s);
    }
}

// Triangularize the Hessenberg matrix with bounded shifted QR iterations.
static bool eigen_schur(ComplexDouble *h, ComplexDouble *q, size_t n)
{
    size_t end = n;
    unsigned int iterations = 0;
    while (end > 1) {
        size_t first = end - 1;
        while (first > 0 && !eigen_can_split(h, n, first, end))
            --first;
        if (first > 0)
            h[first * n + first - 1] = complex_double_create(0, 0);
        if (first == end - 1) {
            --end;
            iterations = 0;
            continue;
        }

        if (++iterations > 256)
            return false;
        ComplexDouble shift = eigen_shift(h, n, end);
        if (iterations % 12 == 0) {
            const double bump = complex_double_magnitude(h[(end - 1) * n + end - 2]);
            const ComplexDouble perturbation = complex_double_create(0.75 * bump, 0.25 * bump);
            shift = complex_double_add(h[(end - 1) * n + end - 1], perturbation);
        }
        if (!isfinite(shift.real) || !isfinite(shift.imag))
            return false;
        eigen_qr_step(h, q, n, first, end, shift);
    }
    return true;
}

// Solve for each right eigenvector in Schur coordinates and map it through Q.
static bool eigen_right_vectors(const ComplexDouble *h, const ComplexDouble *q,
                                size_t n, const int *powers, ComplexDouble *work,
                                ComplexDouble *vectors)
{
    for (size_t col = 0; col < n; ++col) {
        const ComplexDouble lambda = h[col * n + col];
        work[col] = complex_double_create(1, 0);
        for (size_t j = col; j-- > 0;) {
            ComplexDouble rhs = complex_double_create(0, 0);
            for (size_t k = j + 1; k <= col; ++k)
                rhs = complex_double_subtract(rhs, complex_double_multiply(h[j * n + k], work[k]));
            const ComplexDouble diagonal = h[j * n + j];
            ComplexDouble divisor = complex_double_subtract(diagonal, lambda);
            const double floor = fmax(DBL_MIN / DBL_EPSILON, DBL_EPSILON *
                fmax(complex_double_magnitude(diagonal), complex_double_magnitude(lambda)));
            double divisor_norm = complex_double_magnitude(divisor);
            if (divisor_norm < floor) {
                divisor = complex_double_create(floor, 0);
                divisor_norm = floor;
            }
            const double rhs_norm = complex_double_magnitude(rhs);
            if (rhs_norm > divisor_norm) {
                const double shrink = divisor_norm / rhs_norm;
                for (size_t k = j + 1; k <= col; ++k)
                    work[k] = complex_double_scale(work[k], shrink);
                work[j] = complex_double_divide(eigen_unscale(rhs, rhs_norm),
                                                 eigen_unscale(divisor, divisor_norm));
            } else {
                work[j] = complex_double_divide(rhs, divisor);
            }
        }

        int exponent = 0;
        bool nonzero = false;
        for (size_t row = 0; row < n; ++row) {
            ComplexDouble value = complex_double_create(0, 0);
            for (size_t k = 0; k <= col; ++k)
                value = complex_double_add(value, complex_double_multiply(q[row * n + k], work[k]));
            vectors[row * n + col] = value;
            if (value.real != 0 || value.imag != 0) {
                int row_exp;
                (void)frexp(fmax(fabs(value.real), fabs(value.imag)), &row_exp);
                row_exp += powers ? powers[row] : 0;
                if (!nonzero || row_exp > exponent)
                    exponent = row_exp;
                nonzero = true;
            }
        }
        double norm = 0;
        for (size_t row = 0; row < n; ++row) {
            ComplexDouble *value = vectors + row * n + col;
            const int shift = (powers ? powers[row] : 0) - exponent;
            value->real = scalbn(value->real, shift);
            value->imag = scalbn(value->imag, shift);
            norm = hypot(norm, complex_double_magnitude(*value));
        }
        if (!isfinite(norm) || norm == 0)
            return false;
        for (size_t row = 0; row < n; ++row)
            vectors[row * n + col] = eigen_unscale(vectors[row * n + col], norm);
    }
    return true;
}

// Allocate eigenvalues and optional row-major right eigenvectors on success.
static bool spectral_compute_eigenpairs(const matrix *input, ComplexDouble **values,
                                        ComplexDouble **vectors)
{
    if (!input || !input->data || input->rows <= 0 || input->cols != input->rows ||
        input->rows > SS_INT_MAX / input->rows || !values || values == vectors)
        return false;

    const size_t n = (size_t)input->rows;
    if (n > SS_SIZE_MAX / sizeof(ComplexDouble) / n)
        return false;
    const size_t entries = n * n;
    bool lower = true, upper = true;
    double magnitude = 0;
    for (size_t row = 0; row < n; ++row) {
        for (size_t col = 0; col < n; ++col) {
            const double value = input->data[row * n + col];
            if (!isfinite(value))
                return false;
            magnitude = fmax(magnitude, fabs(value));
            if (value != 0 && row < col)
                lower = false;
            if (value != 0 && row > col)
                upper = false;
        }
    }

    int exponent = 0;
    (void)frexp(magnitude, &exponent);
    const bool reverse = lower && !upper;
    bool success = false;
    ComplexDouble *h = (ComplexDouble *)malloc(entries * sizeof(*h));
    ComplexDouble *q = vectors ? (ComplexDouble *)calloc(entries, sizeof(*q)) : NULL;
    ComplexDouble *computed_values = (ComplexDouble *)malloc(n * sizeof(*computed_values));
    ComplexDouble *computed_vectors = vectors ? (ComplexDouble *)malloc(entries * sizeof(*computed_vectors)) : NULL;
    ComplexDouble *backsolve = vectors ? (ComplexDouble *)malloc(n * sizeof(*backsolve)) : NULL;
    double *reflector = !upper && !lower ? (double *)malloc(n * sizeof(*reflector)) : NULL;
    int *powers = !upper && !lower ? (int *)calloc(n, sizeof(*powers)) : NULL;
    if (!h || !computed_values || (vectors && (!q || !computed_vectors || !backsolve)) ||
        (!upper && !lower && (!reflector || !powers)))
        goto cleanup;

    for (size_t row = 0; row < n; ++row) {
        const size_t source_row = reverse ? n - 1 - row : row;
        if (q)
            q[source_row * n + row] = complex_double_create(1, 0);
        for (size_t col = 0; col < n; ++col) {
            const size_t source_col = reverse ? n - 1 - col : col;
            h[row * n + col] = complex_double_create(
                scalbn(input->data[source_row * n + source_col], -exponent), 0);
        }
    }
    if (reflector) {
        eigen_balance(h, n, powers);
        eigen_hessenberg(h, q, n, reflector);
    }
    if (!eigen_schur(h, q, n))
        goto cleanup;
    for (size_t i = 0; i < n; ++i) {
        const ComplexDouble value = h[i * n + i];
        const double real = scalbn(value.real, exponent), imag = scalbn(value.imag, exponent);
        if (!isfinite(real) || !isfinite(imag))
            goto cleanup;
        computed_values[i] = complex_double_create(real, imag);
    }
    if (vectors && !eigen_right_vectors(h, q, n, powers, backsolve, computed_vectors))
        goto cleanup;
    success = true;

cleanup:
    free(h);
    free(q);
    free(backsolve);
    free(reflector);
    free(powers);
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

// Keep conjugate partners adjacent in the public spectrum, with positive imaginary part first.
static void order_conjugate_pairs(ComplexDouble *values, ComplexDouble *vectors, size_t n)
{
    double scale = 0;
    for (size_t i = 0; i < n; ++i)
        scale = fmax(scale, complex_double_magnitude(values[i]));
    const double rounding = 64 * DBL_EPSILON * scale;

    for (size_t i = 0; i < n; ++i) {
        const ComplexDouble value = values[i];
        if (value.imag == 0)
            continue;
        const ComplexDouble conjugate = complex_double_conjugate(value);
        size_t partner = n;
        double best = DBL_MAX;
        for (size_t j = i + 1; j < n; ++j) {
            if (values[j].imag == 0 || (value.imag > 0) == (values[j].imag > 0))
                continue;
            const double separation = complex_double_magnitude(
                complex_double_subtract(values[j], conjugate));
            const double allowance = rounding + 0.25 *
                fmin(fabs(value.imag), fabs(values[j].imag));
            if (separation <= allowance && separation < best) {
                best = separation;
                partner = j;
            }
        }
        if (partner == n) {
            if (fabs(value.imag) <= rounding)
                values[i].imag = 0;
            continue;
        }

        // Replace differences at rounding scale by a shared conjugate pair.
        if (best <= rounding) {
            const ComplexDouble average = complex_double_add(complex_double_scale(value, 0.5),
                complex_double_scale(complex_double_conjugate(values[partner]), 0.5));
            values[i] = average;
            values[partner] = complex_double_conjugate(average);
        }
        const size_t next = i + 1;
        const size_t first = value.imag > 0 ? i : partner;
        const size_t second = value.imag > 0 ? partner : i;
        const ComplexDouble positive = values[first], negative = values[second];
        const ComplexDouble displaced = values[next];
        values[partner] = displaced;
        values[i] = positive;
        values[next] = negative;
        if (vectors) {
            for (size_t row = 0; row < n; ++row) {
                ComplexDouble *entries = vectors + row * n;
                const ComplexDouble right = entries[first], left = entries[second];
                entries[partner] = entries[next];
                entries[i] = right;
                entries[next] = left;
            }
        }
        ++i;
    }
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

    order_conjugate_pairs(eigenvalues, eigenvectors, count);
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

// Compute the Euclidean norm without squaring unscaled components.
static double vector_norm(const ComplexDouble *vector, size_t length)
{
    double norm = 0;
    for (size_t i = 0; i < length; ++i)
        norm = hypot(norm, complex_double_magnitude(vector[i]));
    return norm;
}

// Correlation of two columns after dividing each by its norm.
static ComplexDouble column_correlation(const ComplexDouble *left, const ComplexDouble *right,
                                        size_t n, double left_norm, double right_norm)
{
    ComplexDouble correlation = {0, 0};
    const ComplexDouble left_divisor = complex_double_create(left_norm, 0);
    const ComplexDouble right_divisor = complex_double_create(right_norm, 0);
    for (size_t row = 0; row < n; ++row) {
        const ComplexDouble lp = complex_double_divide(left[row], left_divisor);
        const ComplexDouble rq = complex_double_divide(right[row], right_divisor);
        const ComplexDouble term = complex_double_multiply(complex_double_conjugate(lp), rq);
        correlation = complex_double_add(correlation, term);
    }
    return correlation;
}

// Apply one unitary rotation to a pair of columns in place.
static void jacobi_rotate_columns(ComplexDouble *left, ComplexDouble *right, size_t n,
                                  double cosine, ComplexDouble sine_phase)
{
    const ComplexDouble conjugate = complex_double_conjugate(sine_phase);
    for (size_t row = 0; row < n; ++row) {
        const ComplexDouble a = left[row], b = right[row];
        left[row] = complex_double_subtract(complex_double_scale(a, cosine),
                                          complex_double_multiply(conjugate, b));
        right[row] = complex_double_add(complex_double_multiply(sine_phase, a),
                                       complex_double_scale(b, cosine));
    }
}

// Compute the norms of the orthogonalized columns and order the corresponding
// right singular vectors. Convert the accumulated column-major V to V^H.
static bool order_singular_vectors(const ComplexDouble *columns, size_t n, double scale,
                                   double *values, ComplexDouble *right)
{
    for (size_t col = 0; col < n; ++col) {
        values[col] = vector_norm(columns + col * n, n) * scale;
        if (!isfinite(values[col]))
            return false;
    }
    for (size_t col = 0; col < n; ++col) {
        size_t largest = col;
        for (size_t next = col + 1; next < n; ++next)
            if (values[next] > values[largest])
                largest = next;
        if (largest == col)
            continue;
        const double tmp = values[col];
        values[col] = values[largest];
        values[largest] = tmp;
        if (right)
            for (size_t row = 0; row < n; ++row) {
                const ComplexDouble entry = right[col * n + row];
                right[col * n + row] = right[largest * n + row];
                right[largest * n + row] = entry;
            }
    }
    if (right)
        for (size_t col = 0; col < n; ++col) {
            right[col * n + col] = complex_double_conjugate(right[col * n + col]);
            for (size_t row = 0; row < col; ++row) {
                const ComplexDouble entry = right[col * n + row];
                right[col * n + row] = complex_double_conjugate(right[row * n + col]);
                right[row * n + col] = complex_double_conjugate(entry);
            }
        }
    return true;
}

// One-sided complex Jacobi SVD. Rotations orthogonalize the input columns
// while accumulating their right singular vectors when requested.
static bool singular_values(ComplexDouble *column_major, int order, double *values,
                            ComplexDouble *right)
{
    const size_t n = (size_t)order;
    double scale = 0;
    for (size_t i = 0; i < n * n; ++i) {
        const ComplexDouble entry = column_major[i];
        if (!isfinite(entry.real) || !isfinite(entry.imag))
            return false;
        scale = fmax(scale, fmax(fabs(entry.real), fabs(entry.imag)));
        if (right)
            right[i] = complex_double_create(i / n == i % n ? 1 : 0, 0);
    }
    if (scale == 0)
        return order_singular_vectors(column_major, n, 1, values, right);

    const ComplexDouble divisor = complex_double_create(scale, 0);
    for (size_t i = 0; i < n * n; ++i)
        column_major[i] = complex_double_divide(column_major[i], divisor);

    const double tolerance = fmax(8, 2.0 * n) * DBL_EPSILON;
    for (int sweep = 0; sweep < 64; ++sweep) {
        bool rotated = false;
        for (size_t p = 0; p + 1 < n; ++p) {
            ComplexDouble *left = column_major + p * n;
            double left_norm = vector_norm(left, n);
            for (size_t q = p + 1; q < n; ++q) {
                ComplexDouble *column = column_major + q * n;
                const double right_norm = vector_norm(column, n);
                if (left_norm < DBL_MIN || right_norm < DBL_MIN)
                    continue;
                const ComplexDouble correlation = column_correlation(left, column, n,
                                                                     left_norm, right_norm);
                const double magnitude = complex_double_magnitude(correlation);
                if (magnitude <= tolerance)
                    continue;
                const double pair_scale = fmax(left_norm, right_norm);
                const double alpha = left_norm / pair_scale, beta = right_norm / pair_scale;
                const double delta = (beta - alpha) * (beta + alpha);
                const double twice_overlap = 2 * alpha * beta * magnitude;
                const double tangent = copysign(twice_overlap / (fabs(delta) +
                                                 hypot(delta, twice_overlap)), delta);
                if (tangent == 0)
                    continue;
                const double cosine = 1 / hypot(1, tangent);
                const ComplexDouble sine_phase = complex_double_scale(correlation,
                                                                       cosine * tangent / magnitude);
                jacobi_rotate_columns(left, column, n, cosine, sine_phase);
                if (right)
                    jacobi_rotate_columns(right + p * n, right + q * n, n, cosine, sine_phase);
                left_norm = vector_norm(left, n);
                rotated = true;
            }
        }
        if (!rotated)
            return order_singular_vectors(column_major, n, scale, values, right);
    }
    return false;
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
