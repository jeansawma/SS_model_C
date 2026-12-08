/*
 * Run the full regression suite with `make test` (C99) or `make test-cpp` (C++11).
 * Run the core checks with `make test-core` or `make test-core-cpp`.
 * Run these commands from the repository root. The runner prints each
 * test group and exits with a failure status at the first failed check.
 */

#include "SS_Model.h"
#if SS_MODEL_ENABLE_POLES
#include "ComplexMatrix.h"
#endif
#include "SS_Port.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" void exit(int status) noexcept;
#else
void exit(int status);
#endif

// Report a failed assertion and stop the test run.
static void check(bool condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", message);
        exit(1);
    }
}

// Compare real results against the caller's absolute error tolerance.
static bool near_with_tolerance(double actual, double expected, double tolerance)
{
    return fabs(actual - expected) <= tolerance;
}

// Compare real results using the suite's default absolute tolerance.
static bool near(double actual, double expected)
{
    return near_with_tolerance(actual, expected, 1e-6);
}

static char transmitted[FLT_MAX_10_EXP + 24];
static size_t transmitted_size;

// Collect the matrix transmission callback's bytes for comparison.
static void capture_transmit(char *bytes, unsigned int length, unsigned long timeout)
{
    (void)timeout;
    check(length < sizeof(transmitted) - transmitted_size, "matrix transmit buffer bounds");
    memcpy(transmitted + transmitted_size, bytes, length);
    transmitted_size += length;
    transmitted[transmitted_size] = '\0';
}

// Check allocation limits, transmission formatting, and inverse pivoting.
static void test_matrix_edge_cases(void)
{
    check(!newOnes(SS_INT_MAX, 2) && !newIdentity(SS_INT_MAX, 2),
          "matrix constructors reject overflowing dimensions");

    float data[] = {FLT_MAX};
    matrix scalar = {1, 1, data};
    char expected[sizeof(transmitted)];
    transmitted_size = 0;
    const int expected_size = snprintf(expected, sizeof(expected), "% 6.2f \r\n", (double)FLT_MAX);
    check(expected_size > 0 && (size_t)expected_size < sizeof(expected),
          "format the expected transmission");
    check(TransmitMatrix(&scalar, capture_transmit) == 0 &&
          transmitted_size == (size_t)expected_size, "transmit the largest finite float");
    for (size_t i = 0; i < transmitted_size; ++i)
        check(transmitted[i] == expected[i], "match the formatted matrix transmission");
    check(TransmitMatrix(&scalar, NULL) != 0, "reject a missing transmit callback");

    float singular_data[] = {1, 2, 2, 4};
    matrix singular = {2, 2, singular_data};
    int state = 0;
    check(!Inv_Mat(&singular, &state) && state != 0,
          "singular inverse returns an error");
    float invertible_data[] = {0, 2, 1, 0};
    matrix invertible = {2, 2, invertible_data};
    matrix *inverse = Inv_Mat(&invertible, &state);
    check(inverse && state == 0 && near(inverse->data[0], 0) &&
          near(inverse->data[1], 1) && near(inverse->data[2], 0.5) &&
          near(inverse->data[3], 0), "inverse handles a zero diagonal pivot");
    deleteMatrix(inverse);

    matrix missing_storage = {1, 1, NULL};
    float value = 7.0f;
    check(getElement(&missing_storage, 0, 0, &value) != 0 && value == 7.0f &&
          setElement(&missing_storage, 0, 0, value) != 0,
          "reject element access with missing storage");
    equal_mat(&singular, &scalar);
    check(singular_data[0] == 1 && singular_data[3] == 4,
          "copy rejects a source shorter than the destination");

    const Complex large = createComplex(1e20f, 1e20f);
    const Complex quotient = divideComplex(large, large);
    check(isfinite(magnitudeComplex(large)) && near(quotient.real, 1) &&
          near(quotient.imag, 0), "large complex magnitude and division stay finite");
}

#if SS_MODEL_ENABLE_POLES
enum { MAX_TEST_ORDER = 5 };
static const double jordan_tolerance = 1e-8;

// Widen the components of a public Complex value for test calculations.
static ComplexDouble as_scalar(Complex value)
{
    ComplexDouble result;
    result.real = value.real;
    result.imag = value.imag;
    return result;
}

// Calculate the squared magnitude of a complex number.
static double norm_squared(ComplexDouble value)
{
    return value.real * value.real + value.imag * value.imag;
}

// Measure the absolute error between two complex results.
static double distance(ComplexDouble a, ComplexDouble b)
{
    return hypot(a.real - b.real, a.imag - b.imag);
}

// Recompute a complex product independently of the library under test.
static ComplexDouble reference_product(ComplexDouble a, ComplexDouble b)
{
    ComplexDouble result;
    result.real = a.real * b.real - a.imag * b.imag;
    result.imag = a.real * b.imag + a.imag * b.real;
    return result;
}

// Match eigenvalues within tolerance regardless of order, including repeats.
static bool same_spectrum(const Complex *actual, const ComplexDouble *expected, size_t count)
{
    check(count <= MAX_TEST_ORDER, "test spectrum fits match buffer");
    bool consumed[MAX_TEST_ORDER] = {false};
    for (size_t i = 0; i < count; ++i) {
        size_t match = 0;
        while (match < count &&
               (consumed[match] || !(distance(as_scalar(actual[i]), expected[match]) <= 2e-6)))
            ++match;
        if (match == count)
            return false;
        consumed[match] = true;
    }
    return true;
}

// Check each unit right eigenvector using a residual scaled to its row.
static void check_right_eigenvectors(const matrix *input, const Complex *values,
                                     const complex_matrix *vectors)
{
    const int order = input->rows;
    check(vectors->rows == order && vectors->cols == order && vectors->data,
          "eigendecomposition returns one column per eigenvalue");
    for (int col = 0; col < order; ++col) {
        double column_norm = 0;
        for (int row = 0; row < order; ++row) {
            ComplexDouble av = {0, 0};
            double scale = 0;
            for (int k = 0; k < order; ++k) {
                const double coefficient = input->data[order * row + k];
                const ComplexDouble entry = as_scalar(vectors->data[order * k + col]);
                av.real += coefficient * entry.real;
                av.imag += coefficient * entry.imag;
                scale += fabs(coefficient) * hypot(entry.real, entry.imag);
            }
            const ComplexDouble v = as_scalar(vectors->data[order * row + col]);
            const ComplexDouble lambda_v = reference_product(as_scalar(values[col]), v);
            scale += hypot(lambda_v.real, lambda_v.imag);
            column_norm += norm_squared(v);
            check(distance(av, lambda_v) <= 2e-6 * scale,
                  "each right eigenvector satisfies Av = lambda v");
        }
        check(near(column_norm, 1), "right eigenvectors have unit norm");
    }
}

// Check that a complex pair appears together in the public spectrum.
static void check_adjacent_conjugates(const Complex *values, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        if (values[i].imag == 0)
            continue;
        check(i + 1 < count && values[i].imag > 0 &&
              near(values[i].real, values[i + 1].real) &&
              near(values[i].imag, -values[i + 1].imag),
              "conjugate roots are returned consecutively");
        ++i;
    }
}

// Check a real eigenvalue, a conjugate pair, and their normalized right eigenvectors.
static void test_eigenpairs(void)
{
    // Similar to the direct sum of a rotation/dilation block and [-2].
    float a[] = {3, -5, 0, 2.5f, -4, -1.5f, 0, -1, 1};
    const matrix input = {3, 3, a};
    const ComplexDouble expected[] = {{1, 1}, {1, -1}, {-2, 0}};
    Complex values[3] = {{0, 0}};
    complex_matrix vectors = {0, 0, NULL};
    check(Eigenvalues(&input, values, 3) && same_spectrum(values, expected, 3),
          "eigenvalues include both members of a conjugate pair");
    check_adjacent_conjugates(values, 3);
    check(Eigen_Decomposition(&input, values, 3, &vectors) &&
          same_spectrum(values, expected, 3), "eigendecomposition spectrum");
    check_adjacent_conjugates(values, 3);
    check_right_eigenvectors(&input, values, &vectors);

    float scalar = -5;
    const matrix smaller = {1, 1, &scalar};
    check(Eigen_Decomposition(&smaller, values, 1, &vectors) &&
          vectors.rows == 1 && vectors.cols == 1 && vectors.data &&
          equalComplex(values[0], createComplex(-5, 0)) &&
          near(norm_squared(as_scalar(vectors.data[0])), 1), "reuse eigenvector output at a new size");
    Free_Complex_Matrix(&vectors);
    Free_Complex_Matrix(&vectors);
    check(vectors.rows == 0 && vectors.cols == 0 && vectors.data == NULL,
          "repeated complex matrix release clears the output");
}

// Check a dense mixed spectrum and an exact two-state problem with large scale differences.
static void test_eigenpairs_dense_and_scaled(void)
{
    // Similar to diag([1 -2; 2 1], -3, -3, 4).
    float dense_data[] = {
          7,   6,  10, 16,  -8,
         -3,  14, -10, 14, -14,
        -13,   7, -23, -6,  -4,
         16, -20,  30, -7,  16,
         16, -12,  30,  4,   9
    };
    const matrix dense = {5, 5, dense_data};
    const ComplexDouble dense_expected[] = {{1, 2}, {1, -2}, {-3, 0}, {-3, 0}, {4, 0}};
    Complex values[5];
    complex_matrix vectors = {0, 0, NULL};
    check(Eigen_Decomposition(&dense, values, 5, &vectors) &&
          same_spectrum(values, dense_expected, 5), "dense matrix preserves a repeated eigenvalue");
    check_right_eigenvectors(&dense, values, &vectors);

    // A diagonal similarity transform preserves the spectrum while grading the entries.
    const int exponents[] = {-25, 12, 24, -10, 0};
    for (int row = 0; row < dense.rows; ++row)
        for (int col = 0; col < dense.cols; ++col)
            dense_data[row * dense.cols + col] =
                ldexpf(dense_data[row * dense.cols + col], exponents[row] - exponents[col]);
    check(Eigen_Decomposition(&dense, values, 5, &vectors) &&
          same_spectrum(values, dense_expected, 5),
          "diagonal similarity preserves the spectrum across coefficient scales");
    check_right_eigenvectors(&dense, values, &vectors);

    // The off-diagonal entries have product 1, so (3 - lambda)^2 = 1.
    float scaled_data[] = {3, ldexpf(1.0f, 60), ldexpf(1.0f, -60), 3};
    const matrix scaled = {2, 2, scaled_data};
    const ComplexDouble scaled_expected[] = {{2, 0}, {4, 0}};
    check(Eigen_Decomposition(&scaled, values, 2, &vectors) &&
          same_spectrum(values, scaled_expected, 2),
          "retain both roots with unbalanced coefficients");
    check_right_eigenvectors(&scaled, values, &vectors);
    Free_Complex_Matrix(&vectors);
}

// Verify that each Jordan basis column adds a linearly independent direction.
static void check_independent_basis(const complex_matrix *basis)
{
    const int order = basis->rows;
    ComplexDouble orthonormal[MAX_TEST_ORDER][MAX_TEST_ORDER];
    for (int col = 0; col < order; ++col) {
        ComplexDouble *vector = orthonormal[col];
        double original_norm_squared = 0;
        for (int row = 0; row < order; ++row) {
            vector[row] = as_scalar(basis->data[order * row + col]);
            original_norm_squared += norm_squared(vector[row]);
        }
        for (int prev = 0; prev < col; ++prev) {
            ComplexDouble projection = {0, 0};
            for (int row = 0; row < order; ++row) {
                const ComplexDouble q = orthonormal[prev][row];
                ComplexDouble conjugate;
                conjugate.real = q.real;
                conjugate.imag = -q.imag;
                const ComplexDouble term = reference_product(conjugate, vector[row]);
                projection.real += term.real;
                projection.imag += term.imag;
            }
            for (int row = 0; row < order; ++row) {
                const ComplexDouble term = reference_product(projection, orthonormal[prev][row]);
                vector[row].real -= term.real;
                vector[row].imag -= term.imag;
            }
        }
        double residual_squared = 0;
        for (int row = 0; row < order; ++row)
            residual_squared += norm_squared(vector[row]);
        check(residual_squared > 1e-12 * original_norm_squared, "Jordan basis is independent");
        const double column_norm = sqrt(residual_squared);
        for (int row = 0; row < order; ++row) {
            vector[row].real /= column_norm;
            vector[row].imag /= column_norm;
        }
    }
}

// Check the Jordan spectrum, block structure, and the identity A * P = P * J.
static void check_jordan(float *a, int order, const ComplexDouble *expected, int expected_links,
                         complex_matrix *jordan, complex_matrix *basis)
{
    check(order > 0 && order <= MAX_TEST_ORDER, "test Jordan form fits check buffers");
    const matrix input = {order, order, a};
    check(Jordan_Form(&input, jordan, basis, jordan_tolerance), "compute Jordan form and its basis");
    check(jordan->rows == order && jordan->cols == order && jordan->data &&
          basis->rows == order && basis->cols == order && basis->data,
          "Jordan form and basis dimensions");
    Complex diagonal[MAX_TEST_ORDER];
    for (int i = 0; i < order; ++i)
        diagonal[i] = jordan->data[order * i + i];
    check(same_spectrum(diagonal, expected, (size_t)order), "Jordan diagonal matches eigenvalues");
    const ComplexDouble one = {1, 0};
    const ComplexDouble zero = {0, 0};
    int links = 0;
    for (int row = 0; row < order; ++row) {
        for (int col = 0; col < order; ++col) {
            ComplexDouble ap = {0, 0}, pj = {0, 0};
            for (int k = 0; k < order; ++k) {
                const ComplexDouble entry = as_scalar(basis->data[order * k + col]);
                const ComplexDouble term = reference_product(as_scalar(basis->data[order * row + k]),
                                                             as_scalar(jordan->data[order * k + col]));
                ap.real += a[order * row + k] * entry.real;
                ap.imag += a[order * row + k] * entry.imag;
                pj.real += term.real;
                pj.imag += term.imag;
            }
            check(distance(ap, pj) <= 2e-6, "Jordan basis satisfies AP = PJ");
            if (row == col)
                continue;
            const ComplexDouble entry = as_scalar(jordan->data[order * row + col]);
            if (col == row + 1 && distance(entry, one) <= 1e-6) {
                check(distance(as_scalar(diagonal[row]), as_scalar(diagonal[col])) <= 1e-6,
                      "a Jordan chain connects equal eigenvalues");
                ++links;
            } else {
                check(distance(entry, zero) <= 1e-6,
                      "entries outside Jordan blocks are zero");
            }
        }
    }
    check(links == expected_links, "Jordan block sizes match the eigenspace dimensions");
    check_independent_basis(basis);
}

// Exercise real and complex Jordan forms, including repeated and defective eigenvalues.
static void test_jordan_form(void)
{
    complex_matrix jordan = {0, 0, NULL};
    complex_matrix basis = {0, 0, NULL};
    const ComplexDouble repeated[] = {{2, 0}, {2, 0}, {-1, 0}};
    float defective[] = {5, -5, -3, 2.25f, -2.5f, -2.25f, 1.5f, -2, 0.5f};
    check_jordan(defective, 3, repeated, 1, &jordan, &basis);
    float diagonalizable[] = {4.25f, -4.5f, -2.25f, 2.25f, -2.5f, -2.25f,
                              0.75f, -1.5f, 1.25f};
    check_jordan(diagonalizable, 3, repeated, 0, &jordan, &basis);
    const ComplexDouble zeros[3] = {{0, 0}};
    float nilpotent[] = {0, 2, 1, 0, 0, 3, 0, 0, 0};
    check_jordan(nilpotent, 3, zeros, 2, &jordan, &basis);
    const ComplexDouble conjugates[] = {{1, 1}, {1, -1}, {-2, 0}};
    float complex_pair[] = {3, -5, 0, 2.5f, -4, -1.5f, 0, -1, 1};
    check_jordan(complex_pair, 3, conjugates, 0, &jordan, &basis);
    const ComplexDouble complex_repeats[] = {{1, 1}, {1, 1}, {1, -1}, {1, -1}};
    float complex_defective[] = {1, -1, 1, 0, 1, 1, 0, 1,
                                 0, 0, 1, -1, 0, 0, 1, 1};
    check_jordan(complex_defective, 4, complex_repeats, 2, &jordan, &basis);
    Free_Complex_Matrix(&jordan);
    Free_Complex_Matrix(&basis);
}

// Verify that invalid spectral calls reject the input and preserve existing outputs.
static void test_invalid_spectral_inputs(void)
{
    float a[] = {1, 0};
    const matrix rectangular = {1, 2, a};
    const matrix square = {1, 1, a};
    const Complex sentinel = {17, -5};
    Complex value = sentinel;
    complex_matrix vectors = {0, 0, NULL};
    complex_matrix basis = {0, 0, NULL};
    vectors.rows = 1;
    vectors.cols = 1;
    vectors.data = (Complex *)malloc(sizeof(*vectors.data));
    basis.rows = 1;
    basis.cols = 1;
    basis.data = (Complex *)malloc(sizeof(*basis.data));
    check(vectors.data && basis.data, "allocate sentinel spectral outputs");
    vectors.data[0] = basis.data[0] = sentinel;
    check(!Eigenvalues(&square, &value, 0), "reject the wrong eigenvalue count");
    check(!Eigen_Decomposition(&rectangular, &value, 1, &vectors),
          "reject a nonsquare eigendecomposition input");
    check(!Jordan_Form(&square, &vectors, &basis, -1), "reject negative Jordan tolerance");
    check(!Jordan_Form(&square, &vectors, &vectors, jordan_tolerance), "reject aliased Jordan outputs");
    a[0] = INFINITY;
    check(!Eigenvalues(&square, &value, 1), "reject nonfinite matrix entries");
    check(!Jordan_Form(&square, &vectors, &basis, jordan_tolerance), "reject nonfinite Jordan input");
    check(equalComplex(value, sentinel) &&
          vectors.rows == 1 && vectors.cols == 1 && vectors.data &&
          equalComplex(vectors.data[0], sentinel) &&
          basis.rows == 1 && basis.cols == 1 && basis.data &&
          equalComplex(basis.data[0], sentinel), "failed spectral operations preserve outputs");
    Free_Complex_Matrix(&vectors);
    Free_Complex_Matrix(&basis);
}

// Run the eigenvalue, eigenvector, and Jordan form checks.
static void test_spectral_functions(void)
{
    test_eigenpairs();
    test_eigenpairs_dense_and_scaled();
    test_jordan_form();
    test_invalid_spectral_inputs();
}
#endif

// Test dynamic-model initialization, evaluation, stepping, ranks, and transfer response.
static void test_dynamic_model(void)
{
    SS_Model model = {NULL, NULL, NULL, NULL, 0, 0, 0};
    check(!Try_Init_SS_Model(&model, -1, 1, 1), "reject negative dimensions");
    check(!Try_Init_SS_Model(&model, SS_INT_MAX, 1, 1),
          "reject overflowing matrix size");
    check(!Is_Valid_SS_Model(&model), "failed initialization clears model");
    check(Try_Init_SS_Model(&model, 2, 1, 1), "initialize dynamic model");
    check(Is_Valid_SS_Model(&model), "dynamic shape");
    check(model.D->data[0] == 0, "zero initialization");

    const float a[] = {0, 1, -2, -3};
    memcpy(model.A->data, a, sizeof(a));
    setElement(model.B, 1, 0, 1);
    setElement(model.C, 0, 0, 1);
    setElement(model.D, 0, 0, 0.25f);

    float x[] = {1, 2};
    const float u[] = {3};
    float derivative[2];
    float y = 0;
    check(SS_State_Equation(&model, x, 2, u, 1, derivative, 2) &&
          near(derivative[0], 2) && near(derivative[1], -5), "evaluate Ax + Bu");
    check(SS_Output(&model, x, 2, u, 1, &y, 1) && near(y, 1.75), "evaluate Cx + Du");
    check(!SS_Output(&model, x, 1, u, 1, &y, 1) && near(y, 1.75),
          "reject bad vector sizes without changing output");
    check(!SS_Step(&model, SS_CONTINUOUS, 0, x, 2, u, 1, derivative, 2),
          "reject zero continuous time step");
    check(SS_Step(&model, SS_DISCRETE, 0, x, 2, u, 1, x, 2) &&
          near(x[0], 2) && near(x[1], -5), "discrete step with aliased destination");

    matrix *ctrb = SS_Controllability_Matrix(&model);
    check(ctrb && ctrb->rows == 2 && ctrb->cols == 2 &&
          near(ctrb->data[0], 0) && near(ctrb->data[1], 1) &&
          near(ctrb->data[2], 1) && near(ctrb->data[3], -3), "controllability blocks");
    deleteMatrix(ctrb);
    matrix *obsv = SS_Observability_Matrix(&model);
    check(obsv && obsv->rows == 2 && obsv->cols == 2 &&
          near(obsv->data[0], 1) && near(obsv->data[1], 0) &&
          near(obsv->data[2], 0) && near(obsv->data[3], 1), "observability blocks");
    deleteMatrix(obsv);
    check(SS_Is_Controllable(&model) && SS_Is_Observable(&model), "full ranks");
    check(!SS_Is_Observable_With_Tolerance(&model, -1), "reject invalid rank tolerance");

    Complex response = {0, 0};
    check(SS_Transfer_Matrix(&model, createComplex(0, 1), &response, 1) &&
          near(response.real, 0.35) && near(response.imag, -0.3), "complex transfer response");
    check(!SS_Transfer_Matrix(&model, createComplex(-1, 0), &response, 1) &&
          near(response.real, 0.35), "reject singular transfer solve without changing output");
    setElement(model.B, 1, 0, 0);
    setElement(model.C, 0, 0, 0);
    check(!SS_Is_Controllable(&model) && !SS_Is_Observable(&model), "rank deficiency");

    Delete_SS_Model(&model, 2, 1, 1);
    Delete_SS_Model(&model, 2, 1, 1);
    check(!Is_Valid_SS_Model(&model), "repeated deletion clears model");
}

// Test transfer response and rank checks with multiple inputs and outputs.
static void test_mimo_model(void)
{
    SS_Model model = {NULL, NULL, NULL, NULL, 0, 0, 0};
    Init_SS_Model(&model, 1, 2, 2);
    check(Is_Valid_SS_Model(&model), "legacy initializer");
    model.B->data[0] = 2;
    model.B->data[1] = 4;
    model.C->data[0] = 1;
    model.C->data[1] = 3;
    model.D->data[1] = 1;
    Complex response[4];
    check(SS_Transfer_Matrix(&model, createComplex(2, 0), response, 4) &&
          near(response[0].real, 1) && near(response[1].real, 3) &&
          near(response[2].real, 3) && near(response[3].real, 6),
          "MIMO transfer matrix with direct feedthrough");
    check(SS_Is_Controllable(&model) && SS_Is_Observable(&model), "rectangular rank checks");
    Delete_SS_Model(&model, 1, 2, 2);
}

// Check fixed-capacity limits and compare a continuous step with the analytic result.
static void test_simple_model(void)
{
    SS_Model_Simple model = {{0}, {0}, {0}, {0}, 0, 0, 0};
    Init_SS_Model_Simple(&model, 7, 1, 1);
    check(!Is_Valid_SS_Model_Simple(&model), "reject fixed-capacity overflow");
    Init_SS_Model_Simple(&model, 1, 1, 1);
    check(Is_Valid_SS_Model_Simple(&model), "fixed-capacity initializer");
    model.A[0] = -1;
    model.B[0] = 1;
    model.C[0] = 2;
    model.D[0] = 0.5f;
    const float x = 1, u = 3;
    float result = 0;
    check(SS_State_Equation_Simple(&model, &x, 1, &u, 1, &result, 1) && near(result, 2),
          "fixed-capacity state equation");
    check(SS_Output_Simple(&model, &x, 1, &u, 1, &result, 1) && near(result, 3.5),
          "fixed-capacity output equation");
    check(SS_Step_Simple(&model, SS_CONTINUOUS, 0.1f, &x, 1, &u, 1, &result, 1) &&
          near_with_tolerance(result, 3 - 2 * exp(-0.1), 2e-7), "RK4 compared with analytic solution");
}

#if SS_MODEL_ENABLE_POLES
// Test complex and repeated poles, including hidden modes and invalid requests.
static void test_ss_poles(void)
{
    SS_Model model = {NULL, NULL, NULL, NULL, 0, 0, 0};
    check(Try_Init_SS_Model(&model, 3, 1, 1), "initialize dynamic pole test");
    const float a[] = {0, -2, 0, 2, 0, 0, 0, 0, -3};
    memcpy(model.A->data, a, sizeof(a));
    const ComplexDouble expected[] = {{0, 2}, {0, -2}, {-3, 0}};
    Complex poles[3] = {{0, 0}};
    // B and C are zero, so these modes cancel in the transfer matrix.
    check(SS_Poles(&model, poles, 3) && same_spectrum(poles, expected, 3),
          "dynamic poles include all internal modes");
    for (size_t i = 0; i < sizeof(a) / sizeof(a[0]); ++i)
        check(model.A->data[i] == a[i], "dynamic pole computation preserves A");
    check(!SS_Poles(&model, NULL, 3), "dynamic poles reject a missing output buffer");
    Delete_SS_Model(&model, 3, 1, 1);

    SS_Model_Simple simple = {{0}, {0}, {0}, {0}, 0, 0, 0};
    Init_SS_Model_Simple(&simple, 2, 1, 1);
    const float defective[] = {0.5f, 1, 0, 0.5f};
    memcpy(simple.A, defective, sizeof(defective));
    const ComplexDouble repeated[] = {{0.5, 0}, {0.5, 0}};
    check(SS_Poles_Simple(&simple, poles, 2) && same_spectrum(poles, repeated, 2),
          "fixed-capacity pole calculation preserves algebraic multiplicity");
    for (size_t i = 0; i < sizeof(defective) / sizeof(defective[0]); ++i)
        check(simple.A[i] == defective[i], "fixed-capacity pole computation preserves A");
    const Complex previous[] = {poles[0], poles[1], poles[2]};
    check(!SS_Poles_Simple(&simple, poles, 1), "fixed-capacity poles reject a wrong output length");
    check(!SS_Poles(&model, poles, 3), "dynamic poles reject a deleted model");
    for (size_t i = 0; i < sizeof(poles) / sizeof(poles[0]); ++i)
        check(equalComplex(poles[i], previous[i]), "invalid pole requests preserve output");
}
#endif

// Run the state-space tests for both model types.
static void Test_SS_Model(void)
{
    test_dynamic_model();
    test_mimo_model();
    test_simple_model();
}

// Report progress for one group, including when output is redirected.
static void run_test_group(const char *name, void (*run)(void))
{
    printf("Running %s\n", name);
    fflush(stdout);
    run();
    printf("Passed %s\n", name);
}

// Run every test group in a standard host executable.
int main(void)
{
    run_test_group("matrix utilities", test_matrix_edge_cases);
#if SS_MODEL_ENABLE_POLES
    run_test_group("eigenvalues, eigenvectors, and Jordan form", test_spectral_functions);
#endif
    run_test_group("state-space models", Test_SS_Model);
#if SS_MODEL_ENABLE_POLES
    run_test_group("state-space poles", test_ss_poles);
#endif
    puts("Matrix and state-space tests passed.");
    return 0;
}
