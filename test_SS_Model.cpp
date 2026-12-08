#include "SS_Model.h"
#include "ComplexMatrix.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

namespace {
void check(bool condition, const char *message)
{
    if (!condition) {
        std::fprintf(stderr, "FAIL: %s\n", message);
        std::exit(EXIT_FAILURE);
    }
}

bool near(double actual, double expected, double tolerance = 1e-6)
{
    return std::abs(actual - expected) <= tolerance;
}

using Scalar = std::complex<double>;

Scalar as_scalar(Complex value)
{
    return {value.real, value.imag};
}

bool same_spectrum(const Complex *actual, const Scalar *expected, size_t count)
{
    std::vector<Scalar> unmatched(expected, expected + count);
    for (size_t i = 0; i < count; ++i) {
        const auto match = std::find_if(unmatched.begin(), unmatched.end(), [&](Scalar value) {
            return std::abs(as_scalar(actual[i]) - value) <= 2e-6;
        });
        if (match == unmatched.end())
            return false;
        unmatched.erase(match);
    }
    return unmatched.empty();
}

void test_eigenpairs()
{
    // Similar to the direct sum of a rotation/dilation block and [-2].
    float a[] = {3, -5, 0, 2.5f, -4, -1.5f, 0, -1, 1};
    const matrix input{3, 3, a};
    const Scalar expected[] = {{1, 1}, {1, -1}, {-2, 0}};
    Complex values[3]{};
    complex_matrix vectors;
    check(Eigenvalues(&input, values, 3) && same_spectrum(values, expected, 3),
          "eigenvalues include both members of a conjugate pair");
    check(Eigen_Decomposition(&input, values, 3, &vectors) &&
          same_spectrum(values, expected, 3), "eigendecomposition spectrum");
    check(vectors.rows == 3 && vectors.cols == 3 && vectors.data.size() == 9,
          "eigendecomposition returns one column per eigenvalue");
    for (int col = 0; col < 3; ++col) {
        double norm_squared = 0;
        for (int row = 0; row < 3; ++row) {
            Scalar av{};
            for (int k = 0; k < 3; ++k)
                av += double(a[3 * row + k]) * as_scalar(vectors.data[3 * k + col]);
            const auto v = as_scalar(vectors.data[3 * row + col]);
            norm_squared += std::norm(v);
            check(std::abs(av - as_scalar(values[col]) * v) <= 2e-6,
                  "each right eigenvector satisfies Av = lambda v");
        }
        check(near(norm_squared, 1), "right eigenvectors have unit norm");
    }
}

template<int Order>
void check_independent_basis(const complex_matrix &basis)
{
    // Orthogonalize each column to check whether it adds an independent direction.
    Scalar orthonormal[Order][Order]{};
    for (int col = 0; col < Order; ++col) {
        auto &vector = orthonormal[col];
        double original_norm_squared = 0;
        for (int row = 0; row < Order; ++row) {
            vector[row] = as_scalar(basis.data[Order * row + col]);
            original_norm_squared += std::norm(vector[row]);
        }
        for (int prev = 0; prev < col; ++prev) {
            Scalar projection{};
            for (int row = 0; row < Order; ++row)
                projection += std::conj(orthonormal[prev][row]) * vector[row];
            for (int row = 0; row < Order; ++row)
                vector[row] -= projection * orthonormal[prev][row];
        }
        double residual_squared = 0;
        for (Scalar v : vector)
            residual_squared += std::norm(v);
        check(residual_squared > 1e-12 * original_norm_squared, "Jordan basis is independent");
        const double norm = std::sqrt(residual_squared);
        for (Scalar &v : vector)
            v /= norm;
    }
}

template<int Order>
void check_jordan(float (&a)[Order * Order], const Scalar (&expected)[Order], int expected_links)
{
    const matrix input{Order, Order, a};
    complex_matrix jordan, basis;
    check(Jordan_Form(&input, &jordan, &basis), "compute Jordan form and its basis");
    check(jordan.rows == Order && jordan.cols == Order && jordan.data.size() == Order * Order &&
          basis.rows == Order && basis.cols == Order && basis.data.size() == Order * Order,
          "Jordan form and basis dimensions");
    Complex diagonal[Order];
    for (int i = 0; i < Order; ++i)
        diagonal[i] = jordan.data[Order * i + i];
    check(same_spectrum(diagonal, expected, Order), "Jordan diagonal matches eigenvalues");
    int links = 0;
    for (int row = 0; row < Order; ++row) {
        for (int col = 0; col < Order; ++col) {
            Scalar ap{}, pj{};
            for (int k = 0; k < Order; ++k) {
                ap += double(a[Order * row + k]) * as_scalar(basis.data[Order * k + col]);
                pj += as_scalar(basis.data[Order * row + k]) *
                      as_scalar(jordan.data[Order * k + col]);
            }
            check(std::abs(ap - pj) <= 2e-6, "Jordan basis satisfies AP = PJ");
            if (row == col)
                continue;
            const Scalar entry = as_scalar(jordan.data[Order * row + col]);
            if (col == row + 1 && std::abs(entry - Scalar(1)) <= 1e-6) {
                check(std::abs(as_scalar(diagonal[row]) - as_scalar(diagonal[col])) <= 1e-6,
                      "a Jordan chain connects equal eigenvalues");
                ++links;
            } else {
                check(std::abs(entry) <= 1e-6, "entries outside Jordan blocks are zero");
            }
        }
    }
    check(links == expected_links, "Jordan block sizes match the eigenspace dimensions");
    check_independent_basis<Order>(basis);
}

void test_jordan_form()
{
    const Scalar repeated[] = {{2, 0}, {2, 0}, {-1, 0}};
    float defective[] = {5, -5, -3, 2.25f, -2.5f, -2.25f, 1.5f, -2, 0.5f};
    check_jordan(defective, repeated, 1);
    float diagonalizable[] = {4.25f, -4.5f, -2.25f, 2.25f, -2.5f, -2.25f,
                              0.75f, -1.5f, 1.25f};
    check_jordan(diagonalizable, repeated, 0);
    const Scalar zeros[] = {{}, {}, {}};
    float nilpotent[] = {0, 2, 1, 0, 0, 3, 0, 0, 0};
    check_jordan(nilpotent, zeros, 2);
    const Scalar conjugates[] = {{1, 1}, {1, -1}, {-2, 0}};
    float complex_pair[] = {3, -5, 0, 2.5f, -4, -1.5f, 0, -1, 1};
    check_jordan(complex_pair, conjugates, 0);
    const Scalar complex_repeats[] = {{1, 1}, {1, 1}, {1, -1}, {1, -1}};
    float complex_defective[] = {1, -1, 1, 0, 1, 1, 0, 1,
                                 0, 0, 1, -1, 0, 0, 1, 1};
    check_jordan(complex_defective, complex_repeats, 2);
}

void test_invalid_spectral_inputs()
{
    float a[] = {1, 0};
    const matrix rectangular{1, 2, a};
    const matrix square{1, 1, a};
    const Complex sentinel{17, -5};
    Complex value = sentinel;
    complex_matrix vectors, basis;
    vectors.rows = vectors.cols = 1;
    vectors.data.push_back(sentinel);
    basis.rows = basis.cols = 1;
    basis.data.push_back(sentinel);
    check(!Eigenvalues(&square, &value, 0), "reject the wrong eigenvalue count");
    check(!Eigen_Decomposition(&rectangular, &value, 1, &vectors),
          "reject a nonsquare eigendecomposition input");
    check(!Jordan_Form(&square, &vectors, &basis, -1), "reject negative Jordan tolerance");
    check(!Jordan_Form(&square, &vectors, &vectors), "reject aliased Jordan outputs");
    a[0] = std::numeric_limits<float>::infinity();
    check(!Eigenvalues(&square, &value, 1), "reject nonfinite matrix entries");
    check(!Jordan_Form(&square, &vectors, &basis), "reject nonfinite Jordan input");
    check(equalComplex(value, sentinel) &&
          vectors.rows == 1 && vectors.cols == 1 && vectors.data.size() == 1 &&
          equalComplex(vectors.data.front(), sentinel) &&
          basis.rows == 1 && basis.cols == 1 && basis.data.size() == 1 &&
          equalComplex(basis.data.front(), sentinel), "failed spectral operations preserve outputs");
}

void test_dynamic_model()
{
    SS_Model model{};
    check(!Try_Init_SS_Model(&model, -1, 1, 1), "reject negative dimensions");
    check(!Try_Init_SS_Model(&model, std::numeric_limits<int>::max(), 1, 1),
          "reject overflowing matrix size");
    check(!Is_Valid_SS_Model(&model), "failed initialization clears model");
    check(Try_Init_SS_Model(&model, 2, 1, 1), "initialize dynamic model");
    check(Is_Valid_SS_Model(&model), "dynamic shape");
    check(model.D->data[0] == 0, "zero initialization");

    const float a[] = {0, 1, -2, -3};
    std::copy_n(a, 4, model.A->data);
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
    check(!SS_Step(&model, SS_Time_Domain::Continuous, 0, x, 2, u, 1, derivative, 2),
          "reject zero continuous time step");
    check(SS_Step(&model, SS_Time_Domain::Discrete, 0, x, 2, u, 1, x, 2) &&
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
    check(!SS_Is_Observable(&model, -1), "reject invalid rank tolerance");

    Complex response{};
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

void test_mimo_model()
{
    SS_Model model{};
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

void test_simple_model()
{
    SS_Model_Simple model{};
    Init_SS_Model_Simple(&model, 7, 1, 1);
    check(!Is_Valid_SS_Model(&model), "reject fixed-capacity overflow");
    Init_SS_Model_Simple(&model, 1, 1, 1);
    check(Is_Valid_SS_Model(&model), "fixed-capacity initializer");
    model.A[0] = -1;
    model.B[0] = 1;
    model.C[0] = 2;
    model.D[0] = 0.5f;
    const float x = 1, u = 3;
    float result = 0;
    check(SS_State_Equation(&model, &x, 1, &u, 1, &result, 1) && near(result, 2),
          "fixed-capacity state equation");
    check(SS_Output(&model, &x, 1, &u, 1, &result, 1) && near(result, 3.5),
          "fixed-capacity output equation");
    check(SS_Step(&model, SS_Time_Domain::Continuous, 0.1f, &x, 1, &u, 1, &result, 1) &&
          near(result, 3 - 2 * std::exp(-0.1), 2e-7), "RK4 compared with analytic solution");
}

void test_ss_poles()
{
    SS_Model model{};
    check(Try_Init_SS_Model(&model, 3, 1, 1), "initialize dynamic pole test");
    const float a[] = {0, -2, 0, 2, 0, 0, 0, 0, -3};
    std::copy_n(a, 9, model.A->data);
    const Scalar expected[] = {{0, 2}, {0, -2}, {-3, 0}};
    Complex poles[3]{};
    // B and C are zero, so these modes cancel in the transfer matrix.
    check(SS_Poles(&model, poles, 3) && same_spectrum(poles, expected, 3),
          "dynamic poles include all internal modes");
    Delete_SS_Model(&model, 3, 1, 1);

    SS_Model_Simple simple{};
    Init_SS_Model_Simple(&simple, 2, 1, 1);
    const float defective[] = {0.5f, 1, 0, 0.5f};
    std::copy_n(defective, 4, simple.A);
    const Scalar repeated[] = {{0.5, 0}, {0.5, 0}};
    check(SS_Poles(&simple, poles, 2) && same_spectrum(poles, repeated, 2),
          "fixed-capacity pole calculation preserves algebraic multiplicity");
    const Complex first_pole = poles[0];
    check(!SS_Poles(&simple, poles, 1) && !SS_Poles(&model, poles, 3) &&
          equalComplex(poles[0], first_pole), "invalid pole requests preserve output");
}
} // namespace

void Test_SS_Model()
{
    test_dynamic_model();
    test_mimo_model();
    test_simple_model();
    test_ss_poles();
}

int main()
{
    test_eigenpairs();
    test_jordan_form();
    test_invalid_spectral_inputs();
    Test_SS_Model();
    std::puts("Matrix and state-space tests passed.");
}
