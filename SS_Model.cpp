/**
******************************************************************************
* @file    SS_Model.c
* @author  Jean Sawma
* @version V1.0
* @date    09-21-2019
* @brief   Source file
******************************************************************************
*/

#include "SS_Model.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <vector>

namespace {
struct ModelView {
    const float *a, *b, *c, *d;
    size_t n, p, q;
};

ModelView view(const SS_Model &m)
{
    return {m.A->data, m.B->data, m.C->data, m.D->data,
            size_t(m.n), size_t(m.p), size_t(m.q)};
}

ModelView view(const SS_Model_Simple &m)
{
    return {m.A, m.B, m.C, m.D, size_t(m.n), size_t(m.p), size_t(m.q)};
}

bool has_shape(const matrix *m, int rows, int cols)
{
    return m && m->data && m->rows == rows && m->cols == cols;
}

bool fits(int rows, int cols)
{
    return rows > 0 && cols > 0 && rows <= N / cols;
}

// Compute left*x + right*u. Source and destination vectors are disjoint.
template<class State>
void evaluate(const float *left, const float *right, size_t rows,
              const ModelView &m, const State *x, const float *u, double *out)
{
    for (size_t i = 0; i < rows; ++i) {
        double value = 0;
        for (size_t j = 0; j < m.n; ++j)
            value += double(left[i * m.n + j]) * x[j];
        for (size_t j = 0; j < m.p; ++j)
            value += double(right[i * m.p + j]) * u[j];
        out[i] = value;
    }
}

bool representable(double value)
{
    return std::isfinite(value) && std::abs(value) <= std::numeric_limits<float>::max();
}

bool copy_result(const std::vector<double> &values, float *out)
{
    if (!std::all_of(values.begin(), values.end(), representable))
        return false;
    std::copy(values.begin(), values.end(), out);
    return true;
}

template<class Model>
bool apply(const Model *model, bool output, const float *x, size_t nx,
           const float *u, size_t nu, float *out, size_t count)
{
    if (!Is_Valid_SS_Model(model) || !x || !u || !out)
        return false;
    const auto m = view(*model);
    if (nx != m.n || nu != m.p || count != (output ? m.q : m.n))
        return false;
    std::vector<double> values(count);
    evaluate(output ? m.c : m.a, output ? m.d : m.b, count, m, x, u, values.data());
    return copy_result(values, out);
}

template<class Model>
bool step(const Model *model, SS_Time_Domain domain, float dt,
          const float *x, size_t nx, const float *u, size_t nu, float *out, size_t count)
{
    if (domain == SS_Time_Domain::Discrete)
        return apply(model, false, x, nx, u, nu, out, count);
    if (domain != SS_Time_Domain::Continuous || !std::isfinite(dt) || dt <= 0 ||
        !Is_Valid_SS_Model(model) || !x || !u || !out)
        return false;
    const auto m = view(*model);
    if (nx != m.n || nu != m.p || count != m.n)
        return false;

    std::vector<double> stage(m.n), slope(m.n), next(x, x + nx);
    evaluate(m.a, m.b, m.n, m, x, u, slope.data());
    for (size_t i = 0; i < m.n; ++i) {
        next[i] += dt / 6.0 * slope[i];
        stage[i] = x[i] + dt / 2.0 * slope[i];
    }
    for (int k = 2; k <= 4; ++k) {
        evaluate(m.a, m.b, m.n, m, stage.data(), u, slope.data());
        for (size_t i = 0; i < m.n; ++i) {
            next[i] += dt / (k == 4 ? 6.0 : 3.0) * slope[i];
            stage[i] = x[i] + dt / (k == 2 ? 2.0 : 1.0) * slope[i];
        }
    }
    return copy_result(next, out);
}

using MatrixOwner = std::unique_ptr<matrix, decltype(&deleteMatrix)>;

template<class Scalar>
size_t eliminate(std::vector<Scalar> &values, size_t rows, size_t cols,
                 size_t pivot_cols, double tolerance)
{
    size_t rank = 0;
    for (size_t col = 0; col < pivot_cols && rank < rows; ++col) {
        size_t pivot = rank;
        for (size_t i = rank + 1; i < rows; ++i)
            if (std::abs(values[i * cols + col]) > std::abs(values[pivot * cols + col]))
                pivot = i;
        if (std::abs(values[pivot * cols + col]) <= tolerance)
            continue;
        for (size_t j = col; j < cols; ++j)
            std::swap(values[rank * cols + j], values[pivot * cols + j]);
        for (size_t i = rank + 1; i < rows; ++i) {
            const auto factor = values[i * cols + col] / values[rank * cols + col];
            values[i * cols + col] = Scalar{};
            for (size_t j = col + 1; j < cols; ++j)
                values[i * cols + j] -= factor * values[rank * cols + j];
        }
        ++rank;
    }
    return rank;
}

bool full_rank(matrix *raw, int n, double tolerance)
{
    MatrixOwner m(raw, deleteMatrix);
    if (!m || !std::isfinite(tolerance) || tolerance < 0)
        return false;
    std::vector<double> values(m->data, m->data + size_t(m->rows) * m->cols);
    double scale = 0;
    for (double x : values) {
        if (!std::isfinite(x))
            return false;
        scale = std::max(scale, std::abs(x));
    }
    return eliminate(values, m->rows, m->cols, m->cols, tolerance * scale) == size_t(n);
}
} // namespace

bool Try_Init_SS_Model(SS_Model *model, int n, int p, int q)
{
    if (!model)
        return false;
    *model = {};
    if (n <= 0 || p <= 0 || q <= 0)
        return false;
    model->A = newZeros(n, n);
    if (model->A) model->B = newZeros(n, p);
    if (model->B) model->C = newZeros(q, n);
    if (model->C) model->D = newZeros(q, p);
    if (!model->D) {
        Delete_SS_Model(model, n, p, q);
        return false;
    }
    model->n = n;
    model->p = p;
    model->q = q;
    return true;
}

void Init_SS_Model(SS_Model *model, int n, int p, int q)
{
    Try_Init_SS_Model(model, n, p, q);
}

void Delete_SS_Model(SS_Model *model, int, int, int)
{
    if (!model)
        return;
    deleteMatrix(model->A);
    deleteMatrix(model->B);
    deleteMatrix(model->C);
    deleteMatrix(model->D);
    *model = {};
}

void Init_SS_Model_Simple(SS_Model_Simple *model, int n, int p, int q)
{
    if (!model)
        return;
    *model = {};
    if (fits(n, n) && fits(n, p) && fits(q, n) && fits(q, p)) {
        model->n = n;
        model->p = p;
        model->q = q;
    }
}

bool Is_Valid_SS_Model(const SS_Model *model)
{
    return model && model->n > 0 && model->p > 0 && model->q > 0 &&
           has_shape(model->A, model->n, model->n) &&
           has_shape(model->B, model->n, model->p) &&
           has_shape(model->C, model->q, model->n) &&
           has_shape(model->D, model->q, model->p);
}

bool Is_Valid_SS_Model(const SS_Model_Simple *model)
{
    return model && fits(model->n, model->n) && fits(model->n, model->p) &&
           fits(model->q, model->n) && fits(model->q, model->p);
}

bool SS_State_Equation(const SS_Model *model, const float *x, size_t nx,
                       const float *u, size_t nu, float *out, size_t count)
{
    return apply(model, false, x, nx, u, nu, out, count);
}

bool SS_State_Equation(const SS_Model_Simple *model, const float *x, size_t nx,
                       const float *u, size_t nu, float *out, size_t count)
{
    return apply(model, false, x, nx, u, nu, out, count);
}

bool SS_Output(const SS_Model *model, const float *x, size_t nx,
               const float *u, size_t nu, float *out, size_t count)
{
    return apply(model, true, x, nx, u, nu, out, count);
}

bool SS_Output(const SS_Model_Simple *model, const float *x, size_t nx,
               const float *u, size_t nu, float *out, size_t count)
{
    return apply(model, true, x, nx, u, nu, out, count);
}

bool SS_Step(const SS_Model *model, SS_Time_Domain domain, float dt,
             const float *x, size_t nx, const float *u, size_t nu, float *out, size_t count)
{
    return step(model, domain, dt, x, nx, u, nu, out, count);
}

bool SS_Step(const SS_Model_Simple *model, SS_Time_Domain domain, float dt,
             const float *x, size_t nx, const float *u, size_t nu, float *out, size_t count)
{
    return step(model, domain, dt, x, nx, u, nu, out, count);
}

matrix *SS_Controllability_Matrix(const SS_Model *model)
{
    if (!Is_Valid_SS_Model(model))
        return nullptr;
    const int columns = model->B->rows * model->B->cols;
    MatrixOwner result(newMatrix(model->n, columns), deleteMatrix);
    if (!result)
        return nullptr;
    MatrixOwner block(nullptr, deleteMatrix);
    matrix *current = model->B;
    for (int k = 0; k < model->n; ++k) {
        if (k > 0) {
            block.reset(product(model->A, current));
            current = block.get();
            if (!current)
                return nullptr;
        }
        for (int i = 0; i < model->n; ++i)
            std::copy_n(current->data + i * model->p, model->p,
                        result->data + i * columns + k * model->p);
    }
    return result.release();
}

matrix *SS_Observability_Matrix(const SS_Model *model)
{
    if (!Is_Valid_SS_Model(model))
        return nullptr;
    const int block_size = model->C->rows * model->C->cols;
    MatrixOwner result(newMatrix(block_size, model->n), deleteMatrix);
    if (!result)
        return nullptr;
    MatrixOwner block(nullptr, deleteMatrix);
    matrix *current = model->C;
    for (int k = 0; k < model->n; ++k) {
        if (k > 0) {
            block.reset(product(current, model->A));
            current = block.get();
            if (!current)
                return nullptr;
        }
        std::copy_n(current->data, block_size, result->data + k * block_size);
    }
    return result.release();
}

bool SS_Is_Controllable(const SS_Model *model, double tolerance)
{
    return Is_Valid_SS_Model(model) &&
           full_rank(SS_Controllability_Matrix(model), model->n, tolerance);
}

bool SS_Is_Observable(const SS_Model *model, double tolerance)
{
    return Is_Valid_SS_Model(model) &&
           full_rank(SS_Observability_Matrix(model), model->n, tolerance);
}

bool SS_Transfer_Matrix(const SS_Model *model, Complex point, Complex *out, size_t count)
{
    if (!Is_Valid_SS_Model(model) || !out ||
        !std::isfinite(point.real) || !std::isfinite(point.imag))
        return false;
    const auto m = view(*model);
    if (count != m.q * m.p)
        return false;

    using Scalar = std::complex<double>;
    const size_t cols = m.n + m.p;
    std::vector<Scalar> augmented(m.n * cols);
    double scale = 0;
    for (size_t i = 0; i < m.n; ++i) {
        for (size_t j = 0; j < m.n; ++j) {
            Scalar value = -double(m.a[i * m.n + j]);
            if (i == j)
                value += Scalar(point.real, point.imag);
            if (!std::isfinite(std::abs(value)))
                return false;
            augmented[i * cols + j] = value;
            scale = std::max(scale, std::abs(value));
        }
        std::copy_n(m.b + i * m.p, m.p, augmented.begin() + i * cols + m.n);
    }
    const double tolerance = scale * m.n * std::numeric_limits<double>::epsilon();
    if (eliminate(augmented, m.n, cols, m.n, tolerance) != m.n)
        return false;
    for (size_t i = m.n; i-- > 0;) {
        for (size_t j = m.n; j < cols; ++j) {
            auto &rhs = augmented[i * cols + j];
            for (size_t k = i + 1; k < m.n; ++k)
                rhs -= augmented[i * cols + k] * augmented[k * cols + j];
            rhs /= augmented[i * cols + i];
        }
    }

    std::vector<Complex> result(count);
    for (size_t i = 0; i < m.q; ++i) {
        for (size_t j = 0; j < m.p; ++j) {
            Scalar value = m.d[i * m.p + j];
            for (size_t k = 0; k < m.n; ++k)
                value += double(m.c[i * m.n + k]) * augmented[k * cols + m.n + j];
            if (!representable(value.real()) || !representable(value.imag()))
                return false;
            result[i * m.p + j] = createComplex(float(value.real()), float(value.imag()));
        }
    }
    std::copy(result.begin(), result.end(), out);
    return true;
}

bool SS_Poles(const SS_Model *model, Complex *poles, size_t count)
{
    return Is_Valid_SS_Model(model) && Eigenvalues(model->A, poles, count);
}

bool SS_Poles(const SS_Model_Simple *model, Complex *poles, size_t count)
{
    if (!Is_Valid_SS_Model(model) || !poles || count != static_cast<size_t>(model->n))
        return false;
    const int n = model->n;
    float coefficients[N];
    std::copy_n(model->A, n * n, coefficients);
    const matrix state{n, n, coefficients};
    return Eigenvalues(&state, poles, count);
}
