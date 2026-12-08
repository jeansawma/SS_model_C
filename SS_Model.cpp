/**
******************************************************************************
* @file    SS_Model.cpp
* @author  Jean Sawma
* @version V1.0
* @date    09-21-2019
* @brief   Source file
******************************************************************************
*/

#include "SS_Model.h"
#include "SS_Port.h"

#include <float.h>
#include <math.h>

typedef struct {
    const float *a, *b, *c, *d;
    size_t n, p, q;
} ModelView;

// Expose a validated dynamic model through the shared evaluation helpers.
static ModelView view(const SS_Model *m)
{
    const ModelView result = {
        m->A->data, m->B->data, m->C->data, m->D->data,
        (size_t)m->n, (size_t)m->p, (size_t)m->q
    };
    return result;
}

// Expose a validated fixed-capacity model through the same helpers.
static ModelView simple_view(const SS_Model_Simple *m)
{
    const ModelView result = {
        m->A, m->B, m->C, m->D, (size_t)m->n, (size_t)m->p, (size_t)m->q
    };
    return result;
}

// Check that a matrix has data and the expected indexable dimensions.
static bool has_shape(const matrix *m, int rows, int cols)
{
    return rows > 0 && cols > 0 && rows <= SS_INT_MAX / cols &&
           m && m->data && m->rows == rows && m->cols == cols;
}

// Check that a row-major matrix fits in one fixed-capacity array.
static bool fits(int rows, int cols)
{
    return rows > 0 && cols > 0 && rows <= N / cols;
}

// Compute left*x + right*u using disjoint source and destination buffers.
static void evaluate(const float *left, const float *right, size_t rows,
                     ModelView m, const double *x, const float *u, double *out)
{
    for (size_t i = 0; i < rows; ++i) {
        double value = 0;
        for (size_t j = 0; j < m.n; ++j)
            value += left[i * m.n + j] * x[j];
        for (size_t j = 0; j < m.p; ++j)
            value += (double)right[i * m.p + j] * u[j];
        out[i] = value;
    }
}

// Check that the result is finite and within the float range.
static bool representable(double value)
{
    return isfinite(value) && fabs(value) <= FLT_MAX;
}

// Validate every element before committing the converted result.
static bool copy_result(const double *values, size_t count, float *out)
{
    for (size_t i = 0; i < count; ++i)
        if (!representable(values[i]))
            return false;
    for (size_t i = 0; i < count; ++i)
        out[i] = (float)values[i];
    return true;
}

// Evaluate the state or output equation, allowing the result to alias an input.
static bool apply(ModelView m, bool output, const float *x, size_t nx,
                  const float *u, size_t nu, float *out, size_t count)
{
    if (!x || !u || !out || nx != m.n || nu != m.p || count != (output ? m.q : m.n) ||
        nx > SS_SIZE_MAX / sizeof(double) || count > SS_SIZE_MAX / sizeof(double) - nx)
        return false;

    double *state = (double *)malloc((nx + count) * sizeof(*state));
    if (!state)
        return false;
    double *values = state + nx;
    for (size_t i = 0; i < nx; ++i)
        state[i] = x[i];
    evaluate(output ? m.c : m.a, output ? m.d : m.b, count, m, state, u, values);
    const bool ok = copy_result(values, count, out);
    free(state);
    return ok;
}

// Apply the discrete state equation or a continuous RK4 step with constant input.
static bool step(ModelView m, SS_Time_Domain domain, float dt,
                 const float *x, size_t nx, const float *u, size_t nu, float *out, size_t count)
{
    if (domain == SS_DISCRETE)
        return apply(m, false, x, nx, u, nu, out, count);
    if (domain != SS_CONTINUOUS || !isfinite(dt) || dt <= 0 || !x || !u || !out ||
        nx != m.n || nu != m.p || count != m.n || nx > SS_SIZE_MAX / sizeof(double) / 3)
        return false;

    double *stage = (double *)malloc(3 * nx * sizeof(*stage));
    if (!stage)
        return false;
    double *slope = stage + nx, *next = slope + nx;
    for (size_t i = 0; i < nx; ++i)
        stage[i] = next[i] = x[i];

    for (int k = 1; k <= 4; ++k) {
        evaluate(m.a, m.b, m.n, m, stage, u, slope);
        const double weight = dt / ((k == 1 || k == 4) ? 6.0 : 3.0);
        const double offset = dt / (k <= 2 ? 2.0 : 1.0);
        for (size_t i = 0; i < nx; ++i) {
            next[i] += weight * slope[i];
            stage[i] = x[i] + offset * slope[i];
        }
    }
    const bool ok = copy_result(next, count, out);
    free(stage);
    return ok;
}

// Reduce a matrix in place with partial pivoting and return the numerical rank.
static size_t eliminate(ComplexDouble *values, size_t rows, size_t cols,
                        size_t pivot_cols, double tolerance)
{
    size_t rank = 0;
    for (size_t col = 0; col < pivot_cols && rank < rows; ++col) {
        size_t pivot = rank;
        for (size_t i = rank + 1; i < rows; ++i)
            if (complex_double_magnitude(values[i * cols + col]) > complex_double_magnitude(values[pivot * cols + col]))
                pivot = i;
        if (complex_double_magnitude(values[pivot * cols + col]) <= tolerance)
            continue;
        for (size_t j = col; j < cols; ++j) {
            ComplexDouble value = values[rank * cols + j];
            values[rank * cols + j] = values[pivot * cols + j];
            values[pivot * cols + j] = value;
        }
        for (size_t i = rank + 1; i < rows; ++i) {
            const ComplexDouble factor = complex_double_divide(values[i * cols + col],
                                                               values[rank * cols + col]);
            values[i * cols + col] = complex_double_create(0, 0);
            for (size_t j = col + 1; j < cols; ++j) {
                const size_t index = i * cols + j;
                const ComplexDouble term = complex_double_multiply(factor, values[rank * cols + j]);
                values[index] = complex_double_subtract(values[index], term);
            }
        }
        ++rank;
    }
    return rank;
}

// Test the rank of a generated analysis matrix and release its storage.
static bool full_rank(matrix *m, int n, double tolerance)
{
    if (!m)
        return false;
    const size_t entries = (size_t)m->rows * m->cols;
    ComplexDouble *values = NULL;
    double scale = 0;
    bool ok = false;
    if (entries > SS_SIZE_MAX / sizeof(*values))
        goto done;
    values = (ComplexDouble *)malloc(entries * sizeof(*values));
    if (!values)
        goto done;
    for (size_t i = 0; i < entries; ++i) {
        const double value = m->data[i];
        if (!isfinite(value))
            goto done;
        values[i] = complex_double_create(value, 0);
        scale = fmax(scale, fabs(value));
    }
    ok = eliminate(values, m->rows, m->cols, m->cols, tolerance * scale) == (size_t)n;

done:
    free(values);
    deleteMatrix(m);
    return ok;
}

// Allocate zero-filled model matrices and clear partial allocations on failure.
bool Try_Init_SS_Model(SS_Model *model, int n, int p, int q)
{
    if (!model)
        return false;
    const SS_Model empty = {NULL, NULL, NULL, NULL, 0, 0, 0};
    *model = empty;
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

// Initialize a dynamic model using the legacy void interface.
void Init_SS_Model(SS_Model *model, int n, int p, int q)
{
    Try_Init_SS_Model(model, n, p, q);
}

// Free the owned matrices and reset the dynamic model to its empty state.
void Delete_SS_Model(SS_Model *model, int n, int p, int q)
{
    (void)n;
    (void)p;
    (void)q;
    if (!model)
        return;
    deleteMatrix(model->A);
    deleteMatrix(model->B);
    deleteMatrix(model->C);
    deleteMatrix(model->D);
    const SS_Model empty = {NULL, NULL, NULL, NULL, 0, 0, 0};
    *model = empty;
}

// Clear the fixed-capacity model and record dimensions if they fit.
void Init_SS_Model_Simple(SS_Model_Simple *model, int n, int p, int q)
{
    if (!model)
        return;
    const SS_Model_Simple empty = {{0}, {0}, {0}, {0}, 0, 0, 0};
    *model = empty;
    if (fits(n, n) && fits(n, p) && fits(q, n) && fits(q, p)) {
        model->n = n;
        model->p = p;
        model->q = q;
    }
}

// Check the dimensions and storage of all four dynamic model matrices.
bool Is_Valid_SS_Model(const SS_Model *model)
{
    return model && has_shape(model->A, model->n, model->n) &&
           has_shape(model->B, model->n, model->p) &&
           has_shape(model->C, model->q, model->n) &&
           has_shape(model->D, model->q, model->p);
}

// Check that all four matrix shapes fit the fixed-capacity model.
bool Is_Valid_SS_Model_Simple(const SS_Model_Simple *model)
{
    return model && fits(model->n, model->n) && fits(model->n, model->p) &&
           fits(model->q, model->n) && fits(model->q, model->p);
}

// Evaluate A*x + B*u for a dynamic model.
bool SS_State_Equation(const SS_Model *model, const float *x, size_t nx,
                       const float *u, size_t nu, float *out, size_t count)
{
    return Is_Valid_SS_Model(model) && apply(view(model), false, x, nx, u, nu, out, count);
}

// Evaluate A*x + B*u for a fixed-capacity model.
bool SS_State_Equation_Simple(const SS_Model_Simple *model, const float *x, size_t nx,
                              const float *u, size_t nu, float *out, size_t count)
{
    return Is_Valid_SS_Model_Simple(model) &&
           apply(simple_view(model), false, x, nx, u, nu, out, count);
}

// Evaluate C*x + D*u for a dynamic model.
bool SS_Output(const SS_Model *model, const float *x, size_t nx,
               const float *u, size_t nu, float *out, size_t count)
{
    return Is_Valid_SS_Model(model) && apply(view(model), true, x, nx, u, nu, out, count);
}

// Evaluate C*x + D*u for a fixed-capacity model.
bool SS_Output_Simple(const SS_Model_Simple *model, const float *x, size_t nx,
                      const float *u, size_t nu, float *out, size_t count)
{
    return Is_Valid_SS_Model_Simple(model) &&
           apply(simple_view(model), true, x, nx, u, nu, out, count);
}

// Advance a dynamic model by one continuous or discrete step.
bool SS_Step(const SS_Model *model, SS_Time_Domain domain, float dt,
             const float *x, size_t nx, const float *u, size_t nu, float *out, size_t count)
{
    return Is_Valid_SS_Model(model) && step(view(model), domain, dt, x, nx, u, nu, out, count);
}

// Advance a fixed-capacity model by one continuous or discrete step.
bool SS_Step_Simple(const SS_Model_Simple *model, SS_Time_Domain domain, float dt,
                    const float *x, size_t nx, const float *u, size_t nu, float *out, size_t count)
{
    return Is_Valid_SS_Model_Simple(model) &&
           step(simple_view(model), domain, dt, x, nx, u, nu, out, count);
}

// Build the controllability matrix [B, A*B, ..., A^(n-1)*B].
matrix *SS_Controllability_Matrix(const SS_Model *model)
{
    if (!Is_Valid_SS_Model(model))
        return NULL;

    const int n = model->n, p = model->p, cols = n * p;
    matrix *result = newMatrix(n, cols);
    if (!result)
        return NULL;
    matrix *current = model->B;
    for (int k = 0; k < n; ++k) {
        for (int i = 0; i < n; ++i)
            memcpy(result->data + i * cols + k * p, current->data + i * p,
                   (size_t)p * sizeof(float));
        matrix *next = k + 1 < n ? product(model->A, current) : NULL;
        if (k > 0)
            deleteMatrix(current);
        if (k + 1 < n && !next) {
            deleteMatrix(result);
            return NULL;
        }
        current = next;
    }
    return result;
}

// Stack C through C*A^(n-1) to build the observability matrix.
matrix *SS_Observability_Matrix(const SS_Model *model)
{
    if (!Is_Valid_SS_Model(model))
        return NULL;

    const int n = model->n, block_size = model->q * n;
    matrix *result = newMatrix(block_size, n);
    if (!result)
        return NULL;
    matrix *current = model->C;
    for (int k = 0; k < n; ++k) {
        memcpy(result->data + k * block_size, current->data, (size_t)block_size * sizeof(float));
        matrix *next = k + 1 < n ? product(current, model->A) : NULL;
        if (k > 0)
            deleteMatrix(current);
        if (k + 1 < n && !next) {
            deleteMatrix(result);
            return NULL;
        }
        current = next;
    }
    return result;
}

// Check controllability using the caller's relative rank tolerance.
bool SS_Is_Controllable_With_Tolerance(const SS_Model *model, double tolerance)
{
    return Is_Valid_SS_Model(model) && isfinite(tolerance) && tolerance >= 0 &&
           full_rank(SS_Controllability_Matrix(model), model->n, tolerance);
}

// Check observability using the caller's relative rank tolerance.
bool SS_Is_Observable_With_Tolerance(const SS_Model *model, double tolerance)
{
    return Is_Valid_SS_Model(model) && isfinite(tolerance) && tolerance >= 0 &&
           full_rank(SS_Observability_Matrix(model), model->n, tolerance);
}

// Check controllability using the default rank tolerance.
bool SS_Is_Controllable(const SS_Model *model)
{
    return SS_Is_Controllable_With_Tolerance(model, 1e-7);
}

// Check observability using the default rank tolerance.
bool SS_Is_Observable(const SS_Model *model)
{
    return SS_Is_Observable_With_Tolerance(model, 1e-7);
}

// Solve (point*I - A)*H = B and write C*H + D in row-major order.
bool SS_Transfer_Matrix(const SS_Model *model, Complex point, Complex *out, size_t count)
{
    if (!Is_Valid_SS_Model(model) || !out || !isfinite(point.real) || !isfinite(point.imag))
        return false;

    const ModelView m = view(model);
    const size_t cols = m.n + m.p;
    if (count != m.q * m.p || m.n > SS_SIZE_MAX / sizeof(ComplexDouble) / cols ||
        count > SS_SIZE_MAX / sizeof(Complex))
        return false;

    ComplexDouble *augmented = (ComplexDouble *)malloc(m.n * cols * sizeof(*augmented));
    Complex *result = NULL;
    bool ok = false;
    if (!augmented)
        return false;

    double scale = 0;
    for (size_t i = 0; i < m.n; ++i) {
        for (size_t j = 0; j < m.n; ++j) {
            ComplexDouble value = complex_double_create(-(double)m.a[i * m.n + j], 0);
            if (i == j) {
                value.real += point.real;
                value.imag = point.imag;
            }
            const double magnitude = complex_double_magnitude(value);
            if (!isfinite(magnitude))
                goto done;
            augmented[i * cols + j] = value;
            scale = fmax(scale, magnitude);
        }
        for (size_t j = 0; j < m.p; ++j)
            augmented[i * cols + m.n + j] = complex_double_create(m.b[i * m.p + j], 0);
    }
    if (eliminate(augmented, m.n, cols, m.n, scale * m.n * DBL_EPSILON) != m.n)
        goto done;
    for (size_t i = m.n; i-- > 0;) {
        for (size_t j = m.n; j < cols; ++j) {
            ComplexDouble rhs = augmented[i * cols + j];
            for (size_t k = i + 1; k < m.n; ++k) {
                const ComplexDouble term = complex_double_multiply(augmented[i * cols + k],
                                                                    augmented[k * cols + j]);
                rhs = complex_double_subtract(rhs, term);
            }
            augmented[i * cols + j] = complex_double_divide(rhs, augmented[i * cols + i]);
        }
    }

    result = (Complex *)malloc(count * sizeof(*result));
    if (!result)
        goto done;
    for (size_t i = 0; i < m.q; ++i) {
        for (size_t j = 0; j < m.p; ++j) {
            ComplexDouble value = complex_double_create(m.d[i * m.p + j], 0);
            for (size_t k = 0; k < m.n; ++k) {
                const ComplexDouble term = complex_double_scale(augmented[k * cols + m.n + j],
                                                                 m.c[i * m.n + k]);
                value = complex_double_add(value, term);
            }
            if (!representable(value.real) || !representable(value.imag))
                goto done;
            result[i * m.p + j] = createComplex((float)value.real, (float)value.imag);
        }
    }
    memcpy(out, result, count * sizeof(*out));
    ok = true;

done:
    free(result);
    free(augmented);
    return ok;
}

#if SS_MODEL_ENABLE_POLES
// Compute the dynamic model's poles from the eigenvalues of A.
bool SS_Poles(const SS_Model *model, Complex *poles, size_t count)
{
    return Is_Valid_SS_Model(model) && Eigenvalues(model->A, poles, count);
}

// Compute the fixed-capacity model's poles from a bounded copy of A.
bool SS_Poles_Simple(const SS_Model_Simple *model, Complex *poles, size_t count)
{
    if (!Is_Valid_SS_Model_Simple(model) || !poles || count != (size_t)model->n)
        return false;
    const int n = model->n;
    float coefficients[N];
    memcpy(coefficients, model->A, (size_t)n * n * sizeof(*coefficients));
    const matrix state = {n, n, coefficients};
    return Eigenvalues(&state, poles, count);
}
#endif
