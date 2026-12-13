#include "SS_Model_Control.h"
#include "SS_Port.h"

#include <float.h>
#include <math.h>

/* Check storage dimensions before reading a contiguous matrix buffer. */
static bool valid_shape(const matrix *m, size_t rows, size_t cols)
{
    return m && m->data && m->rows > 0 && m->cols > 0 &&
           (size_t)m->rows == rows && (size_t)m->cols == cols &&
           rows <= SS_SIZE_MAX / sizeof(float) / cols;
}

/* Validate all coefficients before solving a QP. */
static bool valid_matrix(const matrix *m, size_t rows, size_t cols)
{
    if (!valid_shape(m, rows, cols))
        return false;
    for (size_t i = 0; i < rows * cols; ++i)
        if (!isfinite(m->data[i]))
            return false;
    return true;
}

/* Check float rounding and feasibility before writing any output elements. */
static SS_QP_Status publish_solution(const double *x, size_t n, const matrix *a,
                                     const matrix *b, double reconstruction_error, float *solution)
{
    for (size_t i = 0; i < n; ++i)
        if (!isfinite(x[i]) || fabs(x[i]) > FLT_MAX)
            return SS_QP_NUMERIC_FAILURE;

    if (a) {
        for (size_t i = 0; i < (size_t)a->rows; ++i) {
            double sum = 0;
            double magnitude = 0;
            double row_norm = 0;
            for (size_t j = 0; j < n; ++j) {
                const double coefficient = a->data[i * n + j];
                const double term = coefficient * (float)x[j];
                row_norm += fabs(coefficient);
                sum += term;
                magnitude += fabs(term);
            }
            const double rhs = b->data[i];
            const double tolerance = (16.0 * FLT_EPSILON + 8.0 * n * DBL_EPSILON) *
                                     fmax(magnitude, fabs(rhs)) +
                                     row_norm * reconstruction_error;
            if (!isfinite(sum) || !isfinite(magnitude) || !isfinite(tolerance) ||
                sum - rhs > tolerance)
                return SS_QP_NUMERIC_FAILURE;
        }
    }

    for (size_t i = 0; i < n; ++i)
        solution[i] = (float)x[i];
    return SS_QP_OK;
}

/* Solve a scalar QP exactly in its feasible interval, before float rounding. */
static SS_QP_Status solve_scalar(double hessian, double gradient, const matrix *a,
                                 const matrix *b, float *solution)
{
    if (!(hessian > 0))
        return SS_QP_INVALID_ARGUMENT;

    double lower = -HUGE_VAL;
    double upper = HUGE_VAL;
    if (a) {
        for (size_t i = 0; i < (size_t)a->rows; ++i) {
            const double coefficient = a->data[i];
            const double rhs = b->data[i];
            if (coefficient > 0)
                upper = fmin(upper, rhs / coefficient);
            else if (coefficient < 0)
                lower = fmax(lower, rhs / coefficient);
            else if (rhs < 0)
                return SS_QP_INFEASIBLE;
        }
    }
    if (lower > upper)
        return SS_QP_INFEASIBLE;

    double x = fmax(lower, fmin(upper, -gradient / hessian));
    if (!isfinite(x) || fabs(x) > FLT_MAX)
        return SS_QP_NUMERIC_FAILURE;

    /* Prefer a representable float inside the interval near an active bound. */
    float rounded = (float)x;
    if ((double)rounded < lower) {
        const float next = nextafterf(rounded, HUGE_VALF);
        if (next <= upper)
            rounded = next;
    } else if ((double)rounded > upper) {
        const float next = nextafterf(rounded, -HUGE_VALF);
        if (next >= lower)
            rounded = next;
    }
    x = rounded;
    return publish_solution(&x, 1, a, b, 0, solution);
}

/* Factor H/scale = L*L' in lower-triangular storage. */
static bool factor_hessian(const matrix *h, size_t n, double scale, double *lower,
                           bool optimized)
{
    for (size_t row = 0; row < n; ++row) {
        for (size_t col = 0; col <= row; ++col) {
            const double first = h->data[row * n + col] / scale;
            double value = first;
            if (!optimized || h->data[row * n + col] != h->data[col * n + row]) {
                const double second = h->data[col * n + row] / scale;
                if (fabs(first - second) > 16 * FLT_EPSILON * fmax(fabs(first), fabs(second)))
                    return false;
                value = 0.5 * first + 0.5 * second;
            }

            for (size_t k = 0; k < col; ++k)
                value -= lower[row * n + k] * lower[col * n + k];
            if (row == col) {
                if (!(value > 0) || !isfinite(value))
                    return false;
                value = sqrt(value);
            } else {
                value /= lower[col * n + col];
                if (!isfinite(value))
                    return false;
            }
            lower[row * n + col] = value;
        }
    }
    return true;
}

/* Replace values by the solution of the lower-triangular system L*x=values. */
static bool solve_forward(const double *lower, size_t n, double *values,
                          const double *inverse_diagonal)
{
    for (size_t i = 0; i < n; ++i) {
        double value = values[i];
        for (size_t j = 0; j < i; ++j)
            value -= lower[i * n + j] * values[j];
        values[i] = inverse_diagonal ? value * inverse_diagonal[i] : value / lower[i * n + i];
        if (!isfinite(values[i]))
            return false;
    }
    return true;
}

/* Replace values by the solution of L'*x=values. */
static bool solve_backward(const double *lower, size_t n, double *values)
{
    for (size_t i = n; i-- > 0;) {
        double value = values[i];
        for (size_t j = i + 1; j < n; ++j)
            value -= lower[j * n + i] * values[j];
        values[i] = value / lower[i * n + i];
        if (!isfinite(values[i]))
            return false;
    }
    return true;
}

/* Compute a Euclidean norm, using one square root if the sum stays in range. */
static double vector_norm(const double *values, size_t n, bool optimized)
{
    if (optimized) {
        double squared = 0;
        for (size_t i = 0; i < n; ++i)
            squared += values[i] * values[i];
        if (squared >= DBL_MIN && isfinite(squared))
            return sqrt(squared);
        if (squared == 0) {
            size_t i = 0;
            while (i < n && values[i] == 0)
                ++i;
            if (i == n)
                return 0;
        }
    }

    /* Preserve scaling for very large and very small entries. */
    double norm = 0;
    for (size_t i = 0; i < n; ++i)
        norm = hypot(norm, values[i]);
    return norm;
}

/* Transform A*x<=b to unit-normal constraints in the whitened coordinates. */
static SS_QP_Status prepare_rows(const matrix *a, const matrix *b, size_t n,
                                 const double *lower, const double *origin,
                                 double *rows, double *bounds,
                                 const double *inverse_diagonal, bool optimized)
{
    for (size_t i = 0; i < (size_t)a->rows; ++i) {
        double *row = rows + i * n;
        for (size_t j = 0; j < n; ++j)
            row[j] = a->data[i * n + j];
        if (!solve_forward(lower, n, row, inverse_diagonal))
            return SS_QP_NUMERIC_FAILURE;

        const double norm = vector_norm(row, n, optimized);
        if (norm == 0) {
            if (b->data[i] < 0)
                return SS_QP_INFEASIBLE;
            bounds[i] = 0;
            continue;
        }
        if (!isfinite(norm))
            return SS_QP_NUMERIC_FAILURE;

        const double reciprocal = optimized ? 1.0 / norm : 0.0;
        const bool scale_by_reciprocal = optimized && isfinite(reciprocal);
        double bound = (double)b->data[i] / norm;
        for (size_t j = 0; j < n; ++j) {
            row[j] = scale_by_reciprocal ? row[j] * reciprocal : row[j] / norm;
            bound -= row[j] * origin[j];
        }
        if (!isfinite(bound))
            return SS_QP_NUMERIC_FAILURE;
        bounds[i] = bound;
    }
    return SS_QP_OK;
}

/* Compute row products in the Cholesky coordinates. */
static double dot_product(const double *first, const double *second, size_t count)
{
    double sum = 0;
    for (size_t i = 0; i < count; ++i)
        sum += first[i] * second[i];
    return sum;
}

/* Compute an active-set direction and reuse QR columns that still apply. */
static bool active_direction(const double *rows, size_t n, const size_t *active,
                              size_t count, size_t retained, size_t next, double *orthogonal,
                              double *upper, double *direction, double *weights,
                              double tolerance, bool optimized)
{
    for (size_t i = retained; i <= count; ++i) {
        double *column = i < count ? orthogonal + i * n : direction;
        double *coefficients = i < count ? upper + i * n : weights;
        const double *row = rows + (i < count ? active[i] : next) * n;
        memcpy(column, row, n * sizeof(*column));
        for (size_t j = 0; j < i; ++j)
            coefficients[j] = 0;

        /* The second pass reduces loss of orthogonality for close normals. */
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t j = 0; j < i; ++j) {
                const double *basis = orthogonal + j * n;
                const double projection = dot_product(basis, column, n);
                coefficients[j] += projection;
                for (size_t k = 0; k < n; ++k)
                    column[k] -= projection * basis[k];
            }
        }

        if (i < count) {
            const double length = vector_norm(column, n, optimized);
            if (!(length > tolerance) || !isfinite(length))
                return false;
            coefficients[i] = length;
            for (size_t j = 0; j < n; ++j)
                column[j] /= length;
        }
    }

    /* Convert the projection to a linear combination of the active rows. */
    for (size_t i = count; i-- > 0;) {
        for (size_t j = i + 1; j < count; ++j)
            weights[i] -= upper[j * n + i] * weights[j];
        weights[i] /= upper[i * n + i];
        if (!isfinite(weights[i]))
            return false;
    }
    return true;
}

/* Identify a contradiction A_i=-A_j with b_i+b_j<0 using original coefficients. */
static bool opposite_rows_contradict(const matrix *a, const matrix *b)
{
    const size_t n = (size_t)a->cols;
    const size_t m = (size_t)a->rows;
    for (size_t i = 0; i < m; ++i) {
        for (size_t j = i + 1; j < m; ++j) {
            if (!((double)b->data[i] < -(double)b->data[j]))
                continue;
            size_t col = 0;
            while (col < n && a->data[i * n + col] == -a->data[j * n + col])
                ++col;
            if (col == n)
                return true;
        }
    }
    return false;
}

/*
 * Project the unconstrained solution with a dual active set. In whitened
 * coordinates the Hessian is the identity. A step to an unmet inequality
 * either makes it active or releases a constraint whose multiplier reaches 0.
 */
static SS_QP_Status project_feasible(const matrix *a, const matrix *b, size_t n,
                                     const double *lower, double *origin,
                                     double *reconstruction_error,
                                     const double *inverse_diagonal, bool optimized)
{
    const size_t m = (size_t)a->rows;
    if (m > SS_SIZE_MAX / sizeof(double) / n || n > SS_SIZE_MAX / sizeof(size_t))
        return SS_QP_INVALID_ARGUMENT;

    double *rows = (double *)malloc(m * n * sizeof(*rows));
    double *bounds = (double *)malloc(m * sizeof(*bounds));
    double *multipliers = (double *)malloc(n * sizeof(*multipliers));
    double *delta = (double *)calloc(n, sizeof(*delta));
    double *orthogonal = (double *)malloc(n * n * sizeof(*orthogonal));
    double *upper = (double *)malloc(n * n * sizeof(*upper));
    double *direction = (double *)malloc(n * sizeof(*direction));
    double *weights = (double *)malloc(n * sizeof(*weights));
    size_t *active = (size_t *)malloc(n * sizeof(*active));
    size_t count = 0;
    size_t retained = 0;
    size_t selected = m;
    double new_multiplier = 0;
    const double tolerance = fmax(1e-12, 64.0 * n * DBL_EPSILON);
    SS_QP_Status status = SS_QP_ALLOCATION_FAILED;
    if (!rows || !bounds || !multipliers || !delta || !orthogonal || !upper ||
        !direction || !weights || !active)
        goto cleanup;

    status = prepare_rows(a, b, n, lower, origin, rows, bounds, inverse_diagonal, optimized);
    if (status != SS_QP_OK)
        goto cleanup;
    status = SS_QP_ITERATION_LIMIT;
    for (size_t step = 0; step < 10000; ++step) {
        if (selected == m) {
            double largest = 0;
            const double norm = vector_norm(delta, n, optimized);
            if (!isfinite(norm)) {
                status = SS_QP_NUMERIC_FAILURE;
                goto cleanup;
            }
            for (size_t i = 0; i < m; ++i) {
                const double value = dot_product(rows + i * n, delta, n);
                const double violation = value - bounds[i];
                if (!isfinite(violation)) {
                    status = SS_QP_NUMERIC_FAILURE;
                    goto cleanup;
                }
                if (violation > largest &&
                    violation > tolerance * fmax(norm, fabs(bounds[i]))) {
                    selected = i;
                    largest = violation;
                }
            }
            if (selected == m) {
                /* Bound cancellation from adding the correction and undoing L'. */
                for (size_t j = n; j-- > 0;) {
                    double envelope = fabs(delta[j]) + fabs(origin[j]);
                    origin[j] += delta[j];
                    for (size_t k = j + 1; k < n; ++k)
                        envelope += fabs(lower[k * n + j]) * delta[k];
                    delta[j] = envelope / lower[j * n + j];
                    if (!isfinite(delta[j])) {
                        status = SS_QP_NUMERIC_FAILURE;
                        goto cleanup;
                    }
                    *reconstruction_error = fmax(*reconstruction_error, delta[j] * tolerance);
                }
                status = SS_QP_OK;
                goto cleanup;
            }
            new_multiplier = 0;
        }

        if (!active_direction(rows, n, active, count, retained, selected, orthogonal, upper,
                              direction, weights, tolerance, optimized))
            goto finished;

        double primal_step = HUGE_VAL;
        const double norm_squared = dot_product(direction, direction, n);
        if (count < n && norm_squared > tolerance * tolerance) {
            const double violation = dot_product(rows + selected * n, delta, n) - bounds[selected];
            primal_step = fmax(0, violation) / norm_squared;
        }

        double dual_step = HUGE_VAL;
        size_t blocked = count;
        for (size_t i = 0; i < count; ++i) {
            if (weights[i] > tolerance) {
                const double candidate = multipliers[i] / weights[i];
                if (candidate < dual_step) {
                    dual_step = candidate;
                    blocked = i;
                }
            }
        }

        const bool add_row = primal_step <= dual_step;
        const double length = add_row ? primal_step : dual_step;
        if (!isfinite(length) || length == HUGE_VAL)
            goto finished;

        for (size_t i = 0; i < count; ++i) {
            const double multiplier = multipliers[i] - length * weights[i];
            if (!isfinite(multiplier)) {
                status = SS_QP_NUMERIC_FAILURE;
                goto cleanup;
            }
            multipliers[i] = fmax(0, multiplier);
        }
        new_multiplier += length;
        if (!isfinite(new_multiplier)) {
            status = SS_QP_NUMERIC_FAILURE;
            goto cleanup;
        }

        if (add_row) {
            /* The existing basis still represents the prefix before the new row. */
            retained = optimized ? count : 0;
            multipliers[count] = new_multiplier;
            active[count++] = selected;
            selected = m;
        } else {
            /* Only columns from the removed row onward need to be rebuilt. */
            retained = optimized ? blocked : 0;
            --count;
            for (size_t i = blocked; i < count; ++i) {
                active[i] = active[i + 1];
                multipliers[i] = multipliers[i + 1];
            }
        }

        /* Rebuild the primal offset from the dual variables to avoid drift. */
        for (size_t j = 0; j < n; ++j) {
            delta[j] = selected < m ? -new_multiplier * rows[selected * n + j] : 0;
            for (size_t i = 0; i < count; ++i)
                delta[j] -= multipliers[i] * rows[active[i] * n + j];
        }
    }

finished:
    if (opposite_rows_contradict(a, b))
        status = SS_QP_INFEASIBLE;

cleanup:
    free(active);
    free(weights);
    free(direction);
    free(upper);
    free(orthogonal);
    free(delta);
    free(multipliers);
    free(bounds);
    free(rows);
    return status;
}

/* Accept an unconstrained solution only when the original inequalities hold
 * with enough margin for rounding in the row products. */
static bool unconstrained_is_feasible(const matrix *a, const matrix *b,
                                      const double *x, size_t n)
{
    const double tolerance = 4.0 * n * DBL_EPSILON;
    for (size_t i = 0; i < (size_t)a->rows; ++i) {
        const float *row = a->data + i * n;
        double sum = 0, magnitude = 0;
        for (size_t j = 0; j < n; ++j) {
            const double term = row[j] * x[j];
            sum += term;
            magnitude += fabs(term);
        }
        if (!isfinite(magnitude) || !((double)b->data[i] - sum >= tolerance * magnitude))
            return false;
    }
    return true;
}

/* Solve with the original or optimized kernels using the same QP contract. */
static SS_QP_Status solve_qp(const matrix *H, const matrix *f, const matrix *A,
                             const matrix *b, float *solution, size_t count,
                             bool optimized)
{
    if (!solution || count == 0 || !valid_matrix(H, count, count) ||
        !valid_matrix(f, count, 1) || ((A == NULL) != (b == NULL)) ||
        (A && (!valid_matrix(A, (size_t)A->rows, count) ||
               !valid_matrix(b, (size_t)A->rows, 1))))
        return SS_QP_INVALID_ARGUMENT;
    if (count == 1)
        return solve_scalar(H->data[0], f->data[0], A, b, solution);

    if (count > SS_SIZE_MAX / sizeof(double) / count)
        return SS_QP_INVALID_ARGUMENT;

    double scale = 0;
    for (size_t i = 0; i < count * count; ++i)
        scale = fmax(scale, fabs((double)H->data[i]));
    if (scale == 0)
        return SS_QP_INVALID_ARGUMENT;

    const bool fast_projection = optimized && A != NULL;
    double *lower = (double *)malloc(count * count * sizeof(*lower));
    double *x = (double *)malloc((fast_projection ? 2 : 1) * count * sizeof(*x));
    const double *inverse_diagonal = NULL;
    double reconstruction_error = 0;
    SS_QP_Status status = SS_QP_ALLOCATION_FAILED;
    if (!lower || !x)
        goto cleanup;

    status = SS_QP_INVALID_ARGUMENT;
    if (!factor_hessian(H, count, scale, lower, optimized))
        goto cleanup;

    for (size_t i = 0; i < count; ++i)
        x[i] = -(double)f->data[i] / scale;
    status = SS_QP_NUMERIC_FAILURE;
    if (!solve_forward(lower, count, x, NULL))
        goto cleanup;

    if (fast_projection) {
        double *scratch = x + count;
        memcpy(scratch, x, count * sizeof(*x));
        if (solve_backward(lower, count, scratch) &&
            unconstrained_is_feasible(A, b, scratch, count)) {
            status = publish_solution(scratch, count, A, b, 0, solution);
            if (status == SS_QP_OK)
                goto cleanup;
        }

        /* Reuse the scratch vector for the repeated triangular row solves. */
        inverse_diagonal = scratch;
        for (size_t i = 0; i < count; ++i) {
            scratch[i] = 1.0 / lower[i * count + i];
            if (!isfinite(scratch[i])) {
                inverse_diagonal = NULL;
                break;
            }
        }
    }

    if (A) {
        status = project_feasible(A, b, count, lower, x, &reconstruction_error,
                                  inverse_diagonal, optimized);
        if (status != SS_QP_OK)
            goto cleanup;
    }

    status = SS_QP_NUMERIC_FAILURE;
    if (solve_backward(lower, count, x))
        status = publish_solution(x, count, A, b, reconstruction_error, solution);

cleanup:
    free(x);
    free(lower);
    return status;
}

/* Original QP entry point and numerical path. */
SS_QP_Status SS_QP_Solve(const matrix *H, const matrix *f, const matrix *A,
                         const matrix *b, float *solution, size_t count)
{
    return solve_qp(H, f, A, b, solution, count, false);
}

/* Evaluate the controller's gradient or constraint bounds for this state. */
static bool update_state_map(const matrix *map, const matrix *offset,
                             const float *x, matrix *out, bool write)
{
    const size_t n = (size_t)map->cols;
    for (size_t i = 0; i < (size_t)map->rows; ++i) {
        const float *row = map->data + i * n;
        double value = 0;
        for (size_t j = 0; j < n; ++j)
            value += (double)row[j] * x[j];
        if (offset)
            value = offset->data[i] - value;
        if (!isfinite(value) || fabs(value) > FLT_MAX)
            return false;
        if (write)
            out->data[i] = (float)value;
    }
    return true;
}

#ifdef __cplusplus
extern "C" {
#endif

/* Same arguments and status codes as CSMPC_Solve, with faster QP kernels. */
SS_QP_Status CSMPC_Solve_OPT(CSMPC *controller, const float *x, size_t x_count,
                              float *U, size_t u_count)
{
    if (!controller || !x || !U || controller->n < 1 || x_count != (size_t)controller->n ||
        !valid_shape(controller->MH, u_count, u_count) ||
        !valid_shape(controller->Mf, u_count, 1) ||
        !valid_shape(controller->gradient_map, u_count, x_count))
        return SS_QP_INVALID_ARGUMENT;

    const matrix *bounds = controller->constraint_state_map;
    if (bounds) {
        const size_t rows = (size_t)bounds->rows;
        if (!valid_shape(bounds, rows, x_count) || !valid_shape(controller->ht, rows, 1) ||
            !valid_shape(controller->MA, rows, u_count) || !valid_shape(controller->Mb, rows, 1))
            return SS_QP_INVALID_ARGUMENT;
    } else if (controller->MA || controller->Mb) {
        return SS_QP_INVALID_ARGUMENT;
    }

    for (size_t i = 0; i < x_count; ++i)
        if (!isfinite(x[i]))
            return SS_QP_INVALID_ARGUMENT;

    /* Check both maps before publishing either one. */
    if (!update_state_map(controller->gradient_map, NULL, x, controller->Mf, false) ||
        (bounds && !update_state_map(bounds, controller->ht, x, controller->Mb, false)))
        return SS_QP_NUMERIC_FAILURE;

    update_state_map(controller->gradient_map, NULL, x, controller->Mf, true);
    if (bounds)
        update_state_map(bounds, controller->ht, x, controller->Mb, true);

    const SS_QP_Status status = solve_qp(controller->MH, controller->Mf, controller->MA,
                                        controller->Mb, U, u_count, true);
    /* Retry with the original arithmetic if the optimized iteration stalls. */
    if (status == SS_QP_NUMERIC_FAILURE || status == SS_QP_ITERATION_LIMIT)
        return SS_QP_Solve(controller->MH, controller->Mf, controller->MA,
                           controller->Mb, U, u_count);
    return status;
}

#ifdef __cplusplus
}
#endif
