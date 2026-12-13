#include "SS_Model_Control.h"
#include "SS_Port.h"

#include <float.h>
#include <math.h>

static const CSMPC empty_controller = {
    0, 0, 0, 0, 0,
    NULL, NULL, NULL, NULL, NULL, NULL, NULL,
    NULL, NULL, NULL, NULL, NULL, NULL
};

// Check an extent before forming a horizon dimension.
static bool checked_extent(int a, int b, int *extent)
{
    if (a <= 0 || b <= 0 || a > SS_INT_MAX / b)
        return false;
    *extent = a * b;
    return true;
}

// Check a matrix's shape and entries before using it to construct the QP.
static bool finite_matrix(const matrix *m, int rows, int cols)
{
    int count;
    if (!m || !m->data || m->rows != rows || m->cols != cols ||
        !checked_extent(rows, cols, &count) || (size_t)count > SS_SIZE_MAX / sizeof(float))
        return false;
    for (int i = 0; i < count; ++i)
        if (!isfinite(m->data[i]))
            return false;
    return true;
}

// Check a finite square weight for symmetry.
static bool symmetric_weight(const matrix *weight, int order)
{
    if (!finite_matrix(weight, order, order))
        return false;
    for (int i = 0; i < order; ++i)
        for (int j = i + 1; j < order; ++j)
            if (weight->data[i * order + j] != weight->data[j * order + i])
                return false;
    return true;
}

// Check a computed coefficient before storing it as a float.
static bool representable(double value)
{
    return isfinite(value) && fabs(value) <= FLT_MAX;
}

// Store a coefficient without narrowing out of range.
static bool store_coefficient(float *out, double value)
{
    if (!representable(value))
        return false;
    *out = (float)value;
    return true;
}

// Copy a small matrix onto the diagonal of an already zero-filled matrix.
static void repeat_diagonal(matrix *out, const matrix *block, int repeats)
{
    for (int step = 0; step < repeats; ++step)
        for (int row = 0; row < block->rows; ++row) {
            float *dst = out->data + (step * block->rows + row) * out->cols +
                         step * block->cols;
            memcpy(dst, block->data + row * block->cols,
                   (size_t)block->cols * sizeof(*dst));
        }
}

// Write successive powers A^i*initial into the leading columns of each block.
static bool fill_prediction_column(matrix *out, const matrix *A,
                                   const matrix *initial, int horizon)
{
    const int n = A->rows;
    const int width = initial->cols;
    for (int row = 0; row < n; ++row)
        memcpy(out->data + row * out->cols, initial->data + row * width,
               (size_t)width * sizeof(float));
    for (int step = 1; step < horizon; ++step)
        for (int row = 0; row < n; ++row)
            for (int col = 0; col < width; ++col) {
                double value = 0;
                for (int k = 0; k < n; ++k)
                    value += (double)A->data[row * n + k] *
                             out->data[((step - 1) * n + k) * out->cols + col];
                if (!store_coefficient(out->data + (step * n + row) * out->cols + col,
                                       value))
                    return false;
            }
    return true;
}

// Build the state powers and the lower block-Toeplitz input prediction matrix.
static bool fill_prediction(CSMPC *controller, const SS_Model *model)
{
    matrix *inputs = controller->phiu;
    const int n = controller->n, p = controller->p;
    if (!fill_prediction_column(controller->phix, model->A, model->A, controller->Np) ||
        !fill_prediction_column(inputs, model->A, model->B, controller->Np))
        return false;

    for (int step = 1; step < controller->Np; ++step)
        for (int move = 1; move <= step && move < controller->Nu; ++move)
            for (int row = 0; row < n; ++row)
                memcpy(inputs->data + (step * n + row) * inputs->cols + move * p,
                       inputs->data + ((step - move) * n + row) * inputs->cols,
                       (size_t)p * sizeof(float));
    return true;
}

// Condense the state and input costs into MH and the gradient's state map.
static bool fill_cost(CSMPC *controller, const matrix *Q)
{
    const matrix *inputs = controller->phiu, *states = controller->phix;
    const int n = controller->n, rows = inputs->rows, moves = inputs->cols;
    const size_t entries = (size_t)rows * moves;
    if (entries > SS_SIZE_MAX / sizeof(double))
        return false;
    double *weighted = (double *)malloc(entries * sizeof(*weighted));
    if (!weighted)
        return false;

    // Compute Qt*phiu using the repeated Q blocks instead of dense Qt.
    for (int step = 0; step < controller->Np; ++step)
        for (int row = 0; row < n; ++row)
            for (int col = 0; col < moves; ++col) {
                double value = 0;
                for (int k = 0; k < n; ++k)
                    value += (double)Q->data[row * n + k] *
                             inputs->data[(step * n + k) * moves + col];
                weighted[(step * n + row) * moves + col] = value;
            }

    bool ok = false;
    for (int row = 0; row < moves; ++row) {
        for (int col = row; col < moves; ++col) {
            double value = controller->Rt->data[row * moves + col];
            for (int k = 0; k < rows; ++k)
                value += inputs->data[k * moves + row] * weighted[k * moves + col];
            if (!store_coefficient(controller->MH->data + row * moves + col, 2 * value))
                goto done;
            controller->MH->data[col * moves + row] =
                controller->MH->data[row * moves + col];
        }
        for (int col = 0; col < n; ++col) {
            double value = 0;
            for (int k = 0; k < rows; ++k)
                value += weighted[k * moves + row] * states->data[k * n + col];
            if (!store_coefficient(controller->gradient_map->data + row * n + col, 2 * value))
                goto done;
        }
    }
    ok = true;

done:
    free(weighted);
    return ok;
}

// Build MA and the constraint state map using the repeated Hx blocks.
static bool fill_constraints(CSMPC *controller, const matrix *Hx, const matrix *h)
{
    const int n = controller->n, l = controller->lcon, moves = controller->phiu->cols;
    for (int step = 0; step < controller->Np; ++step)
        for (int row = 0; row < l; ++row) {
            const int constraint = step * l + row;
            const float *weight = Hx->data + row * n;
            controller->ht->data[constraint] = h->data[row];
            controller->Mb->data[constraint] = h->data[row];
            for (int col = 0; col < moves; ++col) {
                double value = controller->Htu->data[constraint * moves + col];
                for (int k = 0; k < n; ++k)
                    value += (double)weight[k] *
                             controller->phiu->data[(step * n + k) * moves + col];
                if (!store_coefficient(controller->MA->data + constraint * moves + col, value))
                    return false;
            }
            for (int col = 0; col < n; ++col) {
                double value = 0;
                for (int k = 0; k < n; ++k)
                    value += (double)weight[k] *
                             controller->phix->data[(step * n + k) * n + col];
                if (!store_coefficient(controller->constraint_state_map->data +
                                       constraint * n + col, value))
                    return false;
            }
        }
    return true;
}

// Allocate the controller's owned matrices for the checked horizon dimensions.
static bool allocate_matrices(CSMPC *controller, int states, int moves, int constraints)
{
    const int n = controller->n;
    return (controller->Qt = newZeros(states, states)) &&
           (controller->Rt = newZeros(moves, moves)) &&
           (controller->phix = newMatrix(states, n)) &&
           (controller->phiu = newZeros(states, moves)) &&
           (controller->MH = newMatrix(moves, moves)) &&
           (controller->Mf = newZeros(moves, 1)) &&
           (controller->gradient_map = newMatrix(moves, n)) &&
           (constraints == 0 ||
            ((controller->Htx = newZeros(constraints, states)) &&
             (controller->Htu = newZeros(constraints, moves)) &&
             (controller->ht = newMatrix(constraints, 1)) &&
             (controller->MA = newMatrix(constraints, moves)) &&
             (controller->Mb = newMatrix(constraints, 1)) &&
             (controller->constraint_state_map = newMatrix(constraints, n))));
}

// Release every owned matrix, including a partially initialized controller.
void CSMPC_Free(CSMPC *controller)
{
    if (!controller)
        return;
    deleteMatrix(controller->Qt);
    deleteMatrix(controller->Rt);
    deleteMatrix(controller->phix);
    deleteMatrix(controller->phiu);
    deleteMatrix(controller->Htx);
    deleteMatrix(controller->Htu);
    deleteMatrix(controller->ht);
    deleteMatrix(controller->MH);
    deleteMatrix(controller->Mf);
    deleteMatrix(controller->MA);
    deleteMatrix(controller->Mb);
    deleteMatrix(controller->gradient_map);
    deleteMatrix(controller->constraint_state_map);
    *controller = empty_controller;
}

// Validate the design data and construct the controller's constant matrices.
bool CSMPC_Init(CSMPC *controller, const SS_Model *model, int Np, int Nu,
                 const matrix *Q, const matrix *R, const matrix *Hx,
                 const matrix *Hu, const matrix *h)
{
    if (!controller)
        return false;
    *controller = empty_controller;
    if (!Is_Valid_SS_Model(model) || Nu > Np)
        return false;

    const int n = model->n, p = model->p;
    int states, moves, constraints = 0;
    if (!checked_extent(n, Np, &states) || !checked_extent(p, Nu, &moves) ||
        !finite_matrix(model->A, n, n) || !finite_matrix(model->B, n, p) ||
        !symmetric_weight(Q, n) || !symmetric_weight(R, p))
        return false;

    int lcon = 0;
    if (Hx || Hu || h) {
        if (!Hx || !checked_extent(Hx->rows, Np, &constraints))
            return false;
        lcon = Hx->rows;
        if (!finite_matrix(Hx, lcon, n) || !finite_matrix(Hu, lcon, p) ||
            !finite_matrix(h, lcon, 1))
            return false;
    }

    controller->n = n;
    controller->p = p;
    controller->Np = Np;
    controller->Nu = Nu;
    controller->lcon = lcon;
    if (!allocate_matrices(controller, states, moves, constraints) ||
        !fill_prediction(controller, model)) {
        CSMPC_Free(controller);
        return false;
    }

    repeat_diagonal(controller->Qt, Q, Np);
    repeat_diagonal(controller->Rt, R, Nu);
    if (!fill_cost(controller, Q)) {
        CSMPC_Free(controller);
        return false;
    }

    if (lcon > 0) {
        repeat_diagonal(controller->Htx, Hx, Np);
        repeat_diagonal(controller->Htu, Hu, Nu);
        if (!fill_constraints(controller, Hx, h)) {
            CSMPC_Free(controller);
            return false;
        }
    }
    return true;
}

// Evaluate and check the state-dependent gradient or bounds before casting.
static bool evaluate_state_map(const matrix *map, const matrix *offset,
                               const float *x, matrix *out, bool write)
{
    for (int row = 0; row < map->rows; ++row) {
        double value = 0;
        for (int col = 0; col < map->cols; ++col)
            value += (double)map->data[(size_t)row * map->cols + col] * x[col];
        if (offset)
            value = offset->data[row] - value;
        if (!representable(value))
            return false;
        if (write)
            out->data[row] = (float)value;
    }
    return true;
}

// Check a condensed matrix's storage without reading coefficients.
static bool has_qp_shape(const matrix *m, size_t rows, size_t cols)
{
    return m && m->data && m->rows > 0 && m->cols > 0 &&
           (size_t)m->rows == rows && (size_t)m->cols == cols &&
           rows <= SS_SIZE_MAX / sizeof(float) / cols;
}

// Validate the maps and output matrices before an optimized update.
static bool has_qp_storage(const CSMPC *controller, size_t x_count, size_t u_count)
{
    if (controller->n < 1 || !has_qp_shape(controller->MH, u_count, u_count) ||
        !has_qp_shape(controller->Mf, u_count, 1) ||
        !has_qp_shape(controller->gradient_map, u_count, x_count))
        return false;

    const matrix *bounds = controller->constraint_state_map;
    if (!bounds)
        return !controller->MA && !controller->Mb;

    const size_t rows = (size_t)bounds->rows;
    return has_qp_shape(bounds, rows, x_count) && has_qp_shape(controller->ht, rows, 1) &&
           has_qp_shape(controller->MA, rows, u_count) && has_qp_shape(controller->Mb, rows, 1);
}

// Update the state-dependent QP data and dispatch to the selected solver.
static SS_QP_Status solve_controller(CSMPC *controller, const float *x, size_t x_count,
                                    float *U, size_t u_count, bool optimized)
{
    if (!controller || !controller->MH || !controller->Mf || !controller->gradient_map ||
        !x || !U || x_count != (size_t)controller->n ||
        u_count != (size_t)controller->MH->rows)
        return SS_QP_INVALID_ARGUMENT;
    if (optimized && !has_qp_storage(controller, x_count, u_count))
        return SS_QP_INVALID_ARGUMENT;
    for (size_t i = 0; i < x_count; ++i)
        if (!isfinite(x[i]))
            return SS_QP_INVALID_ARGUMENT;

    const matrix *bounds = controller->constraint_state_map;
    if (!evaluate_state_map(controller->gradient_map, NULL, x, controller->Mf, false) ||
        (bounds && !evaluate_state_map(bounds, controller->ht, x, controller->Mb, false)))
        return SS_QP_NUMERIC_FAILURE;

    evaluate_state_map(controller->gradient_map, NULL, x, controller->Mf, true);
    if (bounds)
        evaluate_state_map(bounds, controller->ht, x, controller->Mb, true);
    if (optimized)
        return SS_QP_Solve_OPT(controller->MH, controller->Mf, controller->MA, controller->Mb,
                               U, u_count);
    return SS_QP_Solve(controller->MH, controller->Mf, controller->MA, controller->Mb, U, u_count);
}

// Solve the condensed QP with the original solver.
SS_QP_Status CSMPC_Solve(CSMPC *controller, const float *x, size_t x_count,
                          float *U, size_t u_count)
{
    return solve_controller(controller, x, x_count, U, u_count, false);
}

// Solve the condensed QP with the optimized solver.
SS_QP_Status CSMPC_Solve_OPT(CSMPC *controller, const float *x, size_t x_count,
                              float *U, size_t u_count)
{
    return solve_controller(controller, x, x_count, U, u_count, true);
}
