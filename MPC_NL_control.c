#include "MPC_NL_control.h"
#include "SS_Port.h"
#include <math.h>

/* Callbacks and parameters belong to this solve only. */
typedef struct {
    size_t n;
    MPC_NL_Predict predict;
    MPC_NL_Cost cost;
    void *context;
} Model;

/* Check dimensions before forming plan or state buffer sizes. */
static bool valid_dimensions(size_t n, size_t p, size_t Np, size_t Nu)
{
    return n && p && Nu && Nu <= Np &&
           Nu <= SS_SIZE_MAX / sizeof(float) / p &&
           Np <= SS_SIZE_MAX / sizeof(float) / n;
}

/* Check caller inputs and all entries written by the predictor. */
static bool finite_vector(const float *data, size_t count)
{
    if (!data || count > SS_SIZE_MAX / sizeof(float))
        return false;
    for (size_t i = 0; i < count; ++i)
        if (!isfinite(data[i]))
            return false;
    return true;
}

/* Extend a prefix by one sample. Distinguish a rejected transition
 * (+infinity) from invalid model arithmetic or an overflowing sum (NaN). */
static double advance(const Model *model, const float *x, const float *u,
                      size_t step, float *next, double total)
{
    for (size_t i = 0; i < model->n; ++i)
        next[i] = NAN;
    if (!model->predict(x, u, step, next, model->context))
        return INFINITY;
    if (!finite_vector(next, model->n))
        return NAN;

    const double stage = model->cost(x, u, next, step, model->context);
    if (stage == INFINITY)
        return INFINITY;
    const double sum = total + stage;
    return isfinite(sum) ? sum : NAN;
}

static const FSMPC_NL empty_finite = {0, 0, 0, 0, 0, 0, NULL, NULL};

/* Save one state per tree level and a spare row for held-input predictions. */
bool FSMPC_Init_NL(FSMPC_NL *ctrl, size_t n, size_t p, size_t Np, size_t Nu,
                   size_t max_sequences)
{
    if (!ctrl)
        return false;
    *ctrl = empty_finite;
    if (!valid_dimensions(n, p, Np, Nu) || !max_sequences ||
        Nu > SS_SIZE_MAX / sizeof(double))
        return false;

    const size_t rows = Nu + (Nu < Np);
    ctrl->states = (float *)malloc(rows * n * sizeof(float));
    ctrl->prefix_cost = (double *)malloc(Nu * sizeof(double));
    if (!ctrl->states || !ctrl->prefix_cost) {
        FSMPC_Free_NL(ctrl);
        return false;
    }
    ctrl->n = n;
    ctrl->p = p;
    ctrl->Np = Np;
    ctrl->Nu = Nu;
    ctrl->max_sequences = max_sequences;
    return true;
}

/* Backtrack over the tree of input vectors. Cache the state and cost of
 * each prefix, pruning rejected transitions. Later costs may be negative. */
NL_Status FSMPC_Solve_NL(FSMPC_NL *ctrl, const float *x, size_t x_count,
                         MPC_NL_Predict predict, MPC_NL_Cost cost, void *context,
                         const float *Uset, size_t uset_count, float *U, size_t u_count)
{
    if (!ctrl || !ctrl->states || !predict || !cost || !U || !Uset ||
        x_count != ctrl->n || u_count != ctrl->Nu * ctrl->p ||
        !uset_count || uset_count % ctrl->p != 0 || !finite_vector(x, x_count))
        return NL_INVALID_ARGUMENT;

    const size_t choices = uset_count / ctrl->p;
    size_t sequences = 1;
    for (size_t k = 0; choices > 1 && k < ctrl->Nu; ++k) {
        if (sequences > ctrl->max_sequences / choices)
            return NL_EVALUATION_LIMIT;
        sequences *= choices;
    }
    if (!finite_vector(Uset, uset_count))
        return NL_INVALID_ARGUMENT;

    const Model model = {ctrl->n, predict, cost, context};
    size_t depth = 0, row = 0, prefix = 0;
    size_t best_sequence = 0;
    double best = INFINITY;
    ctrl->prefix_cost[0] = 0;
    for (;;) {
        if (row == choices) {
            if (depth == 0)
                break;
            /* Recover the parent choice and continue with its next sibling. */
            --depth;
            row = prefix % choices + 1;
            prefix /= choices;
            continue;
        }

        const size_t candidate = row++;
        const float *u = Uset + candidate * ctrl->p;
        float *child_state = ctrl->states + depth * ctrl->n;
        const float *state = depth ? child_state - ctrl->n : x;
        double total = advance(&model, state, u, depth, child_state,
                               ctrl->prefix_cost[depth]);
        if (isnan(total))
            return NL_NUMERIC_FAILURE;
        if (total == INFINITY)
            continue;

        /* The sequence count check also bounds the base-choices encoding. */
        const size_t child = prefix * choices + candidate;
        if (depth + 1 < ctrl->Nu) {
            ++depth;
            prefix = child;
            row = 0;
            ctrl->prefix_cost[depth] = total;
            continue;
        }

        /* At a leaf, hold its input and alternate the last two state rows. */
        state = child_state;
        for (size_t step = ctrl->Nu; step < ctrl->Np; ++step) {
            float *next = state == child_state ? child_state + ctrl->n : child_state;
            total = advance(&model, state, u, step, next, total);
            if (isnan(total))
                return NL_NUMERIC_FAILURE;
            if (total == INFINITY)
                break;
            state = next;
        }
        if (total < best) {
            best = total;
            best_sequence = child;
        }
    }

    if (best == INFINITY)
        return NL_NO_FEASIBLE_POINT;
    for (size_t k = ctrl->Nu; k > 0; --k) {
        const float *u = Uset + (best_sequence % choices) * ctrl->p;
        memcpy(U + (k - 1) * ctrl->p, u, ctrl->p * sizeof(float));
        best_sequence /= choices;
    }
    ctrl->cost = best;
    return NL_OK;
}

/* Release the finite search path and costs. */
void FSMPC_Free_NL(FSMPC_NL *ctrl)
{
    if (ctrl) {
        free(ctrl->states);
        free(ctrl->prefix_cost);
        *ctrl = empty_finite;
    }
}

/* The optimizer varies a plan while the initial state and model stay fixed. */
typedef struct {
    const CSMPC_NL *ctrl;
    const float *initial_state;
    Model model;
} Rollout;

/* Simulate the entire horizon, holding the last input after Nu moves. */
static double rollout_cost(const float *plan, size_t count, void *context)
{
    const Rollout *rollout = (const Rollout *)context;
    const CSMPC_NL *ctrl = rollout->ctrl;
    const float *state = rollout->initial_state;
    const float *u = plan;
    double total = 0;
    for (size_t step = 0; step < ctrl->Np; ++step) {
        float *next = ctrl->states + (step % 2) * ctrl->n;
        total = advance(&rollout->model, state, u, step, next, total);
        if (!isfinite(total))
            break;
        state = next;
        if (u + ctrl->p < plan + count)
            u += ctrl->p;
    }
    return total;
}

static const CSMPC_NL empty_continuous = {
    0, 0, 0, 0, {0, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL}, NULL
};

/* Allocate two alternating prediction buffers and bounded search storage. */
bool CSMPC_Init_NL(CSMPC_NL *ctrl, size_t n, size_t p, size_t Np, size_t Nu,
                   const float *lower, const float *upper,
                   size_t max_evaluations, float tolerance)
{
    if (!ctrl)
        return false;
    *ctrl = empty_continuous;
    if (!valid_dimensions(n, p, Np, Nu) || n > SS_SIZE_MAX / sizeof(float) / 2 ||
        !NL_Optimizer_Init(&ctrl->optimizer, p, Nu, lower, upper, max_evaluations, tolerance))
        return false;
    ctrl->states = (float *)malloc(2 * n * sizeof(float));
    if (!ctrl->states) {
        NL_Optimizer_Free(&ctrl->optimizer);
        return false;
    }
    ctrl->n = n;
    ctrl->p = p;
    ctrl->Np = Np;
    ctrl->Nu = Nu;
    return true;
}

/* Optimize the control sequence for the current measured state. */
NL_Status CSMPC_Solve_NL(CSMPC_NL *ctrl, const float *x, size_t x_count,
                         MPC_NL_Predict predict, MPC_NL_Cost cost, void *context,
                         const float *initial, float *U, size_t u_count)
{
    if (!ctrl || !ctrl->states || !predict || !cost || !U ||
        x_count != ctrl->n || u_count != ctrl->Nu * ctrl->p || !finite_vector(x, x_count))
        return NL_INVALID_ARGUMENT;

    Rollout rollout = {ctrl, x, {ctrl->n, predict, cost, context}};
    return NL_Optimize(&ctrl->optimizer, rollout_cost, &rollout, initial, U, u_count);
}

/* Release the optimizer and prediction buffers. */
void CSMPC_Free_NL(CSMPC_NL *ctrl)
{
    if (ctrl) {
        NL_Optimizer_Free(&ctrl->optimizer);
        free(ctrl->states);
        *ctrl = empty_continuous;
    }
}
