#include "NL_optimizer.h"
#include "SS_Port.h"
#include <math.h>

static const NL_Optimizer empty_optimizer = {
    0, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL
};

/* Allocate one contiguous block for the bounds and three search points. */
bool NL_Optimizer_Init(NL_Optimizer *opt, size_t block_size, size_t blocks,
                       const float *lower, const float *upper,
                       size_t max_evaluations, float tolerance)
{
    if (!opt)
        return false;
    *opt = empty_optimizer;
    if (!lower || !upper || !block_size || !blocks || !max_evaluations ||
        !(tolerance > 0 && tolerance <= 1) ||
        blocks > SS_SIZE_MAX / sizeof(float) / 5 / block_size)
        return false;

    for (size_t i = 0; i < block_size; ++i)
        if (!isfinite(lower[i]) || !isfinite(upper[i]) || lower[i] > upper[i])
            return false;

    const size_t count = block_size * blocks;
    float *storage = (float *)malloc(5 * count * sizeof(float));
    if (!storage)
        return false;
    opt->count = count;
    opt->max_evaluations = max_evaluations;
    opt->tolerance = tolerance;
    opt->lower = storage;
    opt->upper = storage + count;
    opt->point = storage + 2 * count;
    opt->base = storage + 3 * count;
    opt->trial = storage + 4 * count;
    for (size_t i = 0; i < count; i += block_size) {
        memcpy(opt->lower + i, lower, block_size * sizeof(float));
        memcpy(opt->upper + i, upper, block_size * sizeof(float));
    }
    return true;
}

/* Check the evaluation budget before calling the objective. A domain
 * rejection (+infinity) is a valid search result and can be skipped. */
static NL_Status evaluate(NL_Optimizer *opt, NL_Objective objective, void *context,
                          const float *point, double *value)
{
    if (opt->evaluations >= opt->max_evaluations)
        return NL_EVALUATION_LIMIT;
    ++opt->evaluations;
    *value = objective(point, opt->count, context);
    if (isnan(*value) || *value == -INFINITY)
        return NL_NUMERIC_FAILURE;
    return NL_OK;
}

/* Clip in double precision before narrowing a proposed coordinate. */
static float project(double value, float lower, float upper)
{
    if (value <= lower)
        return lower;
    if (value >= upper)
        return upper;
    return (float)value;
}

/* Poll both directions of each coordinate, keeping improvements as we go. */
static NL_Status explore(NL_Optimizer *opt, NL_Objective objective, void *context,
                         double fraction, double *best, bool *tried)
{
    *tried = false;
    for (size_t i = 0; i < opt->count; ++i) {
        const float lo = opt->lower[i], hi = opt->upper[i];
        const float original = opt->point[i];
        const double step = fraction * ((double)hi - lo);
        float chosen = original;
        for (int sign = -1; sign <= 1; sign += 2) {
            const float candidate = project(original + sign * step, lo, hi);
            if (candidate == original)
                continue;
            *tried = true;
            opt->point[i] = candidate;
            double value;
            const NL_Status status = evaluate(opt, objective, context, opt->point, &value);
            if (status != NL_OK)
                return status;
            if (value < *best) {
                chosen = candidate;
                *best = value;
            }
        }
        opt->point[i] = chosen;
    }
    return NL_OK;
}

/* Bounded Hooke-Jeeves pattern search. A successful sweep suggests a joint
 * move along the displacement. Shrink the mesh after unsuccessful sweeps. */
NL_Status NL_Optimize(NL_Optimizer *opt, NL_Objective objective, void *context,
                      const float *initial, float *solution, size_t count)
{
    if (!opt || !opt->point || !objective || !solution || count != opt->count)
        return NL_INVALID_ARGUMENT;
    opt->evaluations = 0;
    for (size_t i = 0; i < count; ++i) {
        const float lo = opt->lower[i], hi = opt->upper[i];
        const float value = initial ? initial[i] : (float)(0.5 * lo + 0.5 * hi);
        if (!isfinite(value) || value < lo || value > hi)
            return NL_INVALID_ARGUMENT;
        opt->point[i] = value;
    }

    double best;
    NL_Status status = evaluate(opt, objective, context, opt->point, &best);
    if (status != NL_OK)
        return status;

    double fraction = 0.5;
    for (;;) {
        const double previous = best;
        memcpy(opt->base, opt->point, count * sizeof(float));
        bool tried;
        status = explore(opt, objective, context, fraction, &best, &tried);
        if (status != NL_OK)
            return status;
        if (best == previous) {
            if (!tried || fraction <= opt->tolerance)
                break;
            fraction *= 0.5;
            continue;
        }

        bool moved = false;
        for (size_t i = 0; i < count; ++i) {
            const double extrapolated = 2.0 * opt->point[i] - opt->base[i];
            opt->trial[i] = project(extrapolated, opt->lower[i], opt->upper[i]);
            if (opt->trial[i] != opt->point[i])
                moved = true;
        }
        if (moved) {
            double value;
            status = evaluate(opt, objective, context, opt->trial, &value);
            if (status != NL_OK)
                return status;
            if (value < best) {
                best = value;
                memcpy(opt->point, opt->trial, count * sizeof(float));
            }
        }
    }

    if (!isfinite(best))
        return NL_NO_FEASIBLE_POINT;
    opt->cost = best;
    memcpy(solution, opt->point, count * sizeof(float));
    return NL_OK;
}

/* Release the single allocation, including after a failed initialization. */
void NL_Optimizer_Free(NL_Optimizer *opt)
{
    if (opt) {
        free(opt->lower);
        *opt = empty_optimizer;
    }
}
