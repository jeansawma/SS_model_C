// Run the separate controller regression with make test-control or test-control-cpp.
#include "SS_Model_Control.h"
#include "MPC_NL_control.h"
#include <math.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" void exit(int status) noexcept;
#else
void exit(int status);
#endif

static void check(bool condition, const char *label)
{
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", label);
        exit(1);
    }
}

static void check_near(double actual, double expected, double tolerance, const char *label)
{
    if (!(fabs(actual - expected) <= tolerance)) {
        fprintf(stderr, "FAIL: %s, got %.12g, expected %.12g\n", label, actual, expected);
        exit(1);
    }
}

// Verify shape and row-major coefficients, including relatively small entries.
static void check_matrix(const matrix *actual, int rows, int cols,
                         const double *expected, const char *label)
{
    check(actual && actual->data && actual->rows == rows && actual->cols == cols, label);
    for (int i = 0; i < rows * cols; ++i)
        check_near(actual->data[i], expected[i], 7e-7 * fabs(expected[i]) + 1e-12, label);
}

// Construct the continuous two-capacitor circuit from MPCCSMPC.m.
static void init_rcrc_model(SS_Model *model)
{
    const double R1 = 100, R2 = 5000, C1 = 47e-6, C2 = 2.2e-6;
    check(Try_Init_SS_Model(model, 2, 1, 2), "initialize RCRC plant");
    model->A->data[0] = (float)(-1 / (R2 * C2));
    model->A->data[1] = (float)(1 / (R2 * C2));
    model->A->data[2] = (float)(1 / (R2 * C1));
    model->A->data[3] = (float)(-1 / (R1 * C1) - 1 / (R2 * C1));
    model->B->data[1] = (float)(1 / (R1 * C1));
    model->C->data[0] = model->C->data[3] = 1;
}

// Augment the sampled state with the constant output-voltage reference.
static void init_rcrc_prediction(const SS_Model *sampled, SS_Model *prediction)
{
    check(Try_Init_SS_Model(prediction, 3, 1, 3), "initialize augmented prediction model");
    for (int row = 0; row < 2; ++row) {
        for (int col = 0; col < 2; ++col)
            prediction->A->data[row * 3 + col] = sampled->A->data[row * 2 + col];
        prediction->B->data[row] = sampled->B->data[row];
    }
    prediction->A->data[8] = 1;
    for (int i = 0; i < 3; ++i)
        prediction->C->data[i * 3 + i] = 1;
}

// Reduce the one-move RCRC problem to an independently computed interval minimum.
static double rcrc_reference_command(const float *state, const double *Ad, const double *Bd)
{
    const double vout = Ad[0] * state[0] + Ad[1] * state[1];
    const double v1 = Ad[2] * state[0] + Ad[3] * state[1];
    const double unconstrained = -20 * Bd[0] * (vout - state[2]) /
                                 (20 * Bd[0] * Bd[0] + 2 * (0.01 / 30));
    const double lower = fmax(0, fmax(-vout / Bd[0], (-15 - v1) / Bd[1]));
    const double upper = fmin(30, fmin((30 - vout) / Bd[0], (15 - v1) / Bd[1]));
    check(lower <= upper, "RCRC reference problem remains feasible");
    return fmin(upper, fmax(lower, unconstrained));
}

// Verify the matrices and run the MATLAB example's multirate feedback loop.
static void test_rcrc(void)
{
    enum { samples = 40, fine_per_sample = 1000, fine_steps = samples * fine_per_sample - 1 };
    const double Ts = 0.001, Tc = 0.000001;
    // Independent double-precision expm results for the block matrix [Ai Bi; 0 0].
    const double Ad[] = {0.9132701407751856, 0.07799321765102876,
                         0.003650746358133261, 0.8050752941614181};
    const double Bd[] = {0.008736641573785538, 0.1912739594804486};
    const double Ad_fine[] = {0.999909095234595, 0.00009089509521775629,
                              0.000004254664031469442, 0.9997830024642078};
    const double Bd_fine[] = {0.000000009670187261448482, 0.0002127428717607336};

    static SS_Model continuous, sampled, plant, prediction;
    init_rcrc_model(&continuous);
    check(SS_Discretize_ZOH(&continuous, Ts, &sampled), "RCRC sample-rate ZOH");
    check(SS_Discretize_ZOH(&continuous, Tc, &plant), "RCRC fine-step ZOH");
    check_matrix(sampled.A, 2, 2, Ad, "RCRC sampled Ad");
    check_matrix(sampled.B, 2, 1, Bd, "RCRC sampled Bd");
    check_matrix(plant.A, 2, 2, Ad_fine, "RCRC fine-step Ad");
    check_matrix(plant.B, 2, 1, Bd_fine, "RCRC fine-step Bd");
    init_rcrc_prediction(&sampled, &prediction);

    float Q_data[] = {10, 0, -10, 0, 0, 0, -10, 0, 10};
    float R_data[] = {0.01f / 30};
    float Hx_data[] = {1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0,
                       0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0};
    float Hu_data[] = {0, 0, 0, 0, 0, 0, 1, -1};
    float h_data[] = {30, 0, 15, 15, 30, 0, 30, 0};
    const matrix Q = {3, 3, Q_data}, R = {1, 1, R_data};
    const matrix Hx = {8, 3, Hx_data}, Hu = {8, 1, Hu_data}, h = {8, 1, h_data};
    static CSMPC controller;
    check(CSMPC_Init(&controller, &prediction, 1, 1, &Q, &R, &Hx, &Hu, &h),
          "build the RCRC controller");

    const double Qt[] = {10, 0, -10, 0, 0, 0, -10, 0, 10};
    const double Rt[] = {0.01 / 30};
    const double phix[] = {Ad[0], Ad[1], 0, Ad[2], Ad[3], 0, 0, 0, 1};
    const double phiu[] = {Bd[0], Bd[1], 0};
    const double Htx[] = {1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0,
                          0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0};
    const double Htu[] = {0, 0, 0, 0, 0, 0, 1, -1};
    const double ht[] = {30, 0, 15, 15, 30, 0, 30, 0};
    const double MH[] = {20 * Bd[0] * Bd[0] + 2 * Rt[0]};
    const double MA[] = {Bd[0], -Bd[0], Bd[1], -Bd[1], 0, 0, 1, -1};
    check_matrix(controller.Qt, 3, 3, Qt, "RCRC Qt");
    check_matrix(controller.Rt, 1, 1, Rt, "RCRC Rt");
    check_matrix(controller.phix, 3, 3, phix, "RCRC phix");
    check_matrix(controller.phiu, 3, 1, phiu, "RCRC phiu");
    check_matrix(controller.Htx, 8, 3, Htx, "RCRC Htx");
    check_matrix(controller.Htu, 8, 1, Htu, "RCRC Htu");
    check_matrix(controller.ht, 8, 1, ht, "RCRC ht");
    check_matrix(controller.MH, 1, 1, MH, "RCRC condensed Hessian");
    check_matrix(controller.MA, 8, 1, MA, "RCRC condensed inequalities");

    float state[2] = {0, 0};
    float applied = 0, command = 0;
    double peak_v1 = 0;
    unsigned int solve_count = 0;
    for (int step = 0; step < fine_steps; ++step) {
        if (step % fine_per_sample == 0) {
            const float augmented[] = {state[0], state[1], 10};
            check(CSMPC_Solve(&controller, augmented, 3, &command, 1) == SS_QP_OK,
                  "solve the RCRC constrained problem");
            check_near(command, rcrc_reference_command(augmented, Ad, Bd), 1e-4,
                       "RCRC command matches independently minimized scalar QP");
            check(command >= -1e-6 && command <= 30.000001, "RCRC command voltage limit");
            const double predicted_vout = Ad[0] * state[0] + Ad[1] * state[1] + Bd[0] * command;
            const double predicted_v1 = Ad[2] * state[0] + Ad[3] * state[1] + Bd[1] * command;
            check(predicted_vout >= -1e-5 && predicted_vout <= 30.00001 &&
                  fabs(predicted_v1) <= 15.00001, "RCRC sampled prediction voltage limits");
            if (step == 0) {
                const double Mf[] = {-200 * Bd[0]};
                const double Mb[] = {30, 0, 15, 15, 20, 10, 30, 0};
                check_matrix(controller.Mf, 1, 1, Mf, "RCRC initial gradient");
                check_matrix(controller.Mb, 8, 1, Mb, "RCRC initial inequality bounds");
                check_near(command, 30, 1e-5, "RCRC initial saturation");
                printf("Initial RCRC command = %.6f V\n", (double)command);
            }
            ++solve_count;
        }
        // The MATLAB loop uses the previous input for this fine step.
        check(SS_Step(&plant, SS_DISCRETE, (float)Tc, state, 2, &applied, 1, state, 2),
              "advance the RCRC plant");
        applied = command;
        peak_v1 = fmax(peak_v1, state[1]);
    }
    check(solve_count == samples, "RCRC controller update count");
    check_near(state[0], 9.961991528, 2e-3, "RCRC terminal output");
    check_near(state[1], 9.961991565, 2e-3, "RCRC terminal capacitor voltage");
    check_near(command, 9.961991873, 1e-2, "RCRC terminal command");
    check_near(peak_v1, 15.002689460, 5e-3, "RCRC fine-step peak capacitor voltage");
    printf("RCRC %u solves in %.6f s, vout = %.6f V, v1 = %.6f V, input = %.6f V\n",
           solve_count, fine_steps * Tc, (double)state[0], (double)state[1], (double)command);
    printf("RCRC fine-step peak v1 = %.6f V\n", peak_v1);

    CSMPC_Free(&controller);
    Delete_SS_Model(&prediction, 3, 1, 3);
    Delete_SS_Model(&plant, 2, 1, 2);
    Delete_SS_Model(&sampled, 2, 1, 2);
    Delete_SS_Model(&continuous, 2, 1, 2);
}

// Check the block placement when the final predicted inputs are fixed at zero.
static void test_horizon_matrices(void)
{
    static SS_Model model;
    check(Try_Init_SS_Model(&model, 1, 1, 1), "initialize scalar prediction model");
    model.A->data[0] = 1.25f;
    model.B->data[0] = 0.5f;
    model.C->data[0] = 1;
    float Q_data[] = {2}, R_data[] = {1.5f}, Hx_data[] = {1}, Hu_data[] = {2}, h_data[] = {8};
    const matrix Q = {1, 1, Q_data}, R = {1, 1, R_data};
    const matrix Hx = {1, 1, Hx_data}, Hu = {1, 1, Hu_data}, h = {1, 1, h_data};
    static CSMPC controller;
    check(CSMPC_Init(&controller, &model, 3, 2, &Q, &R, &Hx, &Hu, &h),
          "build a controller with a shorter control horizon");
    const double phix[] = {1.25, 1.5625, 1.953125};
    const double phiu[] = {0.5, 0, 0.625, 0.5, 0.78125, 0.625};
    const double Qt[] = {2, 0, 0, 0, 2, 0, 0, 0, 2};
    const double Rt[] = {1.5, 0, 0, 1.5};
    const double Htx[] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    const double Htu[] = {2, 0, 0, 2, 0, 0};
    const double ht[] = {8, 8, 8};
    const double MH[] = {8.00390625, 3.203125, 3.203125, 5.5625};
    const double Mf[] = {12.509765625, 8.0078125};
    const double MA[] = {2.5, 0, 0.625, 2.5, 0.78125, 0.625};
    const double Mb[] = {6.75, 6.4375, 6.046875};
    check_matrix(controller.phix, 3, 1, phix, "multistep phix");
    check_matrix(controller.phiu, 3, 2, phiu, "multistep phiu");
    check_matrix(controller.Qt, 3, 3, Qt, "multistep Qt");
    check_matrix(controller.Rt, 2, 2, Rt, "multistep Rt");
    check_matrix(controller.Htx, 3, 3, Htx, "multistep Htx");
    check_matrix(controller.Htu, 3, 2, Htu, "multistep Htu");
    check_matrix(controller.ht, 3, 1, ht, "multistep ht");
    check_matrix(controller.MH, 2, 2, MH, "multistep MH");
    check_matrix(controller.MA, 3, 2, MA, "multistep MA");
    const float state[] = {1};
    float sequence[2];
    check(CSMPC_Solve(&controller, state, 1, sequence, 2) == SS_QP_OK,
          "solve the two-move controller");
    check_matrix(controller.Mf, 2, 1, Mf, "multistep Mf");
    check_matrix(controller.Mb, 3, 1, Mb, "multistep Mb");
    // The solution of MH*U = -Mf lies strictly inside all three inequalities.
    check_near(sequence[0], -1.28235093, 1e-5, "multistep first move");
    check_near(sequence[1], -0.70117432, 1e-5, "multistep second move");
    CSMPC_Free(&controller);
    Delete_SS_Model(&model, 1, 1, 1);
}

// Exercise a coupled, constrained two-variable QP and an explicit infeasibility.
static void test_quadratic_solver(void)
{
    float H_data[] = {4, 1, 1, 2}, f_data[] = {-8, -6};
    float A_data[] = {1, 1, -1, 0, 0, -1, -1, 0}, b_data[] = {2, 0, 0, 0};
    const matrix H = {2, 2, H_data}, f = {2, 1, f_data};
    const matrix A = {4, 2, A_data}, b = {4, 1, b_data};
    float solution[2] = {0, 0};
    check(SS_QP_Solve(&H, &f, &A, &b, solution, 2) == SS_QP_OK,
          "solve the coupled QP with an active inequality");
    check_near(solution[0], 1, 1e-5, "constrained solution x");
    check_near(solution[1], 1, 1e-5, "constrained solution y");
    check(SS_QP_Solve(&H, &f, NULL, NULL, solution, 2) == SS_QP_OK, "solve the unconstrained QP");
    check_near(solution[0], 10.0 / 7, 1e-5, "unconstrained solution x");
    check_near(solution[1], 16.0 / 7, 1e-5, "unconstrained solution y");
    float zero_row[] = {0, 0}, impossible_bound[] = {-1};
    const matrix infeasible_A = {1, 2, zero_row}, infeasible_b = {1, 1, impossible_bound};
    const float old_x = solution[0], old_y = solution[1];
    check(SS_QP_Solve(&H, &f, &infeasible_A, &infeasible_b, solution, 2) == SS_QP_INFEASIBLE,
          "detect an infeasible zero constraint");
    check(solution[0] == old_x && solution[1] == old_y, "preserve the QP output on failure");
}

// The ZOH conversion supports integrators even when the continuous A is singular.
static void test_singular_zoh(void)
{
    static SS_Model continuous, sampled;
    check(Try_Init_SS_Model(&continuous, 2, 1, 1), "initialize double integrator");
    continuous.A->data[1] = 1;
    continuous.B->data[1] = 1;
    continuous.C->data[0] = 1;
    continuous.D->data[0] = 0.25f;
    check(SS_Discretize_ZOH(&continuous, 0.125, &sampled), "discretize singular A");
    const double A[] = {1, 0.125, 0, 1}, B[] = {0.0078125, 0.125};
    const double C[] = {1, 0}, D[] = {0.25};
    check_matrix(sampled.A, 2, 2, A, "integrator discrete A");
    check_matrix(sampled.B, 2, 1, B, "integrator discrete B");
    check_matrix(sampled.C, 1, 2, C, "integrator discrete C");
    check_matrix(sampled.D, 1, 1, D, "integrator discrete D");
    Delete_SS_Model(&sampled, 2, 1, 1);
    Delete_SS_Model(&continuous, 2, 1, 1);
}

// Nonlinear two-input example with a separate reference for each state.
static bool predict_squared_input(const float *x, const float *u, size_t step,
                                  float *next, void *context)
{
    (void)step;
    (void)context;
    next[0] = x[0] + u[0] * u[0];
    next[1] = x[1] + u[1] * u[1];
    return true;
}

// Score the next state and reject a sample beyond its upper limit.
static double nonlinear_tracking_cost(const float *x, const float *u, const float *next,
                                      size_t step, void *context)
{
    (void)x;
    (void)u;
    (void)step;
    const float *reference = (const float *)context;
    if (next[0] > 8 || next[1] > 8)
        return INFINITY;
    const double e0 = (double)next[0] - reference[0];
    const double e1 = (double)next[1] - reference[1];
    return e0 * e0 + e1 * e1;
}

// Both controllers plan two input pairs and hold the second for step three.
static void test_nonlinear_control(void)
{
    enum { n = 2, p = 2, Np = 3, Nu = 2 };
    const float x[] = {0, 0};
    float reference[] = {6, 4};
    float plan[Nu * p];
    const float choices[] = {0, 0,  1, 0,  2, 2,  0, 1};
    FSMPC_NL fs;
    check(FSMPC_Init_NL(&fs, n, p, Np, Nu, 16), "initialize nonlinear FSMPC");
    check(FSMPC_Solve_NL(&fs, x, n, predict_squared_input, nonlinear_tracking_cost,
                         reference, choices, 8, plan, Nu * p) == NL_OK,
          "optimize a nonlinear finite-set plan");
    check(plan[0] == 2 && plan[1] == 2 && plan[2] == 1 && plan[3] == 0,
          "nonlinear FSMPC returns pairs in time order");
    check_near(fs.cost, 5, 1e-9, "finite cost includes the held move");
    const float rejected[] = {3, 3};
    check(FSMPC_Solve_NL(&fs, x, n, predict_squared_input, nonlinear_tracking_cost,
                         reference, rejected, 2, plan, Nu * p) == NL_NO_FEASIBLE_POINT,
          "reject infeasible finite branches");
    check(plan[0] == 2 && plan[2] == 1, "preserve plan after failed finite solve");
    FSMPC_Free_NL(&fs);

    const float lower[] = {0, 0}, upper[] = {2, 2};
    CSMPC_NL cs;
    check(CSMPC_Init_NL(&cs, n, p, Np, Nu, lower, upper, 500, 1e-5f),
          "initialize nonlinear CSMPC");
    check(CSMPC_Solve_NL(&cs, x, n, predict_squared_input, nonlinear_tracking_cost,
                         reference, NULL, plan, Nu * p) == NL_OK,
          "optimize a nonlinear continuous-set plan");
    // With the first pair at [2,2], minimize (v-2)^2 + (2v-2)^2 for v=u^2.
    check_near(plan[0], 2, 1e-4, "first continuous input");
    check_near(plan[1], 2, 1e-4, "second continuous input");
    check_near(plan[2], sqrt(1.2), 1e-4, "continuous optimum inside the bounds");
    check_near(plan[3], 0, 1e-4, "continuous optimum at the lower bound");
    check_near(cs.optimizer.cost, 4.8, 1e-5, "continuous cost includes the held move");
    check(CSMPC_Solve_NL(&cs, x, n, predict_squared_input, nonlinear_tracking_cost,
                         reference, plan, plan, Np * p) == NL_INVALID_ARGUMENT,
          "require Nu input pairs even when Np is greater");
    CSMPC_Free_NL(&cs);
}

int main(void)
{
    test_singular_zoh();
    test_quadratic_solver();
    test_horizon_matrices();
    test_rcrc();
    test_nonlinear_control();
    puts("Linear and nonlinear MPC tests passed.");
    return 0;
}
