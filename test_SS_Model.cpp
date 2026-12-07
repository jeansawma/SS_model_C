#include "SS_Model.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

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
} // namespace

void Test_SS_Model()
{
    test_dynamic_model();
    test_mimo_model();
    test_simple_model();
}

int main()
{
    Test_SS_Model();
    std::puts("State-space tests passed.");
}
