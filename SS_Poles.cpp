#include "SS_Model.h"
#include "SS_Port.h"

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
