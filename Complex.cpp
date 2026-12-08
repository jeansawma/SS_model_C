/**
******************************************************************************
* @file    Complex.cpp
* @author  jean Sawma
* @version V1.0
* @date    12-29-2024
* @brief   Single-precision complex arithmetic
******************************************************************************
*/


#include <float.h>
#include <stdio.h>
#include <math.h>
#include "Complex.h"

/**
 * Creates a complex number with given real and imaginary parts.
 */
Complex createComplex(float real, float imag) {
    Complex c;
    c.real = real;
    c.imag = imag;
    return c;
}

/**
 * Adds two complex numbers.
 */
Complex addComplex(Complex a, Complex b) {
    Complex result;
    result.real = a.real + b.real;
    result.imag = a.imag + b.imag;
    return result;
}

/**
 * Subtracts the second complex number from the first.
 */
Complex subtractComplex(Complex a, Complex b) {
    Complex result;
    result.real = a.real - b.real;
    result.imag = a.imag - b.imag;
    return result;
}

/**
 * Multiplies two complex numbers.
 */
Complex multiplyComplex(Complex a, Complex b) {
    Complex result;
    result.real = a.real * b.real - a.imag * b.imag;
    result.imag = a.real * b.imag + a.imag * b.real;
    return result;
}

// Convert a double-precision result while preserving floating-point overflow.
static float quotientComponent(double value)
{
    if (value > FLT_MAX) return HUGE_VALF;
    if (value < -FLT_MAX) return -HUGE_VALF;
    return (float)value;
}

/**
 * Divides a by b using double intermediates for the products and sums.
 */
Complex divideComplex(Complex a, Complex b) {
    Complex result;
    const double breal = b.real;
    const double bimag = b.imag;
    const double denominator = breal * breal + bimag * bimag;
    result.real = quotientComponent((a.real * breal + a.imag * bimag) / denominator);
    result.imag = quotientComponent((a.imag * breal - a.real * bimag) / denominator);
    return result;
}

/**
 * Computes the Euclidean magnitude using hypotf to scale the inputs.
 */
float magnitudeComplex(Complex a) {
    return hypotf(a.real, a.imag);
}

/**
 * Writes a complex number to stdout with two decimal places and a newline.
 */
void printComplex(Complex a) {
    if (a.imag >= 0)
        printf("%.2f + %.2fi\n", a.real, a.imag);
    else
       printf("%.2f - %.2fi\n", a.real, -a.imag);
}

/**
 * Adds the second complex number to the first and assigns the result to the first.
 */
void addAssignComplex(Complex* a, Complex b) {
    a->real += b.real;
    a->imag += b.imag;
}

/**
 * Subtracts the second complex number from the first and assigns the result to the first.
 */
void subtractAssignComplex(Complex* a, Complex b) {
    a->real -= b.real;
    a->imag -= b.imag;
}

/**
 * Replaces the pointed-to value with its quotient by b.
 */
void divideAssignComplex(Complex* a, Complex b) {
    *a = divideComplex(*a, b);
}

/**
 * Compares the real and imaginary parts with exact floating-point equality.
 */
int equalComplex(Complex a, Complex b) {
    return (a.real == b.real && a.imag == b.imag);
}

// Construct a double-precision complex value.
ComplexDouble complex_double_create(double real, double imag)
{
    ComplexDouble result = {real, imag};
    return result;
}

// Add the real and imaginary components independently.
ComplexDouble complex_double_add(ComplexDouble a, ComplexDouble b)
{
    return complex_double_create(a.real + b.real, a.imag + b.imag);
}

// Subtract the real and imaginary components independently.
ComplexDouble complex_double_subtract(ComplexDouble a, ComplexDouble b)
{
    return complex_double_create(a.real - b.real, a.imag - b.imag);
}

// Multiply using the real and imaginary cross products.
ComplexDouble complex_double_multiply(ComplexDouble a, ComplexDouble b)
{
    return complex_double_create(a.real * b.real - a.imag * b.imag,
                                 a.real * b.imag + a.imag * b.real);
}

// Convert an extended-precision result, including overflow.
static double complex_double_component(long double value)
{
    if (value > DBL_MAX)
        return HUGE_VAL;
    if (value < -DBL_MAX)
        return -HUGE_VAL;
    return (double)value;
}

// Scale the divisor before forming its squared magnitude.
ComplexDouble complex_double_divide(ComplexDouble a, ComplexDouble b)
{
    if (b.imag == 0)
        return complex_double_create(a.real / b.real, a.imag / b.real);
    if (b.real == 0)
        return complex_double_create(a.imag / b.imag, -a.real / b.imag);

    const long double scale = fmax(fabs(b.real), fabs(b.imag));
    const long double real = b.real / scale, imag = b.imag / scale;
    const long double norm = real * real + imag * imag;
    const long double ar = a.real / scale, ai = a.imag / scale;
    return complex_double_create(complex_double_component((ar * real + ai * imag) / norm),
                                 complex_double_component((ai * real - ar * imag) / norm));
}

// Multiply by a real factor without complex cross products.
ComplexDouble complex_double_scale(ComplexDouble value, double factor)
{
    return complex_double_create(value.real * factor, value.imag * factor);
}

// Negate the imaginary component.
ComplexDouble complex_double_conjugate(ComplexDouble value)
{
    return complex_double_create(value.real, -value.imag);
}

// Evaluate the norm using a scaled hypotenuse.
double complex_double_magnitude(ComplexDouble value)
{
    return hypot(value.real, value.imag);
}
