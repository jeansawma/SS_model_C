/**
******************************************************************************
* @file    Complex.cpp
* @author  jean Sawma
* @version V1.0
* @date    12-29-2024
* @brief   source file
******************************************************************************
*/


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

/**
 * Divides the first complex number by the second.
 */
Complex divideComplex(Complex a, Complex b) {
    Complex result;
    float denominator = b.real * b.real + b.imag * b.imag;
    result.real = (a.real * b.real + a.imag * b.imag) / denominator;
    result.imag = (a.imag * b.real - a.real * b.imag) / denominator;
    return result;
}

/**
 * Calculates the magnitude of a complex number.
 */
float magnitudeComplex(Complex a) {
    return sqrtf(a.real * a.real + a.imag * a.imag);
}

/**
 * Prints a complex number in the form "a + bi" or "a - bi".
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
 * Divides the first complex number by the second and assigns the result to the first.
 */
void divideAssignComplex(Complex* a, Complex b) {
    float denominator = b.real * b.real + b.imag * b.imag;
    float new_real = (a->real * b.real + a->imag * b.imag) / denominator;
    float new_imag = (a->imag * b.real - a->real * b.imag) / denominator;
    a->real = new_real;
    a->imag = new_imag;
}

/**
 * Checks if two complex numbers are equal.
 */
int equalComplex(Complex a, Complex b) {
    return (a.real == b.real && a.imag == b.imag);
}