/**
******************************************************************************
* @file    Complex.h
* @author  Jean Sawma
* @version V1.0
* @date    12-29-2024
* @brief   Complex scalar type and arithmetic
******************************************************************************
*/


#ifndef COMPLEX_H
#define COMPLEX_H

// A single-precision complex scalar with real and imaginary components.
typedef struct {
    float real;
    float imag;
} Complex;

/**
 * Creates a complex number with given real and imaginary parts.
 * @param real The real part of the complex number.
 * @param imag The imaginary part of the complex number.
 * @return A complex number.
 */
Complex createComplex(float real, float imag);

/**
 * Adds two complex numbers.
 * @param a The first complex number.
 * @param b The second complex number.
 * @return The sum of the two complex numbers.
 */
Complex addComplex(Complex a, Complex b);

/**
 * Subtracts the second complex number from the first.
 * @param a The first complex number.
 * @param b The second complex number.
 * @return The difference of the two complex numbers.
 */
Complex subtractComplex(Complex a, Complex b);

/**
 * Multiplies two complex numbers.
 * @param a The first complex number.
 * @param b The second complex number.
 * @return The product of the two complex numbers.
 */
Complex multiplyComplex(Complex a, Complex b);

/**
 * Divides the first complex number by the second.
 * @param a The first complex number.
 * @param b The nonzero divisor.
 * @return The quotient of the two complex numbers.
 */
Complex divideComplex(Complex a, Complex b);

/**
 * Calculates the Euclidean magnitude of a complex number.
 * @param a The complex number.
 * @return The magnitude of the complex number.
 */
float magnitudeComplex(Complex a);

/**
 * Prints "a + bi" or "a - bi" to stdout with two decimal places and a newline.
 * @param a The complex number to print.
 */
void printComplex(Complex a);


/**
 * Adds the second complex number to the first and assigns the result to the first.
 * @param a Valid pointer to the value to update.
 * @param b The second complex number.
 */
void addAssignComplex(Complex* a, Complex b);

/**
 * Subtracts the second complex number from the first and assigns the result to the first.
 * @param a Valid pointer to the value to update.
 * @param b The second complex number.
 */
void subtractAssignComplex(Complex* a, Complex b);

/**
 * Divides the first complex number by the second and assigns the result to the first.
 * @param a Valid pointer to the value to update.
 * @param b The nonzero divisor.
 */
void divideAssignComplex(Complex* a, Complex b);

/**
 * Compares real and imaginary components using exact floating-point equality.
 * @param a The first complex number.
 * @param b The second complex number.
 * @return 1 if the complex numbers are equal, 0 otherwise.
 */
int equalComplex(Complex a, Complex b);

#endif // COMPLEX_H
