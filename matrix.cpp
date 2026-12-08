/**
******************************************************************************
* @file    matrix.cpp
* @author  jean Sawma
* @version V1.0
* @date    09-13-2019
* @brief   source file
******************************************************************************
*/




#include "matrix.h"
#include <float.h>
#include <limits.h>
#include <stdint.h>

static bool valid_dimensions(int rows, int cols)
{
	return rows > 0 && cols > 0 && rows <= INT_MAX / cols &&
	       (size_t)(rows * cols) <= SIZE_MAX / sizeof(float);
}

static bool has_storage(const matrix *m)
{
	return m && m->data && valid_dimensions(m->rows, m->cols);
}

/* Allocate an uninitialized matrix, or return NULL on failure. */
matrix * newMatrix(int rows, int cols) {
	if (!valid_dimensions(rows, cols)) return NULL;

	matrix *m = malloc(sizeof(*m));
	if (!m) return NULL;
	m->data = malloc((size_t)rows * cols * sizeof(*m->data));
	if (!m->data) {
		free(m);
		return NULL;
	}
	m->rows = rows;
	m->cols = cols;
	return m;
}

matrix * newZeros(int rows, int cols)
{
	matrix *m = newMatrix(rows, cols);
	if (m)
		for (int i = 0; i < rows * cols; ++i)
			m->data[i] = 0.0f;
	return m;
}
matrix * newOnes(int rows, int cols)
{
	matrix *m = newMatrix(rows, cols);
	if (!m) return NULL;

	for (int i = 0; i < rows * cols; ++i)
		m->data[i] = 1.f;
	return m;
}

matrix * newIdentity(int rows, int cols)
{
	matrix *m = newZeros(rows, cols);
	if (!m) return NULL;

	for (int i = 0; i < rows && i < cols; ++i)
		m->data[i * cols + i] = 1.f;
	return m;
}


/* Deletes a matrix.  Returns 0 if successful and 1 if mtx
* is NULL.
*/
int deleteMatrix(matrix * mtx) {
	if (!mtx) return 1;
	// free mtx's data
	//assert(mtx->data);
	free(mtx->data);
	// free mtx itself
	free(mtx);
	return 0;
}


/* Copies a matrix.  Returns NULL on invalid input or allocation failure.
*/
matrix * copyMatrix(matrix * mtx) {
	if (!has_storage(mtx)) return NULL;

	// create a new matrix to hold the copy
	matrix * cp = newMatrix(mtx->rows, mtx->cols);
	if (!cp) return NULL;

	// copy mtx's data to cp's data
	memcpy(cp->data, mtx->data,
		mtx->rows * mtx->cols * sizeof(float));

	return cp;
}

/* Sets the (row, col) element of mtx to val.  Returns 0 if
* successful, 1 if mtx is NULL, and 2 if row or col are
* outside of the dimensions of mtx.
*/
int setElement(matrix * mtx, int row, int col, float val)
{
	if (!mtx) return 1;
	//assert(mtx->data);
	if (row < 0 || row >= mtx->rows ||
		col < 0 || col >= mtx->cols)
		return 2;

	mtx->data[row*mtx->cols + col] = val;
	return 0;
}

/* Sets the reference val to the value of the (row, col)
* element of mtx.  Returns 0 if successful, 1 if either
* mtx or val is NULL, and 2 if row or col are outside of
* the dimensions of mtx.
*/
int getElement(matrix * mtx, int row, int col,
	float * val) {
	if (!mtx || !val) return 1;
	//assert(mtx->data);
	if (row < 0 || row >= mtx->rows ||
		col < 0 || col >= mtx->cols)
		return 2;

	*val = mtx->data[row*mtx->cols + col];
	return 0;
}

/* Transmits the text representation of the matrix through the callback. */
int TransmitMatrix(matrix * mtx, void(*transmit)(char*, unsigned int, unsigned long)) {
	if (!has_storage(mtx) || !transmit) return 1;

	// Room for a sign, all integer digits, a locale decimal separator,
	// two fractional digits, the trailing space, and the null terminator.
	char m[FLT_MAX_10_EXP + MB_LEN_MAX + 8];
	for (int row = 0; row < mtx->rows; ++row) {
		for (int col = 0; col < mtx->cols; ++col) {
			int len = snprintf(m, sizeof(m), "% 6.2f ", mtx->data[row * mtx->cols + col]);
			if (len < 0 || (size_t)len >= sizeof(m)) return 1;
			transmit(m, (unsigned int)len, 0xFFFF);
		}
		char newline[] = "\r\n";
		transmit(newline, 2, 0xFFFF);
	}
	return 0;
}


// Compute the sum of two matrices
void equal_mat(matrix * mtx1, matrix * mtx2)
{
	for (int i = 0; i < mtx1->rows*mtx1->cols; i++)
		mtx1->data[i] = mtx2->data[i];
}

matrix* transpose(matrix * in)
{
	if (!has_storage(in)) return NULL;
	matrix * out = newMatrix(in->cols, in->rows);
	if (!out) return NULL;

	int row, col;
	for (row = 0; row < in->rows; row++)
		for (col = 0; col < in->cols; col++)
			out->data[col*out->cols + row]= in->data[row*in->cols + col];
	return out;
}


matrix * Mmatrix(matrix * mtx1)
{
	if (!has_storage(mtx1)) return NULL;
	matrix * nm = newMatrix(mtx1->rows, mtx1->cols);
	if (!nm) return NULL;

	for (int i = 0; i < mtx1->rows * mtx1->cols; ++i)
		nm->data[i] = -mtx1->data[i];
	return nm;
}


matrix * sum(matrix * mtx1, matrix * mtx2)
{
	if (!has_storage(mtx1) || !has_storage(mtx2) ||
	    mtx1->rows != mtx2->rows || mtx1->cols != mtx2->cols)
		return NULL;

	matrix *result = newMatrix(mtx1->rows, mtx1->cols);
	if (!result) return NULL;

	for (int i = 0; i < result->rows * result->cols; ++i)
		result->data[i] = mtx1->data[i] + mtx2->data[i];
	return result;
}


matrix * sub(matrix * mtx1, matrix * mtx2)
{
	if (!has_storage(mtx1) || !has_storage(mtx2) ||
	    mtx1->rows != mtx2->rows || mtx1->cols != mtx2->cols)
		return NULL;

	matrix *result = newMatrix(mtx1->rows, mtx1->cols);
	if (!result) return NULL;

	for (int i = 0; i < result->rows * result->cols; ++i)
		result->data[i] = mtx1->data[i] - mtx2->data[i];
	return result;
}

matrix * product(matrix * mtx1, matrix * mtx2)
{
	if (!has_storage(mtx1) || !has_storage(mtx2) || mtx1->cols != mtx2->rows)
		return NULL;

	matrix *prod = newMatrix(mtx1->rows, mtx2->cols);
	if (!prod) return NULL;

	for (int col = 0; col < mtx2->cols; ++col) {
		for (int row = 0; row < mtx1->rows; ++row) {
			float val = 0.0f;
			for (int k = 0; k < mtx1->cols; ++k)
				val += mtx1->data[row * mtx1->cols + k] * mtx2->data[k * mtx2->cols + col];
			prod->data[row * prod->cols + col] = val;
		}
	}
	return prod;
}


// Compute the product of two matrices
matrix * product_cst(matrix * mtx1, float a)
{
	if (!has_storage(mtx1)) return NULL;
	matrix * mult = newMatrix(mtx1->rows, mtx1->cols);
	if (!mult) return NULL;
	for (int i = 0; i < mtx1->rows; i++)
	{
		for (int j = 0; j < mtx1->cols; j++)
		{
			mult->data[i*mtx1->cols + j] = mtx1->data[i*mtx1->cols + j] * a;
		}
	}
	return mult;
}

matrix * Inv_Mat(matrix * mtx1, int * state)
{
	if (!state) return NULL;
	*state = 1;
	if (!has_storage(mtx1) || mtx1->rows != mtx1->cols || mtx1->cols > INT_MAX / 2)
		return NULL;

	const int nbl = mtx1->rows;
	matrix *a = newMatrix(nbl, 2 * nbl);
	if (!a) return NULL;

	for (int i = 0; i < nbl; i++)
		for (int j = 0; j < nbl; j++)
			a->data[2 * i*nbl + j] = mtx1->data[i*nbl + j];

	/* Augmenting Identity Matrix of Order n */
	for (int i = 0; i < nbl; i++)
	{
		for (int j = 0; j < nbl; j++)
		{
			if (i == j)
				a->data[2 * i * nbl + j + nbl] = 1.f;
			else
				a->data[2 * i * nbl + j + nbl] = 0.f;
		}
	}

	/* Applying Gauss Jordan Elimination */
	float ratio = 0.f;
	int cnt = 0;
	for (int i = 0; i < nbl; i++)
	{
		cnt = i;
		if (a->data[2 * cnt * nbl + i] == 0)
		{
			while (cnt < nbl && a->data[2 * cnt * nbl + i] == 0.f)
				cnt++;
			if (cnt == nbl) {
				deleteMatrix(a);
				return NULL;
			}
			for (int o = 0; o < a->cols; o++)
				a->data[2 * i * nbl + o] += a->data[2 * cnt * nbl + o];
		}
		for (int j = 0; j < nbl; j++)
		{
			if (i != j)
			{
				ratio = a->data[2 * j * nbl + i] / a->data[2 * i * nbl + i];
				for (int k = 0; k < 2 * nbl; k++)
				{
					a->data[2 * j * nbl + k] = a->data[2 * j * nbl + k] - ratio*a->data[2 * i * nbl + k];
				}
			}
		}
	}

	/* Row Operation to Make Principal Diagonal to 1 */
	float temp = 0.f;
	for (int i = 0; i < nbl; i++)
	{
		temp = a->data[2 * i * nbl + i];
		for (int j = 0; j < 2 * nbl; j++)
		{
			a->data[2 * i * nbl + j] = a->data[2 * i * nbl + j] / temp;
		}
	}

	matrix *out = newMatrix(nbl, nbl);
	if (!out) {
		deleteMatrix(a);
		return NULL;
	}

	for (int i = 0; i < nbl; i++)
	{
		for (int j = nbl; j < 2 * nbl; j++)
		{
			out->data[i * nbl + j - nbl] = a->data[2 * i * nbl + j];
		}
	}
	deleteMatrix(a);
	*state = 0;
	return out;
}


