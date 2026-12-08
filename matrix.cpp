/**
******************************************************************************
* @file    matrix.cpp
* @author  jean Sawma
* @version V1.0
* @date    09-13-2019
* @brief   Real matrix storage and arithmetic
******************************************************************************
*/




#include "matrix.h"
#include "SS_Port.h"
#include <float.h>
#include <stdio.h>

// Check element-count and allocation-size bounds before forming products.
static bool valid_dimensions(int rows, int cols)
{
	const size_t max_elements = SS_SIZE_MAX / sizeof(float);
	return rows > 0 && cols > 0 && rows <= SS_INT_MAX / cols &&
	       (unsigned int)(rows * cols) <= max_elements;
}

// Check that a matrix describes a nonempty buffer of a supported shape.
static bool has_storage(const matrix *m)
{
	return m && m->data && valid_dimensions(m->rows, m->cols);
}

/* Allocate an uninitialized matrix, or return NULL on failure. */
matrix * newMatrix(int rows, int cols) {
	if (!valid_dimensions(rows, cols)) return NULL;

	matrix *m = (matrix *)malloc(sizeof(*m));
	if (!m) return NULL;
	m->data = (float *)malloc((size_t)rows * cols * sizeof(*m->data));
	if (!m->data) {
		free(m);
		return NULL;
	}
	m->rows = rows;
	m->cols = cols;
	return m;
}

// Allocate a matrix with all elements set to zero.
matrix * newZeros(int rows, int cols)
{
	matrix *m = newMatrix(rows, cols);
	if (m)
		for (int i = 0; i < rows * cols; ++i)
			m->data[i] = 0.0f;
	return m;
}
// Allocate a matrix with all elements set to one.
matrix * newOnes(int rows, int cols)
{
	matrix *m = newMatrix(rows, cols);
	if (!m) return NULL;

	for (int i = 0; i < rows * cols; ++i)
		m->data[i] = 1.f;
	return m;
}

// Allocate a matrix with ones on its main diagonal and zeros elsewhere.
matrix * newIdentity(int rows, int cols)
{
	matrix *m = newZeros(rows, cols);
	if (!m) return NULL;

	for (int i = 0; i < rows && i < cols; ++i)
		m->data[i * cols + i] = 1.f;
	return m;
}


// Free a heap-allocated matrix and its element buffer.
int deleteMatrix(matrix * mtx) {
	if (!mtx) return 1;
	free(mtx->data);
	free(mtx);
	return 0;
}


// Allocate an independent copy of the matrix and its elements.
matrix * copyMatrix(matrix * mtx) {
	if (!has_storage(mtx)) return NULL;

	matrix * cp = newMatrix(mtx->rows, mtx->cols);
	if (!cp) return NULL;

	memcpy(cp->data, mtx->data,
		mtx->rows * mtx->cols * sizeof(float));

	return cp;
}

// Write a value at validated zero-based row and column indices.
int setElement(matrix * mtx, int row, int col, float val)
{
	if (!has_storage(mtx)) return 1;
	if (row < 0 || row >= mtx->rows ||
		col < 0 || col >= mtx->cols)
		return 2;

	mtx->data[row*mtx->cols + col] = val;
	return 0;
}

// Read an element into val after validating storage and indices.
int getElement(matrix * mtx, int row, int col,
	float * val) {
	if (!has_storage(mtx) || !val) return 1;
	if (row < 0 || row >= mtx->rows ||
		col < 0 || col >= mtx->cols)
		return 2;

	*val = mtx->data[row*mtx->cols + col];
	return 0;
}

/* Transmits the text representation of the matrix through the callback. */
int TransmitMatrix(matrix * mtx, void(*transmit)(char*, unsigned int, unsigned long)) {
	if (!has_storage(mtx) || !transmit) return 1;

	// Room for all integer digits, the sign, and the fixed-point suffix.
	// The length check handles decimal separators that exceed this allowance.
	char m[FLT_MAX_10_EXP + 16];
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


// Copy enough row-major elements from mtx2 to fill mtx1.
void equal_mat(matrix * mtx1, matrix * mtx2)
{
	if (!has_storage(mtx1) || !has_storage(mtx2)) return;

	size_t count = (size_t)mtx1->rows * mtx1->cols;
	if (count > (size_t)mtx2->rows * mtx2->cols) return;
	memmove(mtx1->data, mtx2->data, count * sizeof(*mtx1->data));
}

// Allocate a transpose by swapping the row and column indices.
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


// Allocate the elementwise negation of the input matrix.
matrix * Mmatrix(matrix * mtx1)
{
	if (!has_storage(mtx1)) return NULL;
	matrix * nm = newMatrix(mtx1->rows, mtx1->cols);
	if (!nm) return NULL;

	for (int i = 0; i < mtx1->rows * mtx1->cols; ++i)
		nm->data[i] = -mtx1->data[i];
	return nm;
}


// Add corresponding elements of two same-shaped matrices.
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


// Subtract the second matrix from the first element by element.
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

// Allocate the product of two matrices using row-by-column dot products.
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


// Allocate a matrix with each input element multiplied by a scalar.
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

// Invert a square matrix by Gauss-Jordan elimination on [A | I].
matrix * Inv_Mat(matrix * mtx1, int * state)
{
	if (!state) return NULL;
	*state = 1;
	if (!has_storage(mtx1) || mtx1->rows != mtx1->cols || mtx1->cols > SS_INT_MAX / 2)
		return NULL;

	const int nbl = mtx1->rows;
	matrix *a = newMatrix(nbl, 2 * nbl);
	if (!a) return NULL;

	for (int i = 0; i < nbl; i++)
		for (int j = 0; j < nbl; j++)
			a->data[2 * i*nbl + j] = mtx1->data[i*nbl + j];

	// Fill the right half of the augmented matrix with the identity.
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

	// Eliminate the off-diagonal entries using a nonzero pivot in each column.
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

	// Scale each row to make the left half the identity.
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


