/**
******************************************************************************
* @file    matrix.c
* @author  jean Sawma
* @version V1.0
* @date    09-13-2019
* @brief   source file
******************************************************************************
*/




#include "matrix.h"
#include <climits>
#include <cstdint>

/* Creates a ``rows by cols'' matrix with all values 0.
* Returns NULL if rows <= 0 or cols <= 0 and otherwise a
* pointer to the new matrix.
*/
matrix * newMatrix(int rows, int cols) {
	if (rows <= 0 || cols <= 0 || rows > INT_MAX / cols ||
		static_cast<size_t>(rows * cols) > SIZE_MAX / sizeof(float))
		return NULL;

	matrix *m = static_cast<matrix *>(malloc(sizeof(matrix)));
	if (!m) return NULL;
	m->data = static_cast<float *>(malloc(rows * cols * sizeof(float)));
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
	if (rows <= 0 || cols <= 0) return NULL;

	// allocate a matrix structure
	matrix * m = (matrix *)malloc(sizeof(matrix));

	// set dimensions
	m->rows = rows;
	m->cols = cols;

	// allocate a float array of length rows * cols
	m->data = (float *)malloc(rows*cols*sizeof(float));

	for (int i = 0; i < rows*cols; i++)
		m->data[i] = 1.f;

	return m;
}
matrix * newIdentity(int rows, int cols)
{
	if (rows <= 0 || cols <= 0) return NULL;

	// allocate a matrix structure
	matrix * m = (matrix *)malloc(sizeof(matrix));

	// set dimensions
	m->rows = rows;
	m->cols = cols;

	// allocate a float array of length rows * cols
	m->data = (float *)malloc(rows*cols*sizeof(float));

	for (int i = 0; i < rows; i++)
		for (int j = 0; j < cols; j++)
			if(i==j)
				m->data[i*cols+j] = 1.f;
			else
				m->data[i*cols + j] = 0.f;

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


/* Copies a matrix.  Returns NULL if mtx is NULL.
*/
matrix * copyMatrix(matrix * mtx) {
	if (!mtx) return NULL;

	// create a new matrix to hold the copy
	matrix * cp = newMatrix(mtx->rows, mtx->cols);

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

/* Prints the matrix to stdout.  Returns 0 if successful
* and 1 if mtx is NULL.
*/
int TransmitMatrix(matrix * mtx, void(*transmit)(char*, unsigned int, unsigned long)) {
	if (!mtx) return 1;
	unsigned int len;
	char m[20];
	int row, col;
	for (row = 0; row < mtx->rows; row++) {
		for (col = 0; col < mtx->cols; col++) {
			// Print the floating-point element with
			//  - either a - if negative or a space if positive
			//  - at least 3 spaces before the .
			//  - precision to the hundredths place
			len = sprintf(m,"% 6.2f ", mtx->data[row*mtx->cols + col]);
			transmit(m, len, 0xFFFF);
		}
		// separate rows by newlines
		len = sprintf(m, "\r\n");
		transmit(m, len, 0xFFFF);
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
	matrix * out = newMatrix(in->cols, in->rows);

	int row, col;
	for (row = 0; row < in->rows; row++)
		for (col = 0; col < in->cols; col++)
			out->data[col*out->cols + row]= in->data[row*in->cols + col];
	return out;
}


matrix * Mmatrix(matrix * mtx1)
{
	matrix * nm = newMatrix(mtx1->rows, mtx1->cols);

		int row, col;
		for (col = 0; col < mtx1->cols; col++)
			for (row = 0; row < mtx1->rows; row++)
				nm->data[row*nm->cols + col] = -mtx1->data[row*mtx1->cols + col];
	return nm;
}


matrix * sum(matrix * mtx1, matrix * mtx2)
{
	matrix * sum = newMatrix(mtx1->rows, mtx1->cols);
	if (mtx1->cols == mtx2->cols && mtx1->rows == mtx2->rows)
	{
		int row, col;
		for (col = 0; col < mtx1->cols; col++)
			for (row = 0; row < mtx1->rows; row++)
				sum->data[row*sum->cols + col] = mtx1->data[row*mtx1->cols + col]
							+ mtx2->data[row*mtx2->cols + col];
	}
	return sum;
}


matrix * sub(matrix * mtx1, matrix * mtx2)
{
	matrix * sub = newMatrix(mtx1->rows, mtx1->cols);
	if (mtx1->cols == mtx2->cols && mtx1->rows == mtx2->rows)
	{
		int row, col;
		for (col = 0; col < mtx1->cols; col++)
			for (row = 0; row < mtx1->rows; row++)
				sub->data[row*sub->cols + col] = mtx1->data[row*mtx1->cols + col]
				- mtx2->data[row*mtx2->cols + col];
	}
	return sub;
}

matrix * product(matrix * mtx1, matrix * mtx2)
{
	matrix * prod = newMatrix(mtx1->rows, mtx2->cols);
	if (!prod) return NULL;
	if (mtx1->cols == mtx2->rows)
	{
		int row, col, k;
		for (col = 0; col < mtx2->cols; col++)
		{
			for (row = 0; row < mtx1->rows; row++)
			{
				float val = 0.0f;
				for (k = 0; k < mtx1->cols; k++)
					val += mtx1->data[row*mtx1->cols + k] * mtx2->data[k*mtx2->cols + col];
				prod->data[row*prod->cols + col] = val;
			}
		}
	}
	return prod;
}


// Compute the product of two matrices
matrix * product_cst(matrix * mtx1, float a)
{
	matrix * mult = newMatrix(mtx1->rows, mtx1->cols);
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
	matrix * a;
	matrix * out;

	*state = 0;
	int nbl = mtx1->rows;

	a = newMatrix(mtx1->rows, 2 * mtx1->cols);
	out = newMatrix(mtx1->rows, mtx1->cols);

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
			while (a->data[2 * cnt * nbl + i] == 0.f && cnt < out->rows)
				cnt++;
			if (cnt == out->rows)
			{
				*state = 1; 
				return NULL;
			}
			else
			{
				for (int o = 0; o < a->cols; o++)
					a->data[2 * i * nbl + o] += a->data[2 * cnt * nbl + o];
			}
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

	for (int i = 0; i < nbl; i++)
	{
		for (int j = nbl; j < 2 * nbl; j++)
		{
			out->data[i * nbl + j - nbl] = a->data[2 * i * nbl + j];
		}
	}
	deleteMatrix(a);
	return out;
}


