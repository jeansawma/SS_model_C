#ifndef COMPLEX_MATRIX_H
#define COMPLEX_MATRIX_H

#include "Complex.h"
#include <vector>

// Owning matrix with row-major elements. Element (row, col) is at
// data[row * cols + col]. Copies own independent storage.
struct complex_matrix {
    int rows = 0;
    int cols = 0;
    std::vector<Complex> data;
};

#endif // COMPLEX_MATRIX_H
