# SS_model_C

Matrix and state-space functions for real, continuous- or discrete-time
linear systems. The same sources compile in C99 and C++11. Spectral routines
use an LP64 LAPACK library with the GNU Fortran calling convention.

## Build and test

Run the target for your compiler mode from the repository directory.

| Compiler mode | Full test suite | Core suite without LAPACK or BLAS |
| --- | --- | --- |
| C99 | `make test` | `make test-core` |
| C++11 | `make test-cpp` | `make test-core-cpp` |

The runner prints results for each test group. It reports the failed check
and exits with a nonzero status on failure.

The source files use the `.cpp` extension. For C99, the Makefile uses
`cc -x c -std=c99`. For C++11, it uses `c++ -std=c++11`. The public
headers provide C linkage in C++ mode so a C++ application can call a
library compiled as C.

The full test build requires LAPACK and BLAS. On Debian or Ubuntu, install
`liblapack-dev`. To select a library, override `LAPACK_LIBS`, for example
`make test LAPACK_LIBS="-llapack -lblas"`. Unresolved `dgeev_` or `zgesvd_`
symbols indicate a missing or incompatible LAPACK link.

## Spectral functions

`matrix.h` declares the spectral functions. Their implementations and complex
matrix storage helpers are in `ComplexMatrix.cpp`.

- `Eigenvalues` writes the spectrum of a real square matrix, including
  algebraic multiplicity. Allocate one `Complex` per row. The output order is
  unspecified.
- `Eigen_Decomposition` also returns right eigenvectors as the columns of a
  row-major `complex_matrix`. For a defective matrix, ordinary eigenvectors
  may be linearly dependent.
- `Jordan_Form` returns a complex Jordan matrix `J` and a generalized
  eigenvector basis `P` satisfying `A P ≈ P J`. Jordan block sizes are
  sensitive to rounding and the rank tolerance. The function can return
  failure when it cannot verify a numerical basis. Pass a relative tolerance
  between 0 and 1, typically `1e-8`.
- `SS_Poles` and `SS_Poles_Simple` return the eigenvalues of the state
  matrix `A`, including modes hidden in the transfer matrix of a nonminimal
  realization. Both functions are in `SS_Model.cpp`. Allocate one `Complex`
  per state.

The spectral functions return `true` on success and leave their outputs
unchanged on failure. Complex outputs use the library's existing
single-precision `Complex` type.

Initialize each `complex_matrix` output with `{0}` before its first use. The
functions replace its contents on success. Release it with
`Free_Complex_Matrix(&result)` when done. Each matrix owns its data pointer.

The fixed-capacity state-space functions use the `_Simple` suffix. Pass
`SS_CONTINUOUS` or `SS_DISCRETE` to choose the time domain for a step.

## Microcontroller integration

Select C99 or C++11 mode for the library sources. To compile the `.cpp`
files in C99 mode with GCC or Clang, use `-x c -std=c99`. Keep
`test_SS_Model.cpp` in the host test build. It supplies its own `main`
and uses standard I/O.

Complex numbers use ordinary structs with real and imaginary fields. The
full library needs a C math library and a heap. The runtime function
declarations used by the library are in `SS_Port.h`. The fixed-capacity model
stores its coefficients in arrays, while state evaluation and stepping
allocate temporary buffers. Check memory and timing on the target before using them in a
control loop.

Eigenvalue, eigenvector, Jordan, and pole routines need LAPACK and BLAS
built for the target with a compatible ABI. For state-space evaluation and
stepping without the spectral routines, compile `SS_Model.cpp`, `matrix.cpp`,
and `Complex.cpp` with `-DSS_MODEL_ENABLE_POLES=0` and link the C math library.
