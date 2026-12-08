# SS_model_C

C++11 matrix and state-space functions for real, continuous- or discrete-time
linear systems. Spectral routines use an LP64 LAPACK library with the GNU
Fortran calling convention.

## Build and test

Run `make test` with a C++ compiler, Make, and LAPACK installed. On Debian or
Ubuntu, the development package is `liblapack-dev`. To select a library,
override `LAPACK_LIBS`, for example `make test LAPACK_LIBS="-llapack -lblas"`.

## Spectral functions

- `Eigenvalues` writes the spectrum of a real square matrix, including
  algebraic multiplicity. Allocate one `Complex` per row. The output order is
  unspecified.
- `Eigen_Decomposition` also returns right eigenvectors as the columns of a
  row-major `complex_matrix`. For a defective matrix, ordinary eigenvectors
  may be linearly dependent.
- `Jordan_Form` returns a complex Jordan matrix `J` and a generalized
  eigenvector basis `P` satisfying `A P ≈ P J`. Jordan block sizes are
  sensitive to rounding and the rank tolerance. The function can return
  failure when it cannot verify a numerical basis.
- `SS_Poles` returns the eigenvalues of the state matrix `A` for either
  model type, including modes hidden in the transfer matrix of a nonminimal
  realization. Allocate one `Complex` per state.

The spectral functions return `true` on success and leave their outputs
unchanged on failure. Complex outputs use the library's existing
single-precision `Complex` type.
