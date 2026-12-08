# SS_model_C

Matrix and state-space functions for real, continuous- or discrete-time
linear systems. The same sources compile in C99 and C++11 and link
with the standard C runtime and math library.

## Build and test

Run the target for your compiler mode from the repository directory.

| Compiler mode | Full test suite | Core suite without spectral routines |
| --- | --- | --- |
| C99 | `make test` | `make test-core` |
| C++11 | `make test-cpp` | `make test-core-cpp` |

Run the separate CSMPC test with `make test-control` for C99 or
`make test-control-cpp` for C++11.

The runner prints results for each test group. It reports the failed check
and exits with a nonzero status on failure.

The source files use the `.cpp` extension. For C99, the Makefile uses
`cc -x c -std=c99`. For C++11, it uses `c++ -std=c++11`. The public
headers provide C linkage in C++ mode so a C++ application can call a
library compiled as C.

## Spectral functions

`matrix.h` declares the spectral functions. Their implementations and complex
matrix storage helpers are in `ComplexMatrix.cpp`. The spectral routines
use a shifted QR eigensolver and Jacobi singular-value iteration.
They have no LAPACK, BLAS, or Fortran link dependency.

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
unchanged on failure, including when an iteration fails to converge.
Complex outputs use the single-precision `Complex` type.

Initialize each `complex_matrix` output with `{0}` before its first use. The
functions replace its contents on success. Release it with
`Free_Complex_Matrix(&result)` when done. Each matrix owns its data pointer.

The fixed-capacity state-space functions use the `_Simple` suffix. Pass
`SS_CONTINUOUS` or `SS_DISCRETE` to choose the time domain for a step.

## Continuous-set model predictive control

`SS_Discretize_ZOH` converts a continuous `SS_Model` to a discrete model for
a sample period in seconds. The calculation holds the input constant over
each sample and supports singular state matrices.

`CSMPC_Init` takes a discrete `SS_Model`, the prediction and control
horizons, and the state and input weights. Pass `Hx`, `Hu`, and `h` to
impose `Hx*x[k+i+1] + Hu*u[k+i] <= h` at each prediction step. Pass three
null pointers for an unconstrained problem. The controller stores the
prediction and condensed QP matrices from slides 13–23 of `mpc2.pdf`.
Inputs beyond the control horizon are set to zero in the prediction.

Call `CSMPC_Solve` for the current state, apply the first input vector from
the returned sequence, and repeat at the next sample. The condensed Hessian
must be positive definite. An infeasible or unsuccessful solve returns a
status and preserves the caller's input sequence. Release the controller
with `CSMPC_Free`.

`test_SS_Model_Control.cpp` exercises the RCRC example from `MPCCSMPC.m`.
It uses the supplied reference-state augmentation, weights, constraints,
horizons, and sample periods.

## Microcontroller integration

Select C99 or C++11 mode for the library sources. To compile the `.cpp`
files in C99 mode with GCC or Clang, use `-x c -std=c99`. Keep
`test_SS_Model.cpp` in the host test build. It supplies its own `main`
and uses standard I/O.

Complex numbers use ordinary structs with real and imaginary fields. The
full library needs a C math library and a heap. The runtime function
declarations used by the library are in `SS_Port.h`. The fixed-capacity model
stores its coefficients in arrays, while state evaluation and stepping
allocate temporary buffers. The spectral routines also allocate workspace
for their iterations. Check memory and timing on the target before using
these routines in a control loop.

For state-space evaluation and stepping without the spectral routines,
compile `SS_Model.cpp`, `matrix.cpp`, and `Complex.cpp` with
`-DSS_MODEL_ENABLE_POLES=0` and link the C math library.
