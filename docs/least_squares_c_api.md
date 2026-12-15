# Nonlinear least-squares interfaces

The generated adapters call the existing native implementations in
[`least_squares.f90`](../src/optimize/least_squares.f90). They cover both
`least_squares` overloads, `leastsq`, and `curve_fit`. Numerical defaults,
validation, termination codes and covariance rules come from those implementations.
An adapter status of zero means the result was transferred successfully; inspect
the result's native `status`, `success` and `message` for numerical convergence.

The configuration preserves all 24 arguments of each `least_squares` overload,
11 arguments of `leastsq` and 21 arguments of `curve_fit`. Optional callbacks and
arrays retain native absence. A present empty array remains present and receives
native validation. Both least-squares overloads include analytic Jacobians,
Jacobian/transposed-Jacobian products, custom robust losses, complex-step residuals,
iteration-stop predicates and a logical sparsity mask. Curve fitting includes
analytic and complex-step model callbacks, observation errors and covariance scaling.

## Python

The convenience facade is `api.optimize.least_squares`, where `api` is the usual
SciFort API instance. For example:

```python
import numpy as np

fit = api.optimize.least_squares.least_squares(
    lambda p: p[0] + p[1] * np.arange(3.0) - [1.0, 3.0, 5.0],
    [0.0, 0.0],
    3,
    x_scale="jac",
)
print(fit.x, fit.cost, fit.status, fit.message)
```

`m`, the residual count, is explicit for `least_squares` and `leastsq`. The facade
does not make an extra residual call to infer it. `x_scale=None` or a numeric vector
selects the numeric-scale overload; `x_scale="jac"` selects the Jacobian-scale
overload. Character selectors are case-insensitive. Other keyword arguments retain
their native names. `leastsq` and `curve_fit` are methods on the same facade.

Callbacks receive read-only borrowed NumPy arrays and must return outputs with the
declared shapes. An iteration callback receives `(x, fvec, cost, nit, nfev)`, with
ordinary Python scalar cost and counts, and returns a boolean: true requests a
numerical stop. Custom losses return three arrays `(rho0, rho1, rho2)` with the
same length as their input. Model Jacobians have shape `(m,n)`. Complex-step model
callbacks receive real observations and complex parameters. The facade accepts
boolean sparsity masks; the generated low-level interface uses integer zero/one entries.

The facade copies every native numeric/logical field and the complete trimmed
message, plus the method for `least_squares`. Returned arrays are read-only and
independent of the private native result owner, which is closed before return.
Python exceptions retain their identity, including exceptions from iteration
callbacks; the invocation's result is discarded on a foreign callback failure.

## C

The generated headers are
[`scifort_generated_least_squares_ownership.h`](../include/scifort_generated_least_squares_ownership.h),
[`scifort_generated_least_squares_solvers.h`](../include/scifort_generated_least_squares_solvers.h), and
[`scifort_generated_least_squares_results.h`](../include/scifort_generated_least_squares_results.h).

Create an opaque owner for the appropriate native result type, call a solver with
that owner as destination, copy its fields, then destroy it. The owner must remain
valid and must not be mutated or destroyed during callbacks. Independent calls use
independent owners and callback contexts. The C API exposes no native record,
logical, allocatable-array or descriptor layout. Multidimensional buffers use
column-major order. Follow the generated header's exact extents, non-NULL buffer
and non-aliasing requirements, including zero-length calls.

Array/text getters take caller-owned capacity and return required extents. A
zero-capacity query can return status 9 while reporting the necessary dimensions;
allocate the buffer and repeat. Numerical nonconvergence remains transferable.
Checked adapter allocation/callback failures return status 8, and invalid transport values return
status 9, preserving the previous destination. Native numerical failures retain
their own diagnostics in a successfully transferred result.

The stop callback transports its scalar inputs as length-one arrays and its
decision as an integer array of length one: zero continues and one stops. Its C
return code reports transport failure separately. The forwarding layer captures
the first foreign error before committing an owned result and suppresses later
foreign callback invocations. A failed stop callback requests native unwinding;
it does not publish a successful numerical stop.

## Generation and validation

Project policies live under `bindings/cabi_config/forwarding/least_squares_*.json`
and `bindings/cabi_config/least_squares_*.json`. They use the project-independent
generator; `src/c_api/least_squares_support.f90` only transfers returned diagnostics
and text. No numerical implementation is copied into the generator or facade.

`bindings/python/tests/test_least_squares_c_api.py` compares all result fields with
direct native references, and covers stop decisions, callback-error rollback,
sparsity encodings, empty optional arrays, reentry and independent threads.
