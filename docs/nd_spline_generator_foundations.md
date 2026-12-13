# Generator foundations for ND spline interfaces

The next integration batch covers the 65 public numerical overloads in
[signal_spline_nd.f90](../src/signal_spline_nd.f90). It remains in progress.
These generator changes do not themselves establish C/Python coverage of those
65 methods or change the native numerical implementation.

Two required capabilities are implemented in the project-independent tool:

- [Independent rank dispatch](../tools/cabi_generator/forward_independent_ranks.py):
  related-rank result/derivative arrays plus an independently ranked source.
  Internal Fortran helpers avoid Cartesian growth in generated native calls;
  C receives ordinary flat buffers and shape vectors.
- [Array subroutine callbacks](../tools/cabi_generator/forward_array_subroutines.py):
  synchronous integer-coordinate inputs with independently shaped real/complex
  outputs. Integer buffers use C `int`, with a default-integer-kind guard.
  Python receives independent read-only integer copies. Existing exception and
  output-publication contracts are retained.

The [tool guide](../tools/cabi_generator/README.md) documents the configuration,
including explicit omission of private internal implementations during interface
parsing. Public declarations and physical source spans remain unchanged. The
compiler always reads the original complete Fortran source.

## Verification

Validation uses GNU Fortran 17.0.0 20261129 (experimental) on Windows. Independent
fixtures compile checked (`-O0 -g -fcheck=all -fbacktrace -ftrapv`) and optimized
(`-O3`) Fortran, with implicit-interface errors, plus C11/C++11 and Python clients.
Fortran 2018 is selected for rank-dispatch fixtures; the fixed-rank callback
fixture also compiles as Fortran 2008.

The tests cover all 240 combinations of source ranks 0..15 and destination
ranks 0..14, related derivative ranks, optional arrays, empty inputs, invalid
ranks/products, strict public-interface parsing and source spans. Combined
coordinate callbacks exercise all 225 source/destination rank pairs in 1..15,
independent callback output lengths, protected outputs, errors and concurrency.
The earlier multiple-array/status/function-result callback protocols and
optional rank dispatch also pass their focused regression tests.

Commands used, from CMD (run the long unittest commands as single lines):

```bat
set PYTHONPATH=tools\cabi_generator;tools\cabi_generator\tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_independent_rank_dispatch.IndependentRankTests test_audit_parser test_optional_rank_dispatch.OptionalRankDispatchTests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest test_integer_array_callbacks.IntegerCallbackTests test_multi_array_callbacks.MultiArrayCallbackTests test_callback_native_status.CallbackNativeStatusTests test_forward_array_functions.ForwardArrayFunctionTests test_forward_allocated_callbacks.ForwardAllocatedCallbackTests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest test_integer_array_callbacks.IntegerCallbackTests.test_callbacks_with_independent_rank_dispatch -v
```

The tests added during review also check individual parent-procedure opt-in,
named END statements, invalid parsing policies and unchanged public syntax.
The production Python runtime is regenerated from the same tool template;
existing generated C/Fortran files and Python method definitions are unchanged.
Generation and reproducibility checking pass for all 2,863 artifacts, and all
1,525 build-plan source hashes match the current files.
The existing wavelet interfaces additionally pass seven production test groups
in each build profile, including C/C++ callback clients and concurrent/reentrant
calls, using:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_wavelet_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_wavelet_c_api -v
```

Regenerate and verify the complete interface pipeline with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --timing
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check --timing
```

No full `fpm test` run is needed for these isolated generator changes; native
numerical source is unchanged. The complete ND-spline integration will require
native/C/Python numerical comparisons and its own focused dependency tests.

## Numerical integration

The [ND-spline integration](nd_spline_c_api.md) now registers all 65 numerical
overloads, shared plan ownership, tensor-coordinate serialization and Python
conventions. Its focused tests exercise every overload, native regressions,
SciPy comparisons, closed-form derivatives and C/C++ clients. The long-name
limitation affecting four derivative overloads is resolved by deterministic
compact aliases, tested through the full 63-character native-name limit.
Existing public C symbols and Python signatures remain compatibility contracts.
The integration generates 2,879 production artifacts and a 1,535-source build
plan. All 65 numerical overloads are exercised, with 11 focused test groups
passing in checked and optimized builds and nine production Python integration
groups passing in each profile. Native arithmetic is unchanged; 649 existing
nonaggregate headers, 615 existing Python classes/specifications and 5,874
method signatures are preserved.
