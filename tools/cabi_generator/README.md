# C ABI generator prototype

## Conditional C extent ceilings

`conditional_dimension_maxima` applies dimension ceilings only for explicitly
reviewed scalar selections. Each rule has nonempty `when` and `maxima` objects:

```json
"conditional_dimension_maxima": [
  {"when": {"has_method": [0]}, "maxima": {"n": 4}},
  {"when": {"has_method": [1], "method": [1]}, "maxima": {"n": 4}}
]
```

Conditions are conjunctions of scalar C-int membership tests. Presence flags use
zero/one, and enum selectors use their reviewed codes. A presence-controlled
optional scalar may select a rule only when the same rule explicitly requires its
presence flag to equal one. Thus an ignored placeholder cannot change the bound.
Ceilings reference declared dimensions and lie between their minimum and C-int
maximum. No policy text is evaluated as code. Applicable rules all enforce their
ceilings before native execution and leave caller outputs unchanged on rejection.
Other method selections retain their existing extent ranges.

These executable policies are separate from the shape documentation prototype's
prose-only `@when` notes. Headers and coverage records report the exact reviewed
conditions. `test_conditional_dimension_maxima.py` validates schema rejection,
absent/present selections, ignored placeholders, boundary/longer vectors and
concurrent calls through checked/O3 C11, C++11 and Python clients.

## Solver callbacks borrowing native operators

`signature: "two_operators_and_vector_to_vector"` reviews a synchronous native
subroutine with, in order: two procedure arguments, a read-only real RHS vector,
a real tolerance, a default-integer budget, a real output vector, a default-logical
numerical outcome and a separate default-integer transport outcome. Name the last
dummy with `native_status_argument`. Both operators must have a locally reviewed
abstract interface accepting a real input vector, same-length real output vector
and default-logical numerical outcome. Scalar/array intents and kinds are checked.
The current protocol supports square binary64 vector operators.

The C callback receives each operator as a function pointer plus opaque context,
followed by RHS length/data, tolerance, budget, solution length/data, an integer
numerical-outcome slot and the consuming project's context. The operator ABI is:

```c
int apply(int n, const double *x, int m, double *y, int *ok, void *context);
```

Operator lengths must match the enclosing RHS, and buffers must be non-NULL,
including empty calls. Input/output buffers and the outcome slot must not overlap.
A normal numerical outcome uses return code zero and
`*ok` equal to zero or one. Numerical false returns a zero-filled operator output.
Invalid lengths latch the configured transport failure for the enclosing callback,
skip later operator work and preserve caller buffers. The C caller must not forge,
inspect or retain operator contexts. It must serialize operator uses and finish
worker calls before returning. No descriptor, native procedure-pointer layout or
logical representation crosses C. Contexts and procedure pointers belong to that
invocation; the module contains definitions and a private interoperable trampoline,
with no saved mutable state or stable C binding label for the trampoline.

Python callbacks receive `(operator1, operator2, rhs, tolerance, budget)` and return
`(solution, success)`, with a real vector and an actual boolean. Calling a borrowed
operator returns `(read_only_values, success)`. RHS values are read-only copies.
Operators share a per-callback reentrant lock, and expiration waits for active
operator work. Retaining an operator, including a shallow copy, cannot extend its
lifetime: later calls raise `RuntimeError` before accessing native storage. This
guard is provided by Python; C lifetime violations remain caller errors. Exceptions
retain their identity and solution conversion is staged before publication.

For an original native solver callback without a transport argument, use forwarding
`mode: "nested_operator_solver_subroutine"`, `capture_status: true`, the reviewed
source/module/interface identity and `lifetime: "call"`. Explicitly preserve or
promote optional callbacks. The generated paired interface is
`forward_nested_operator_callbacks.PAIRED`; its C policy uses the signature above
and `native_status_argument: "fb_native_status"`. The original numerical signature
is unchanged. Transport errors are captured before owned-result completion and
replacement; numerical false can still publish its returned diagnostics.

The two independent fixtures `test_nested_operator_callbacks.py` and
`test_forward_nested_operator_callbacks.py` compile checked/O3 C11, C++11 and Python
clients. They verify optional absence, borrowed operator invocation, numerical
false, invalid dimensions/flags, exact exceptions, escaped/shallow-copied operators,
empty vectors, nested calls, foreign worker threads, independent concurrent calls
and ordinary/owned output rollback. Local validation used GNU Fortran 16.2.0 and
GNU Fortran 17.0.0 20261129; other compiler integrations are not claimed.

## Read-only array notifications

`arrays_to_arrays` also accepts signatures consisting entirely of input arrays,
such as an accepted-iterate notification receiving a point and its residual.
At least one input remains required; the existing two-to-eight argument limit
and reviewed numeric categories/ranks still apply. C callbacks receive const
array pointers and return zero for success. Python notifications receive copied,
read-only arrays and must return `None`.

Use `array_subroutine` forwarding with `capture_status: true` to retain an
original native notification signature while capturing foreign failures before
owned-result publication. Required and explicitly preserved/promoted optional
notifications follow the same presence and lifetime rules as mapping callbacks.
The paired interface has no synthetic numerical output; only its separate native
transport status is added. Notifications and contexts must not escape the call.

`test_forward_array_notifications.py` checks required/optional presence,
read-only input, exact exceptions, rejected non-`None` returns, result rollback,
empty arrays, nesting and independent threads through checked/O3 C11, C++11 and
Python clients.

## Numerical logical status in array callbacks

`mode: "array_logical_status_subroutine"` reviews native numeric array arguments
followed by a required default-logical scalar `intent(out)` outcome. Set
`logical_status_argument` to that native dummy name and `capture_status: true`.
Use the usual reviewed source/module/interface identity and call lifetime, and
explicitly preserve or promote optional callbacks. Data arrays retain their
reviewed real, complex or integer category, rank one through three and intent.

The paired interface adds an integer output array of length one for the numerical
outcome, followed by the separate integer transport status. The C manifest uses
`arrays_to_arrays`, `native_status_argument: "fb_native_status"`, the helper's
`interface_name(rule)` and `transport_arguments(rule)`. C fills the extra `int`
element with zero for false or one for true. Python returns the ordinary output
array(s) followed by an integer array of shape `(1,)`. Native logical storage
never crosses the ABI.

False is a normal numerical outcome: it does not set captured transport failure
or prevent publication of a returned failure diagnostic record. A nonzero C
callback return or Python exception captures transport failure and preserves the
previous owned result. A flag other than zero/one is invalid transport, mapped to
the forwarding module's `invalid_status`, with the same rollback. Subsequent
foreign callbacks are suppressed after either transport failure.

`test_forward_logical_status_callbacks.py` checks true, false, malformed flags,
required/optional callback presence, exact exceptions, rollback, empties, nesting
and independent threads through checked/O3 C11, C++11 and Python clients.

## Exact integer array callback outputs

The existing `arrays_to_arrays` callback signature accepts `category: "integer"`
for output arrays as well as inputs, at reviewed ranks one through three.
The C callback fills signed `int` elements; the native paired interface uses
default integers, checked by compilation against the interoperable callback.
On callback failure, internal integer buffers are cleared to zero while the
ordinary caller-output transaction remains unchanged.

Python callbacks must return integer arrays with the requested shapes. Floats,
booleans, complex values and values outside `numpy.intc` bounds are rejected;
validation precedes conversion, so large unsigned integers cannot wrap silently.
Every output is staged before any output buffer is updated. Endian and strided
arrays are copied in Fortran order. Empty integer outputs still require an integer
dtype. `test_integer_array_callback_outputs.py` verifies exact endpoints,
invalid categories/ranges, mixed-output rollback, callback exceptions, empty
results, nesting and threads through checked/O3 C11, C++11 and Python clients.

## Mixed scalar/array predicates

`mode: "numeric_predicate"` reviews a non-pure default-logical function with
an explicit result and one to seven read-only real/integer inputs. Each reviewed
`arguments` record names `category`, `rank` (zero through three) and `intent: "in"`.
The original abstract interface is checked against those records. Scalars travel
as length-one arrays in the paired `arrays_to_arrays` callback; arrays keep their
rank. A final integer array of length one carries zero for false or one for true.
No native logical representation crosses the C boundary.

Rules require `capture_status: true`, `lifetime: "call"` and an explicit boolean
`failure_result`. That last choice belongs to the consuming project: for example,
a stop predicate can return true after a foreign failure while native execution
unwinds. The first foreign error is captured before an owned-result commit, and
later foreign callbacks are suppressed. A malformed decision returns the configured
invalid status. A valid true/false numerical result remains distinct from a
transport failure. Optional callbacks require either `preserve_optional: true` or
`promote_optional: true`, as for the other captured callback modes.

Use `forward_numeric_predicates.interface_name(rule)` and
`transport_arguments(rule)` for the paired interface and C callback records.
`test_forward_numeric_predicates.py` checks scalar packing, numerical stops,
invalid decisions, exact Python exceptions, owned-result rollback, nesting and
threads through checked/O3 C11, C++11 and Python clients.

## Optional array snapshots with captured callbacks

`copy_optional_arrays: {"allocation_status": 8}` may accompany reviewed
`callback_adapters` when every callback opts into `capture_status: true`.
Each present read-only numeric array is copied once into an invocation-local
allocatable; an absent array remains unallocated, preserving native optional
absence. Present empty arrays remain present. This uses one native call rather
than branching over every combination of optional arrays. Allocation failure
returns before native execution; callback failures retain the existing first-error
capture and owned-result rollback. Runtime-rank dispatch and polymorphic inputs
remain outside this combination.

Reviewed `logical_array_inputs` may coexist with these numeric snapshots. Their
separate decoder validates each integer encoding before native execution and
creates an invocation-local logical array only when present. Absent and present
empty masks retain their distinct native meanings. At least one optional numeric
array is required by `copy_optional_arrays`; the logical decoder works independently.

`test_optional_array_callback_copies.py` checks all 64 presence masks for six
independent arrays of ranks one through three, including present empty arrays,
optional/required callbacks, rollback, exact exceptions, nesting and independent
threads, plus checked/O3 C11, C++11 and Python clients. Each presence mask is tested
with an absent, present empty and present nonempty logical mask; invalid encodings
leave the owned result unchanged and do not invoke the foreign callback.

## Captured callback status before owned-result commit

An `array_subroutine` callback rule may set `capture_status: true` when the
original native callback has no status argument. The generated paired interface
adds a trailing default-integer `fb_native_status`. Its C callback policy uses
`native_status_argument: "fb_native_status"`, the generated interface name ending
in `_status`, and the existing positive `error_status`. The external C callback
still returns its ordinary integer outcome; the C adapter fills the paired
Fortran status. Python callbacks return values or raise as before.

The forwarding adapter retains the original native signature. It records the
first callback failure in invocation-local state and suppresses subsequent
foreign callbacks. Native output arrays are initialized to zero before calls and
reset on failure; they are discarded with the failed operation. The provider may
continue internally until it returns. The bridge tests the captured status before
completion checks and any owned-result replacement. `owned_result` entries with
adapted callbacks require this explicit capture review for every callback.

`capture_status` is mutually exclusive with `native_status_argument` in the
forwarding rule: the latter already describes a status in the original native
interface. Optional callbacks retain the existing `preserve_optional: true` or
`promote_optional: true` review. Captured `vector_reduction` callbacks also support
these presence rules, require reviewed non-pure callbacks, and use a paired array
output of length one before returning the scalar to the native provider.

These rules preserve ordinary numerical failure records according to the
consuming project's completion policy; they do not equate convergence with
transport success. The caller must retain a live owned-result destination
throughout the operation and must not close or mutate it from a callback.
Snapshot input owners retain their separate documented lifetime rules.

`test_forward_captured_array_status.py` and
`test_forward_captured_reduction_status.py` compile independent real callback
fixtures in checked and optimized Fortran/C11/C++11/Python builds. They verify
unchanged owned values after callback failure, absence and promotion, exact Python
exception identity, short-circuiting, empty inputs, nesting and threaded calls.

## Reviewed C extent ceilings

An explicit-array entry can set `dimension_maxima` to a nonempty mapping of its
C dimension names to inclusive upper bounds. Bounds must be C integers at least
as large as the configured minimum; unknown dimensions, booleans and bounds
excluding a fixed native input extent are rejected. No ceiling is inferred.

The C adapter checks ceilings before native execution or output allocation and
preserves caller outputs on rejection. Headers and coverage records publish the
bounds. Generated Python classes validate them before allocating output buffers.
A minimum and maximum with the same value can enforce a required matrix width.
Use reviewed workspace/index arithmetic to choose ceilings; this policy limits
individual dimensions and does not imply a bound on every shape product.

## Preserving optional array callbacks

An `array_subroutine` callback rule can set `preserve_optional: true` when the
native procedure dummy is optional. Its generated forwarding dummy remains
optional, and an absent callback reaches the provider as absent. Review the
corresponding C manifest `nullable_callbacks` separately to expose NULL and
Python `None`. The original array argument ranks, types and intents are checked
as for required callbacks; the native interface is not rewritten.

`preserve_optional` and `promote_optional` are mutually exclusive opt-in rules.
The existing promotion rule continues to require a callback at the forwarding
boundary. Neither rule is permitted on a required native dummy, and an optional
native callback with neither rule is rejected. Callback error handling, borrowed
buffer lifetime, output staging and per-call state retain their existing contracts.

## Iteration-record stopping callbacks

A synchronous native callback of the form `subroutine observer(state,stop)` can
use `callback_adapters` mode `record_stop_subroutine`. Its first argument must be
a public scalar value record with `intent(in)` and its second a default logical
scalar with `intent(out)`. Review the complete record layout explicitly:

```json
"callback_adapters": {
  "callback": {
    "source": "native.f90", "module": "callback_types",
    "interface": "observer", "mode": "record_stop_subroutine",
    "lifetime": "call",
    "record": {
      "source": "native.f90", "module": "record_types", "type": "packet",
      "real_fields": ["x", "width"],
      "integer_fields": ["iteration", "code"],
      "logical_fields": {"done": {"false": 0, "true": 1}}
    }
  }
}
```

Every component must appear exactly once. Supported fields are scalar real values
of the configured working kind, default integers and explicitly encoded default
logicals. Pointer/allocatable fields, arrays, private components, inheritance and
type-bound procedures are rejected. The generator resolves imported callback and
record type aliases and verifies the declarations against the policy.

The forwarding interface packs real fields into one borrowed read-only vector
and integer fields followed by encoded logical fields into another. It requests
a real output vector of length one: zero means continue and one means stop.
Other values, including NaN and infinity, return the configured invalid status.
This representation reuses the C manifest's `arrays_to_arrays` callback transport
with argument records `real/in/rank 1`, `integer/in/rank 1`, `real/out/rank 1`.
Set `native_status_argument` to `fb_native_status` and review a positive callback
`error_status`. Interface names are derived deterministically from the reviewed
policy; inspect the generated forwarding declaration when configuring the C
manifest. No native record layout crosses the C boundary.

A nonzero callback transport status stops iteration and propagates failure.
Python exceptions retain their identity and are raised after Fortran returns.
The native solver's own result/status remains distinct from adapter failure.
Optional callbacks preserve absence; the C manifest must separately review
`nullable_callbacks` to expose NULL and Python `None`. State is local to each
recursive call, supporting nested and concurrent invocations. Callbacks and
borrowed vector storage must never be retained after the call.

## Native flat-grid shape metadata

A `flat_shape_inputs` entry can validate a required native shape vector against
one extent of a required numeric input array before invoking the provider:

```json
"flat_shape_inputs": {
  "points": {
    "shape": "grid_shape", "axis": 1,
    "minimum_rank": 0, "maximum_rank": 32,
    "maximum_nonzero_product": 2147483647
  }
}
```

Both arguments already belong to the native procedure. `grid_shape` must be a
required default-integer input vector; `points` must be a required numeric input
array with a fixed rank and the selected one-based axis. The generator checks
the metadata length interval, nonnegative extents and agreement between their
product and `size(points,axis)`, including a scalar grid (empty shape, product
one) and empty grids. It also checks descriptor byte-stride representability.
Metadata length can exceed fifteen: this policy describes a flat grid and does
not reconstruct an array descriptor of that rank. Actual assumed-rank input
reconstruction retains the separate Fortran rank limit of fifteen.

The optional `maximum_nonzero_product` rule bounds the product of `max(1,extent)`
by an explicitly reviewed positive default-integer limit. Division guards each
multiplication, so neither zero extents nor invalid large grids can hide an
intermediate overflow. Use it only when the native implementation has that
arithmetic constraint. The same rule is available per `optional_rank_inputs`
member, where it is applied only to present inputs. It does not infer broadcasting
rules. Existing buffer and error contracts apply when validation returns the
configured adapter status before the native call.

## Independently ranked optional input arrays

The `optional_rank_inputs` entry policy preserves absence and independently
selected ranks when a native procedure has optional numeric assumed-rank inputs:

```json
"optional_rank_inputs": {
  "lower": {"shape": "lower_shape", "minimum_rank": 0, "maximum_rank": 15},
  "upper": {"shape": "upper_shape", "minimum_rank": 0, "maximum_rank": 15}
}
```

Review every native assumed-rank input in this mapping, with at most six entries.
Each must be optional `intent(in)` with the configured real/complex kind or
default integer type. Other fixed-rank arguments, scalar callbacks and reviewed
record results can coexist. This policy does not combine with `ranks`,
`rank_dispatch`, argument aliases or copied/encoded optional-array policies.
No required runtime-rank anchor or common rank among the optional inputs is
needed. Shape-argument names must be unique and must not shadow native arguments.
Array-result functions are rejected with this policy: GNU 16/17 can
read unused or missing descriptor dimensions while preparing their result
specification, before entering the function. Use a reviewed native subroutine
entry for that functionality. Scalar function results retain their ordinary
forwarding rules. An `output_record` can review a required rank-one allocatable
`intent(out)` record array with `array_size` and the ordinary per-field capacity
rules. The native subroutine controls allocation and defines empty results.

Each native array becomes a presence-controlled flat buffer plus a required
integer shape vector. Review those arrays and their dimension names in `shapes`
and `argument_docs`. The buffer uses Fortran element order. An empty shape vector
represents a scalar and requires one element when present. Zero extents represent
present empty arrays. The bridge checks the reviewed rank interval, nonnegative
extents, exact flat element count and descriptor-stride representability before
calling native code. An absent buffer stays absent; its shape metadata is ignored.
The generator restores native descriptors but does not implement or infer the
provider's broadcasting rules.

The C manifest must review `native_array_attributes` as `contiguous` and `target`
for these flat buffers, plus its ordinary `optional_arrays` presence flags. Its
`omit_internal_implementations` list must include the forwarding procedure,
because its internal helpers use native assumed-rank declarations. These helpers
are compiled from their original generated source; interface inspection does not
rewrite the numerical provider. A Python `dimension_defaults` value of zero can
represent the missing flat buffer without conflating absence with present empties.

One helper per input selects its native rank and forwards earlier optional
descriptors. The final call omits absent inputs explicitly; at most six optional
arrays in total are supported. This factors rank selection instead of emitting a
Cartesian product of all rank combinations. Buffer views and callback state belong to the current
recursive call; no saved pointers or global mutable state are added.

## Record arrays with per-lane status and logical fields

A native function returning a rank-one array of public value records
can expose its individual numerical statuses without an aggregate native status
argument. Review `"status": null`, `"transport_status": true`, and an
`array_size` output in `result_record`. Every record component, including its
per-lane status, must still have a `fields` mapping. For example:

```json
"status": null,
"transport_status": true,
"array_size": "used",
"field_encodings": {
  "success": {"false": 0, "true": 1}
}
```

The same projection can review a required rank-one allocatable `intent(out)`
record array from a native subroutine. Use `output_record` instead of
`result_record` and add `"argument": "records"` for the native output dummy.
Its allocation and capacity checks match allocated function results. An
unallocated subroutine output is valid Fortran, but returns the configured
transport error; return an allocated empty array for a successful empty result.

By default this opt-in requires an allocatable rank-one record-array result and no native
argument matching the configured adapter status. It cannot suppress an existing
native completion argument or replace a record's scalar `status_output` policy.
The adapter status reports transport/projection errors. It is zero when the
allocated result and all caller capacities are valid, even when some or all
per-lane numerical status values indicate failure. The generator does not
interpret or aggregate those numerical codes.

Scalar default-logical components can be projected into integer output vectors
using reviewed distinct signed 32-bit false/true codes. Every numeric and
logical vector has its own checked capacity. All capacities are validated before
any record data is published; a short capacity returns the configured adapter
error and the required `used` count. Forwarding data outputs are initialized;
the existing C adapter's staged complex buffers remain unchanged on failure.
Allocated empty results are valid. The native provider must return an allocated,
defined function result, including on paths that represent an empty result;
an unallocated function result violates the language contract and is outside
the adapter's portable error guarantees. See the
[NAG allocatable function-result documentation](https://support.nag.com/nagware/np/r71_doc/nag_f2003.html).
Non-unit native record-array lower bounds do not change output order.

Record arrays remain restricted to scalar numeric components and explicitly
encoded scalar logical components. Text encodings, allocated components and
owned nested records inside a record array require separate reviewed support.
Native record layouts and Fortran logical representations never cross the C ABI.

For an automatic record-array result declared with exact extent `size(x)` or
`size(x,1)` for a vector, or `size(x,1),...,size(x,r)` for rank `r`, add
`"automatic_array": {"argument": "x"}` to the same record policy. The extent
argument must be a required numeric input array declared with assumed shape
and `intent(in)`, of rank one through fifteen. The generator checks every result
extent in axis order against that input. Arbitrary expressions, optional extent
inputs, fixed literal extents, changed axis orders and rank changes are rejected.
Each scalar component is returned in a flat vector in Fortran element order
(first index varies fastest); the input shape also determines the result shape.
No native record layout or descriptor crosses the ABI. Every field retains its
independently checked caller capacity and the `array_size` output reports the
total record count, including zero when any input extent is empty. Native
per-lane numerical failures remain separate from transport errors. This policy
does not add runtime-rank dispatch or infer native broadcasting rules.

## Scalar function callback forwarding

For a native `procedure(interface)` taking one working-kind real scalar and
returning a real scalar, a forwarding entry can review the interface explicitly:

```json
"callback_adapters": {
  "f": {
    "source": "src/solver.f90",
    "module": "solver_callbacks",
    "interface": "scalar_function",
    "category": "real",
    "rank": 0,
    "lifetime": "call",
    "mode": "scalar_function"
  }
}
```

The provider can be local or explicitly imported, including an import alias.
The generator checks the exact abstract interface: one `intent(in)` scalar,
a separately declared real result of the configured kind, and no purity or
procedure-pointer ownership. Numerical bodies are not rewritten.

The forwarding bridge declares `fb_scalar_real_function`, which the C manifest
can select with a `real_to_real` callback rule and a caller context. Add optional
function names to the C policy's `nullable_callbacks` list to preserve absence:
a null C function pointer or Python `None` is passed as an absent native dummy.
Required null callbacks retain the configured adapter-error behavior.

Optional callbacks are captured in explicitly typed local procedure pointers,
initialized with `nullify`; no saved pointer or global callback state is added.
The functions are borrowed until return. Existing callback exception handling,
caller contexts, ownership restrictions and publication rules still apply.
Derivative names and solver policies belong in the consuming project.

## Logical and text fields in scalar record results

A reviewed `result_record` can encode scalar default-logical and fixed-length
character components as default-integer outputs. Every non-status component
still needs a `fields` entry. Add a `field_encodings` mapping alongside it:

```json
"field_encodings": {
  "converged": {"false": 0, "true": 1},
  "method": {"choices": {"bisect": 1, "brentq": 2}}
}
```

Logical codes must be distinct signed 32-bit integers. Text choices must be
distinct printable ASCII strings without trailing blanks, fit the
native fixed length, and map to distinct signed 32-bit integers. Comparison
uses `trim` and preserves case. An explicit empty-string choice represents an
all-blank record field. These rules are consuming-project policies;
the generator does not infer solver names, success states or numerical codes.

The bridge validates every selected text value and every result capacity before
publishing field data. An unknown text value returns the configured invalid
status with initialized outputs; it is never mapped to a guessed code. Native
record storage and logical representation stay inside Fortran. Numeric fields
keep their existing contracts. Encodings support scalar fields of scalar record
results and the scalar logical fields of record arrays described above. Text
fields in record arrays and allocated logical/text fields require separate
reviewed support. Omitting an encoding does not silently drop a field.

By default, the record's integer `status` field retains its existing completion
behavior: nonzero status stops result publication. A record policy can instead
set `"status_output": "solver_status"`, using a fresh output name, to copy that
native code alongside all other reviewed fields. In this mode the bridge status
reports transport and validation errors; a zero bridge status can accompany a
negative or positive native solver status. This preserves failure diagnostics,
iteration counts and last iterates. It does not turn numerical failure into
convergence. Capacity and unknown-label failures still prevent field publication.
`status_output` requires a scalar native integer status component and cannot be
combined with `"status": null`.

Compiled regression fixtures exercise C11, C++11 and generated Python in checked
and optimized profiles, including unknown-label rollback and concurrent calls.

## Owned allocatable array components

A native allocatable array can use a public component of an existing reviewed
owned value, preserving allocation state without exporting a Fortran descriptor:

```json
"owned_arguments": {
  "history": {
    "type": "workspace",
    "component": "basis",
    "access": "transactional",
    "promote_optional": true
  }
}
```

The native `history` dummy must be an allocatable, deferred-shape array of rank
one through fifteen. `transactional` requires native `intent(inout)`; `read` and
`snapshot` require native `intent(in)`. Its rank, intrinsic category and exact
named-kind provider must match the public allocatable `basis` component of the
configured workspace type. Import aliases of the same kind are accepted. Kind
expressions and procedure-local kind declarations are not evaluated. The existing
value-copy review still excludes pointers, coarrays, finalizers, defined
assignment and unreviewed nested types. Other record components may remain
private. A component name is a single identifier, not a Fortran expression.

The C argument is a required live opaque workspace handle. `promote_optional`
must be explicitly true for an optional native array and omitted for a required
array. An unallocated component remains unallocated on entry to the native call,
and a promoted optional allocatable dummy is present even in that state. This
preserves the distinction between absent, present/unallocated and allocated
empty arrays. No fixed-size allocation is invented by the generator.

Transactional calls stage a deep copy of the whole value and pass its selected
component to the native procedure. Native failures, rejected completions and
short output capacities preserve the original owner, including unrelated private
components. Accepted native completion codes and every result/capacity check
must pass before commit. `read` borrows the component; `snapshot` passes a private
read-only value copy. Existing alias and callback restrictions remain in force.

An entry selecting an absent optional inout array must review that omission:

```json
"omit_optional": {
  "history": {
    "type": "workspace",
    "component": "basis",
    "reason": "This entry selects absent native history."
  }
}
```

The omission reviews the same component/type/rank/kind contract without adding
a C handle. Native `intent(out)` components, ordinary assumed-shape dummies,
fixed-size components and nested component paths are outside this protocol.
The consuming project owns the workspace type, numerical shape constraints,
native completion policy and language-specific facade.

`test_owned_components.py` uses an independent counter with private nested
storage and a public persistent matrix. It checks required/promoted arrays,
unallocated/empty states, resizing, kind aliases and mismatches, privacy,
native-error/capacity rollback, unchanged private fields, read/snapshot access,
explicit absence, null handles and independent concurrent calls through
checked/optimized Fortran and strict C11/C++11/Python clients.

## Array-only Python packages

Python policy `groups` may be an empty object when `array_groups` contains at
least one group. No unrelated scalar provider is required for an object/array
library. A policy still needs a nonempty scalar or array group; malformed group
settings, reserved names and protected-output checks retain their usual rules.
`test_python_array_only.py` verifies the generated API and compiled checked/O3
clients without scalar symbols. Existing scalar-generation and incremental
array-cache regressions cover unchanged mixed-package behavior.

## Pure free-function completion predicates

An owned-result completion, owned-input `object_preconditions` rule or public
numeric-record constructor may select an ordinary free predicate:

```json
{
  "function": {
    "source": "src/value_checks.f90",
    "module": "value_checks",
    "procedure": "valid_value"
  },
  "success": true,
  "failure_status": 1
}
```

This is an alternative to the existing method/component completion rules. Review
the exact source, module and concrete public function. It must be pure (including
an implicitly pure elemental function), have one required ordinary scalar
`type`/`class` argument with only `intent(in)`, and return an ordinary default
logical scalar through an explicit result name. Imported argument-type aliases
are resolved against the owning type's exact provider. Optional or additional
arguments, pointers, coarrays, separate storage attributes, impure functions,
nonlogical/kind-specific/array results, generic-only or private procedures and
unreviewed providers are rejected. Numerical validity remains the consumer's
responsibility; the generator does not infer a predicate or its mathematical rules.

The `success` mapping must be an explicit boolean and `failure_status` a positive
C integer. `success: false` supports predicates that report invalidity. A failed
precondition returns before native execution. Failed result or copied-record
completion preserves the destination, as with method completion. Native-status
and capacity checks retain their existing order and commit rules.

Imports use deterministic private aliases at module scope, shared by repeated
predicate uses. Source signatures are inspected afresh on each review; conflicting
source providers for a module, import collisions and output paths that would
overwrite predicate sources (including ownership-registry outputs) are rejected.
No arbitrary Fortran expression or runtime function pointer is accepted.

`test_free_completion_functions.py` compiles checked/optimized C11, C++11 and
Python clients. It covers aliased provider types, cross-module imports, input
preconditions, result/copy rollback, inverse predicates, empty records, concurrent
independent owners, signature/schema rejection and protected source files.
The focused local checks used GNU Fortran 16.2.0 (MinGW-UCRT r3) and GNU Fortran
17.0.0 20261129 (experimental), with `-std=f2018 -fimplicit-none
-Werror=implicit-interface`, checked `-O0 -g -fcheck=all -fbacktrace -ftrapv` and
optimized `-O3` profiles. Existing completion-code and record-constructor
regressions passed alongside them. For example, from the repository root:

```bat
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "CALLBACK_COMPILER_BIN=C:\gcc16\mingw64\bin"
set "PYTHONPATH=%CD%\build\callback-compiler-runtime;%CD%\tools\cabi_generator;%CD%\tools\cabi_generator\tests"
build\cabi-generator-venv\Scripts\python.exe -m unittest test_free_completion_functions test_owned_completion_codes test_forward_value_constructors test_raw_value_constructors -v
```

The local Windows bootstrap in `build/callback-compiler-runtime` registers the
selected compiler's runtime DLL directory for child Python clients. The generic
fixture also registers its compiler directory explicitly. Select the GNU 17
directory for the corresponding compiler run. These focused generator/client
checks cover this isolated code-generation extension; no numerical code changed,
and the full FPM numerical suite was not rerun for it.

`bindings/python/tests/test_sparse_predicate_codegen.py` provides a consuming
SciFort integration, separate from the generic tool fixtures. It generates an
array-only package and C adapters against the actual `src/sparse.f90` CSR/CSC
types, `valid_csr`/`valid_csc`, dense constructors and dense conversions. Checked
and optimized C11/C++11/Python clients validate copied inputs, capacity counts,
empty matrices, invalid replacements and concurrent independent owners. It uses
the existing native numerical code unchanged. This fixture validates generator
capabilities. The consuming [production sparse core integration](../../docs/sparse_core_c_api.md)
uses these facilities for seven owned record types and 135 C/Python entries;
additional sparse numerical modules remain separate integration work.

The local integration checks used both compiler directories above, with system
Python (NumPy installed) and the optional generator dependencies available:

```bat
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "PYTHONPATH=%CD%\build\cabi-generator-venv\Lib\site-packages;%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_sparse_predicate_codegen -v
```

The fixture skips when fparser is unavailable; ordinary generated-package users
do not need the generator dependency. No other consuming-project integration is
claimed by these generic and SciFort-specific checks.

## Reviewed public numeric record constructors

A forwarding configuration may contain `value_constructors`, alongside or
instead of ordinary entries and properties. Each entry reviews the full public
record and requires `name`, `type`, `destination`, `components`, `completion`,
`description` and `argument_docs`. `type` names an existing owned-type policy.
For example, `components: {"samples": ["rows", "columns"], "weights": ["rows"],
"count": []}` assigns input arguments of those names to all native components.
The ordinary C policy reviews the same dimensions and destination handle.

This initial protocol accepts entirely public, nonparameterized, noninherited
records with default-integer or working-kind real/complex scalar components and
inline deferred-shape allocated arrays of rank 1..15. All components must be
listed. Private, pointer, character, logical, nested-record, fixed-array and
unknown components are rejected. Existing ownership review still rejects
finalizers and defined assignment. The constructor does not relax that review.

The adapter allocates a fresh native record and each array with allocation
status checks, copies input values, evaluates the existing reviewed completion
method/component, and replaces the destination only after success. Inputs are
required and copied, including empty arrays. Reused dimension names require
matching extents, checked even for direct assumed-shape bridge calls. The
destination must already be a live owning box. Failure preserves its previous
value; no descriptors or allocator ownership cross C. Numerical validation and
status policies belong in the consuming configuration/native completion method.

For data records with no numerical completion method, explicitly set
`completion: null`. The generator still reviews every public component, checks
shared dimensions, allocates/copies each field and commits atomically. This
policy accepts the copied data, including empty arrays and nonfinite numeric
values; it does not assert numerical validity. Native consumers must validate
their inputs. Omission of `completion` remains invalid, and null completion is
not enabled for ordinary `owned_result` functions or object preconditions.
`test_raw_value_constructors.py` covers this data-only protocol with checked
and optimized native/C/C++/Python clients, copied fields and schema rejection.

`test_forward_value_constructors.py` covers metadata rejection, all-component
review, copied real/complex arrays, empty extents, invalid completion, failure
preservation and concurrent checked/optimized C/C++/Python clients.

## Owned function results with allocated side outputs

The existing `output_capacity` policy can accompany `owned_result`, without
classifying those allocated arrays as ordinary `side_outputs`. An optional
native allocated output becomes a required capacity-managed bridge output.
Its native allocation is private; required extents are reported before checking
all caller capacities. `owned_result.commit_inputs: true` explicitly includes
transactional owned inputs in the same commit. Native error, completion failure,
insufficient capacity or a required-but-unallocated output preserves both the
destination and transactional inputs. Ordinary scalar side outputs remain
unreadable on error. Probing/retrying may repeat the numerical calculation but
does not advance continuation state until the buffers are adequate.

`test_owned_result_allocated_outputs.py` independently verifies this existing
combination, including optional-state promotion, zero extents, absent-result
policies, alias rejection and checked/optimized C/C++/Python clients.

## Explicit absence of optional mutable objects

For separate stateless and stateful entries, `omit_optional` may map a native
optional `intent(inout)` object to `{"type": "owned_label", "reason": "..."}`.
The label must name a reviewed owner with the exact native type/provider. The
generator applies its ordinary optional-object identity and attribute review,
then omits the actual argument entirely; no temporary state or handle is passed.
This policy preserves native `present(...)` behavior. The stateful entry can
instead use `owned_arguments` with `access: "transactional"` and
`promote_optional: true`. A string reason alone still cannot omit a mutable
object. Numeric outputs, wrong types, pointer/array objects and unknown policies
are rejected. The allocated-output fixture verifies observable stateless absence
and stateful commit behavior through compiled interfaces.

## Borrowed variable-length callback results

`borrowed_vector_function` reviews a native non-pure callback of the form
`function mapping(vector, first, second) result(values)`, with a required
assumed-shape real input vector, two required real scalars and an allocatable
real vector result. The forwarding rule names the exact source/module/interface,
sets `lifetime: "call"`, and sets `promote_optional` to true for an optional native
procedure (false for a required one). The adapted callback is always required;
use a separate native-default entry to preserve optional absence.

The bridge interface is `fb_borrowed_real_vector`. Its C callback policy selects
`signature: "real_vector_and_two_reals_to_allocated_vector"`, a context argument
and a positive `error_status`. The C signature is:

```c
int mapping(int n, const double *input, double first, double second,
            int *count, const double **values, void *context);
```

Return zero with a nonnegative C-int count and contiguous, borrowed binary64
storage. A nonempty result requires a valid pointer; an empty result may use NULL.
Result storage must stay alive through the outer call. The adapter copies it
immediately into a private allocated Fortran result and never frees foreign
storage. Result length is independent of input length; no numerical bound is
inferred. Negative counts, nonempty NULL pointers and nonzero callback status
set the configured call error and skip subsequent foreign callbacks.

Python receives an owned read-only input copy and both scalar values. It returns
a numeric real vector, converted to contiguous native binary64 storage and kept
alive by the call frame. Bad rank/type/length and callback exceptions are deferred
until Fortran returns. Ordinary outputs are protected on callback failure;
caller context side effects cannot be rolled back. Owned native inputs require
the existing `access: "snapshot"` policy, which permits mutation or closure of
the original owner during the callback while its private native copy stays alive.
These forwarding entries cannot simultaneously mutate an owned input or publish
an owned function result. No Fortran procedure/array descriptor or allocator
crosses C.

`test_borrowed_vector_callbacks.py` covers required/promoted callbacks, declaration
rejections, variable/empty/strided/endian results, reused foreign storage,
capacity errors, null/negative results, exception identity, reentry and threads
with checked/optimized Fortran and C11/C++11/Python clients.

## Pure value constructors without a completion channel

An explicitly reviewed `owned_result` may use `"completion": null` when its
native constructor is pure (including implicitly pure elemental functions) and
has only read-only input dummies. The generator examines the original signature,
so omitted/promoted outputs cannot evade this rule. Mutable owned inputs,
`side_outputs` and `commit_inputs` are rejected. Ordinary type-provider and
allocatable-value ownership reviews still apply, including private components.

This policy transfers the returned value without claiming numerical validity.
It suits opaque selector/descriptor constructors whose values are interpreted
and validated by subsequent operations. Impure constructors and functions with
native failure/output channels must retain an explicit completion policy.
Destination type, lifetime, distinct-owner and transactional allocation checks
are unchanged. Transport success is zero after the native function returns.

Read-only default-kind scalar character inputs may also retain a positive
literal native length (for example `character(len=1)`). Configure the ordinary
C `character_inputs` enum; every choice must have exactly that native length.
Optional presence remains independent. Expressions, other character kinds,
arrays and output/ownership attributes are not enabled by this scalar rule.

`test_forward_pure_owned_values.py` checks status-free constructors, optional
fixed-character inputs, nested copied private values, alias/lifetime failures,
threads and rejection metadata through checked/optimized C11/C++11/Python clients.
Local checks used GNU Fortran 16.2.0 and GNU Fortran 17.0.0 20261129. Consumer
names and selector meanings remain outside the generator.

## Reviewed assumed-shape owned-result side outputs

`owned_result.side_outputs` supports a distinct `"required_array"` action for a
nonallocatable numeric assumed-shape `intent(out)` array of rank 1..15. Its shape
must be explicitly reviewed in the entry's `shapes` mapping and matching C policy.
An optional native output becomes required in the bridge and is always passed.
Input-derived dimensions can make its caller-owned buffer agree with a required
input's extent; independent reviewed output extents remain ordinary C dimensions.

This opt-in does not relax `"required"`, which still permits only scalars and
literal explicit-shape arrays. Pointer/allocatable/logical outputs, nondefault
lower bounds, assumed rank and additional ownership attributes are rejected.
Numeric side buffers may be overwritten on native error and are readable only
after status zero. The owned destination and transactional inputs retain their
completion/commit rules. `test_owned_array_side_outputs.py` checks shape review,
empty extents, native errors, destination preservation and compiled C/C++/Python
calls in checked and optimized profiles.

## Reviewed input-sized automatic function results

A forwarding entry can review a numeric rank-one result declared with exactly
`size(x)` for a required numeric input vector `x`:

```json
"result_argument": "values",
"automatic_result": {"argument": "x"},
"shapes": {"x": ["n"], "values": ["n"]}
```

The result has no ownership attributes; `x` must be a required rank-one
assumed-shape numeric `intent(in)` array without pointer/allocatable attributes.
The input and result use the same reviewed dimension. Optional vectors, arbitrary
expressions, higher ranks and a simultaneous `result_capacity` are rejected.
Existing automatic results remain rejected unless this policy is present.

The bridge assigns the native result to a private allocatable temporary, checks
its shape and copies it into the output. No native declaration is rewritten and
no Fortran descriptor crosses C. Empty inputs/results are permitted. Ordinary
result initialization and native-status propagation remain in effect; this is
an exact-size protocol, distinct from allocated-result capacity queries.
`test_forward_automatic_results.py` checks policy rejection, native shape errors,
real/complex results, empty/strided/endian inputs and native failures with
checked/optimized Fortran and strict C11/C++11/Python clients.

Optional callback adapters capture the supplied procedure in an
explicitly typed, call-local procedure pointer before invoking it from an internal
procedure. This preserves the callback interface on gfortran 16, including real
and complex results. This applies to in-place callbacks, array-returning
functions, allocated-result functions and pure predicates through the shared
`forward_callback_capture.py` helper. Required callbacks retain their direct
call target. Initialize both callback and native-adapter pointers on each
call, and associate them only when the optional callback is present; otherwise
the native default remains active. The pointers have no saved or global state.

## Owned usable results with native completion codes

An `owned_result` function with an ordinary native status output may also use:

```json
"native_status_output": {"argument": "native_code", "completed": [0, 3]}
```

The consumer must review every completed code against the native contract.
The example does not establish a generic meaning for code 3. The bridge records
the native code separately and treats only the configured completed codes as
eligible for publication. The owned-result validity/completion method and every
side-buffer capacity still have to succeed before replacing the destination or
transactional inputs. Unaccepted native codes, invalid returned values and short
capacities preserve existing owners. The call-level status remains independent
of the recorded native code. Completion metadata is usable only after native
execution; it is not initialized by rejected transport calls.

`test_owned_completion_codes.py` checks accepted nonzero results, ordinary success,
unaccepted errors, invalid returned values, missing allocations and short side
capacities with checked/optimized C11/C++11/Python clients. No project-specific
status convention is embedded in the generator.

## Exact-width integer function results and arrays

Forwarding `integer_kinds` policies support required 32/64-bit scalar arguments,
optional read-only scalar arguments and required assumed-shape integer arrays of
ranks 1..15. Optional scalars use the existing independent presence flag: absence
differs from a supplied zero, and signed endpoints remain exact. Configure the
matching `optional_scalars` and `integer_kinds` rules in the C policy. Optional
output scalars and optional exact-width arrays are rejected. Allocated output arrays
require the ordinary reviewed capacity/allocated-output protocol. Optional arrays,
pointer ownership and assumed-rank integer transport are not enabled by this rule.
The exact kind import is checked against the original provider.

Ordinary integer functions can additionally declare:

```json
"result_integer_kind": {"module": "iso_fortran_env", "kind": "int64", "bits": 64}
```

This reviews a typed-prefix or declared scalar result, or an allocated
assumed-shape array result. It combines with `result_argument` and
`result_capacity`; configure the matching `integer_kinds` rule for the resulting
output dummy in the C adapter policy. The forwarding module imports the kind once
and asserts its width against the corresponding ISO C integer kind. The C adapter
and Python runtime retain their existing `int32_t`/`int64_t` and NumPy integer
contracts. No floating-point intermediate or default-integer narrowing is used.
Owned, record and character-result protocols cannot use this numeric-result rule.

`test_forward_integer_results.py` compiles checked/optimized C11/C++11/Python
clients for both widths, typed-prefix and declared scalar results, allocated
results of ranks 1, 2 and 15, and allocated matrix side outputs. It checks signed
endpoints, values beyond binary64's exact-integer range, endian/strided inputs,
empty/short capacities, native failures and transport-policy rejection. Existing
integer kind, capacity and owned-stream tests cover the shared paths.

## Long native procedure names

Native names up to Fortran's 63-character limit are supported. Existing private
`fb_native_` aliases are retained when they fit. Longer imports use a bounded
alias containing the native-name prefix and a deterministic SHA-256 suffix;
alias collisions within a generated module are rejected. Public native names,
C symbols and Python method names are unchanged. `test_forward_long_names.py`
checks the boundary, shared prefixes and forced collision rejection, plus
checked/optimized C11/C++11/Python calls at the full native-name limit.

## Integer-coordinate callback forwarding

`arrays_to_arrays` now permits required default-integer **input** arrays, alongside
real/complex inputs and outputs. Integer outputs remain unsupported. Integer
buffers use `const int *`; default Fortran integer must have the `c_int` kind,
enforced by a generated module constant. Other callbacks retain their existing
ABI. Python receives independent read-only `np.intc` copies with the native
logical shape; input/output shapes need not be equal.

A forwarding entry can directly forward a reviewed array subroutine:

```json
"callback_adapters": {
  "mapping": {
    "mode": "array_subroutine",
    "source": "src/provider.f90",
    "module": "native_provider",
    "interface": "coordinate_map",
    "lifetime": "call",
    "arguments": [
      {"category": "integer", "rank": 2, "intent": "in"},
      {"category": "real", "rank": 2, "intent": "out"}
    ]
  }
}
```

The generator checks the exact native abstract interface and emits an equivalent
local interface, with argument ranks/categories/intents preserved. This mode
requires a non-pure required procedure, 2..8 required rank-one through rank-three
array arguments, both input and output arrays, and synchronous call lifetime.
There is no numerical adapter or shape inference. The C manifest separately
selects `arrays_to_arrays` and the same ordered argument records. It supplies
the context, error status and normal output-publication policy. Foreign errors
and Python exceptions use the existing invocation frame; integer transport does
not introduce global callback state.

`test_integer_array_callbacks.py` covers real/complex results, ranks 1/2/3,
different input/output extents, native noncontiguous views, empty integer inputs,
read-only Python copies, failures with protected complex outputs, reentry,
concurrent calls and checked/optimized strict C11/C++11/Python clients.
Its combined-dispatch case additionally checks all 225 source/destination rank
pairs in 1..15 through an integer-coordinate callback, including independent
callback result lengths, protected outputs on failure and concurrent calls.

## Packed runtime-array callbacks

`packed_array_subroutine` adapts a reviewed native callback that combines one
runtime-rank input array, one runtime-rank output array, input scalars and a
trailing integer status. It uses the existing `arrays_to_arrays` C/Python
protocol. This is useful for array operators that also receive an axis selector,
an enum string and a fill value; their meanings belong to the consuming project.

```json
"callback_adapters": {
  "operator": {
    "mode": "packed_array_subroutine",
    "source": "src/provider.f90",
    "module": "example_provider",
    "interface": "array_operator",
    "minimum_rank": 0,
    "maximum_rank": 15,
    "status_argument": "status",
    "lifetime": "call",
    "arguments": [
      {"category": "real", "rank": "runtime", "intent": "in"},
      {"category": "integer", "rank": 0, "intent": "in"},
      {"category": "real", "rank": "runtime", "intent": "out"},
      {"category": "character", "rank": 0, "intent": "in",
       "choices": {"reflect": 0, "wrap": 1}},
      {"category": "real", "rank": 0, "intent": "in"}
    ]
  }
}
```

The source must contain the named local abstract non-pure subroutine. Arguments
must match the ordered records exactly, followed by the named required default
integer `intent(out)` status. Zero status means success. Optional/pointer
procedures, pure callbacks, argument ownership attributes, default initialization
and entity-specific lengths are rejected. Native numeric scalars use default
integer or the configured real/complex kind. Runtime inputs may be integer,
real or complex; runtime outputs are real or complex. Scalar arguments must be
inputs. Character scalars must have default kind and assumed length, with
reviewed nonempty printable ASCII choices and distinct signed C integer codes.
No numerical interpretation of the scalar arguments is inferred.

The reviewed rank interval applies independently to both arrays, in 0..15.
Their ranks and extents may differ. Empty extents are permitted by the transport;
native mathematical restrictions still apply. Each native runtime array becomes
two rank-one callback records: an integer shape vector, followed by its elements
packed in Fortran order. An input scalar becomes a one-element input vector;
character scalars become one-element integer enum vectors. Preserve native
argument order when expanding records. For the example above, the callback
vectors are:

| Position | Meaning | Category | Intent |
| ---: | --- | --- | --- |
| 1 | Input array extents | Integer | In |
| 2 | Input array elements | Real | In |
| 3 | Caller-provided scalar selector | Integer | In |
| 4 | Output array extents | Integer | In |
| 5 | Output array elements | Real | Out |
| 6 | Encoded enum scalar | Integer | In |
| 7 | Caller-provided fill scalar | Real | In |

The shape vector has length equal to its array's rank; rank-zero shapes are
empty and describe one element. Packed array lengths are products of their
shapes. Complex arrays and scalars retain the existing interleaved-double C
representation. C callbacks fill the supplied output vector and return zero on
success. At most six native data arguments and eight expanded vector records
are supported. There must be exactly one runtime input and one runtime output.

Use `forward_packed_callbacks.layout(records)` to obtain the ordered
`arrays_to_arrays` argument records and `interface_name(records)` for the
deterministic generated paired interface. Configure that interface, the borrowed
context, a positive `error_status`, and `"native_status_argument": "status"` in
the C manifest. The final native status is separate from the vector records.
Python callbacks receive independent read-only copies of all input vectors and
return one flat output vector of the requested length. The consuming project's
convenience layer can reconstruct native shapes and adapt its scalar/string
conventions. Descriptors and character lengths never cross the C boundary.

Generated Fortran validates ranks, sizes and enum strings, allocates local
packing buffers and preserves noncontiguous native view order. It scatters the
returned array only on success. Packing/allocation failures and unknown native
strings use the forwarding configuration's `invalid_status`; nonzero C callback
statuses use the C manifest's configured `error_status`. Later callbacks are
skipped after failure. Python exceptions preserve identity, and the C adapter
preserves caller output buffers on failure; caller-context side effects cannot
be rolled back. No hidden mutable state is introduced.

Each wrapper contains an internal Fortran 2018 adapter, so its C manifest must
explicitly select `omit_internal_implementations`, as for independent-rank
helpers. The original provider and complete generated source must compile.
`test_forward_packed_callbacks` checks every real/complex category pair and
integer inputs, all 256 input/output rank pairs in 0..15, empty arrays, scalar
metadata and enum transport, noncontiguous views, restricted intervals, foreign
errors and protected outputs, exception identity, reentry and concurrency in
checked/optimized C11/C++11/Python integration tests.

```bat
set PYTHONPATH=tools\cabi_generator;tools\cabi_generator\tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_forward_packed_callbacks -v
```

## Vector-reduction callbacks

`callback_adapters` can forward a required real-vector to real-scalar native
function directly, with a reviewed interface and purity:

```json
"callback_adapters": {
  "func": {
    "mode": "vector_reduction",
    "source": "src/provider.f90",
    "module": "example_provider",
    "interface": "reduce_values",
    "pure": false,
    "lifetime": "call"
  }
}
```

For direct real transport, the source interface must have exactly one
default-bound assumed-shape
`real(kind), intent(in)` vector and a separately declared ordinary real scalar
result. Purity must match the explicit boolean policy. Optional functions,
procedure pointers, other ranks/categories and allocated results are rejected.
The generated module declares a checked local interface and forwards the
procedure directly; it adds no numerical adapter or mutable state.

For non-pure numeric reductions, explicitly add both `category` and
`result_category`, each `real` or `complex`, to select paired-array transport:

```json
"func": {
  "mode": "vector_reduction",
  "source": "src/provider.f90",
  "module": "example_provider",
  "interface": "reduce_complex_values",
  "pure": false,
  "lifetime": "call",
  "category": "complex",
  "result_category": "complex"
}
```

The reviewed native interface still receives one default-bound assumed-shape
vector and returns an ordinary scalar. The generated local function calls a
paired subroutine with an output vector of length one. Configure C signature
`arrays_to_arrays` with interface
`fb_reduce_pair_<category>_<result_category>_1`, a rank-one input record and a
rank-one output record of the respective categories, plus context and positive
`error_status`. All four category pairs are supported. Complex buffers use the
existing interleaved component representation; no C complex return convention,
Fortran descriptor or new runtime protocol is needed. C callbacks must check the
requested output length, fill that element and return zero on success.

The corresponding low-level Python callback returns a one-element array, for
example `lambda values: np.array([np.sum(values)])`. The consuming project's
convenience layer can adapt its scalar-return callback convention. Input copies
are read-only; exceptions retain their identity, skip subsequent foreign calls
and preserve caller output buffers. A nonzero C callback status likewise returns
the configured call error status without publishing outputs. Callback context
side effects cannot be rolled back. The original direct real transport remains
unchanged when neither category field is supplied. Paired transport rejects pure
callbacks, optional procedures, mismatched categories and allocated results.

`test_forward_numeric_reductions.NumericReductionTests` checks all four pairs,
native ranks 0..15 and empty vectors, C status failures, Python exceptions and
invalid result shapes, reentry, concurrency and checked/optimized C11/C++11 calls.

For direct real transport, use C signature `real_vector_to_real_impure` with
interface
`fb_reduce_real_1_impure`, or `real_vector_to_real` with
`fb_reduce_real_1_pure` when `pure` is true. Configure the borrowed context through
the existing C callback policy. C callbacks return a double and have no integer
error channel. Python receives an independent read-only vector, and its existing
callback frame preserves exception identity and caller output buffers. Pure
callbacks must obey the existing purity and read-only-context contract.

`test_forward_vector_reductions.VectorReductionTests` checks all native ranks
0..15, empty vectors, argument order, explicit purity, malformed interfaces,
callback exceptions, reentry and concurrency with checked/optimized Fortran,
strict C11/C++11 clients and Python. Run it with the generator test `PYTHONPATH`:

```bat
set PYTHONPATH=tools\cabi_generator;tools\cabi_generator\tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_forward_vector_reductions test_forward_numeric_reductions -v
```

## String-vector input enums

`character_array_inputs` in a forwarding entry maps reviewed default-kind string
vectors to integer enum vectors. Each argument policy has `choices` and a
positive C-range `allocation_status`, for example:

```json
"character_array_inputs": {
  "modes": {
    "choices": {"reflect": 0, "nearest": 1, "wrap": 2},
    "allocation_status": 8
  }
}
```

The native dummy must be a rank-one default-bound assumed-shape
`character(len=*), intent(in)` vector, optionally `optional`. A literal character
length is also accepted when every choice fits; the generated temporary retains
that exact length. Choices are nonempty printable ASCII strings without trailing
spaces, with distinct signed C integer codes. Codes may include the most
negative C integer. Other ranks, assumed-rank strings, writable inputs,
allocatable/pointer dummies and choices that would be truncated are rejected.

The forwarding interface exposes an integer vector with the same extent and
presence as the original string vector. Its shape policy remains mandatory.
At each invocation, generated Fortran allocates a local string vector and decodes
every present element. Unknown codes return the forwarding `invalid_status`
before calling the numerical provider. Allocation failure returns the configured
status. Absent optional vectors stay absent, and present-empty vectors stay
present-empty. No character descriptors or hidden string lengths cross the C
boundary. Existing C optional-array policies handle presence flags and preserve
caller outputs on errors. The Python convenience layer translates user strings
to project-specific codes; low-level generated Python accepts integer vectors.

String vectors can accompany rank-dispatched numeric inputs. Their rank remains
one and independent of the image rank. Presence branches omit an absent
temporary explicitly. The current implementation rejects argument-alias,
polymorphic-input and `copy_optional_arrays` combinations; ordinary independent
numeric/logical rank policies retain their existing constraints. No mode names,
numerical defaults or project-specific behavior are built into the generator.

`test_forward_character_arrays` checks fixed/assumed character lengths, required
and optional vectors, empty vectors, order and quoting, the minimum C integer,
invalid encodings and protected C outputs, function/subroutine forwarding,
numeric ranks 1..15 and concurrent checked/optimized C11/C++11/Python calls.

```bat
set PYTHONPATH=tools\cabi_generator;tools\cabi_generator\tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_forward_character_arrays -v
```

## Independently ranked arrays

A `rank_dispatch` policy may select one additional array with an independent
rank interval:

```json
"rank_dispatch": {
  "arrays": {"values": "values_shape", "gradient": "gradient_shape", "source": "source_shape"},
  "minimum_rank": 0,
  "maximum_rank": 14,
  "rank_offsets": {"gradient": 1},
  "independent_arrays": {"source": {"minimum_rank": 0, "maximum_rank": 15}}
}
```

The first array still defines the base rank. The independent array cannot be
the first array, fixed-rank or offset-ranked. It may be a required numeric input
or output, or a required/optional default-logical input with reviewed
`logical_array_inputs` conversion. Optional numeric inputs are also supported.
Optional members must appear in `optional_arrays`; optional independent outputs
are rejected. Native `contiguous`/`target` attributes are permitted. Every present
shape vector, rank interval and buffer product is validated before pointer
association. An absent independent member is omitted from the native call,
without interpreting its shape vector or constructing its descriptor. Empty
extents and rank-zero scalars retain the existing transport rules; native
mathematical restrictions still apply.

Generated internal Fortran helpers forward the related arrays as assumed-rank
arguments and select the independent rank separately. Native call sites grow
with the independent interval rather than the Cartesian product of both
intervals. Descriptors remain entirely inside Fortran. C continues to receive
flat buffers, explicit lengths and shape vectors, with no descriptor ABI.

The generated helper uses Fortran 2018 internally. Its C manifest must opt into
`"omit_internal_implementations": ["public_wrapper_name"]` for every wrapper
containing such helpers. This parsing mode blanks only the selected public
module procedure's internal implementation part, preserving original public
declarations, documentation and physical line spans. Every selected parent
must have an internal part and a named END statement. Missing/nonpublic parents,
duplicate names and source includes/preprocessing are rejected. Public syntax
is still parsed directly as Fortran 2008; unsupported public declarations remain
errors. This is separate from the audit parser's numerical syntax projection.
The original complete source, including the internal helper, must compile in
every integration test; the interface-reading text is never compiled or emitted.
There is no automatic fallback to this mode.

`test_independent_rank_dispatch.py` compiles checked/optimized Fortran, C11,
C++11 and Python clients. It exercises all 240 combinations of source ranks
0..15 and destination ranks 0..14, related derivative ranks, optional inputs,
empty arrays, invalid ranks/products, protected complex outputs, concurrency,
bounded generated call counts and strict public-interface parsing/line spans.
`test_forward_logical_rank_inputs.py` additionally exercises all 256 rank pairs
for optional independent logical and real inputs alongside a required logical
input, plus absent inputs with deliberately invalid ignored shape vectors.

### Coupled independently ranked inputs

`coupled_arrays` can attach up to three additional input arrays to the single
independent anchor. This is useful when a logical footprint and numeric stencil
share one rank, while the image has another rank:

```json
"rank_dispatch": {
  "arrays": {
    "image": "image_shape",
    "footprint": "footprint_shape",
    "structure": "structure_shape"
  },
  "minimum_rank": 1,
  "maximum_rank": 15,
  "optional_arrays": ["footprint", "structure"],
  "independent_arrays": {"footprint": {"minimum_rank": 1, "maximum_rank": 15}},
  "coupled_arrays": {"structure": "footprint"}
}
```

Every coupled mapping must point directly to the one anchor. All group members,
including the anchor, must be read-only numeric inputs or reviewed logical
inputs. Required and optional members are permitted. The first dispatch array,
fixed-rank members, offset-ranked members, writable arrays, unknown names and
cycles are rejected. Existing single-independent-array output support remains
unchanged when `coupled_arrays` is absent.

The anchor's interval applies to every member. Any present member can establish
the group rank, including when the named anchor is absent. All other present
members must have that rank. An entirely absent optional group is omitted from
the native call. Absent shape vectors are ignored; present shapes, element
counts and intervals are validated before view association or native calls.
Empty extents and rank-zero scalars work when the reviewed interval permits
them. Coupling enforces rank equality, not extent equality; native shape and
mathematical restrictions still apply and must be documented separately.

The generated helper selects the shared rank separately from the image rank.
Native calls grow with the shared interval and bounded presence combinations,
rather than the Cartesian product of both rank intervals. Descriptors stay
inside Fortran. The existing `omit_internal_implementations` opt-in is required
for every public wrapper containing this helper. Coupled dispatch allows up to
six optional array arguments in total; other optional rank policies default to
four. A consuming configuration can explicitly review a different ceiling with
`"optional_array_limit": 6` inside `rank_dispatch`. The value must be an integer
in 1..6 and must cover every optional array argument, including fixed-rank
vectors. This only controls policy acceptance; it does not change generated
calls for an already accepted configuration. Additional optional arrays, including
decoded `character_array_inputs`, retain their individual presence semantics.

An independent-rank policy can additionally set `"factor_presence": true`.
This separates rank reconstruction from native-call presence branches using a
second private assumed-rank helper. It retains every configured rank and optional
argument combination while avoiding a copy of the native presence branches for
each independent rank. Public C declarations and buffer contracts are unchanged;
all descriptors remain private to Fortran. The flag must be a Boolean and requires
`independent_arrays`. Shape-vector names beginning with `fb_` are reserved in this
mode. Leaving the flag absent or false preserves the previous generated source.

`test_factored_presence` checks independent and coupled ranks, all 64 wide optional
combinations, decoded logical inputs, protected outputs, and callbacks whose
adapters are reached through the private helper. Compiled checks use checked and
optimized Fortran with C11, C++11 and Python clients.

`test_coupled_rank_dispatch` compiles checked/optimized C11/C++11/Python clients.
It checks all 256 image/group rank pairs in 0..15, optional logical and real
members, absent/empty inputs, required complex-input groups, invalid ranks and protected
outputs, string transport integration, concurrency and all 64 presence
combinations for six optional arrays. Generated native call counts are checked
to remain factored. Source providers and numerical policies remain the consuming
project's responsibility; this feature does not itself wrap a numerical API.

```bat
set PYTHONPATH=tools\cabi_generator;tools\cabi_generator\tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_coupled_rank_dispatch -v
```

## Logical array inputs

A forwarding entry can review a fixed-rank default-logical input with
`logical_array_inputs`, for example:

```json
"logical_array_inputs": {
  "mask": {"false": 0, "true": 1, "allocation_status": 8}
}
```

The generated bridge accepts default-integer arrays. It rejects elements outside
the two distinct, reviewed C-int encodings before the native call, allocates a
local logical array with allocation-status handling, and converts elementwise.
No compiler logical representation or descriptor crosses the C ABI. Empty
extents are permitted; native mathematical shape requirements still apply.
The usual C manifest configures dimensions and integer buffers, and the Python
raw method accepts encoded integer arrays. Language conveniences may convert
boolean masks in their consuming project's layer.

Fixed-rank inputs require read-only assumed-shape arrays of rank 1 through 15;
they may be required or optional. A present optional array is validated and
decoded locally; an absent array remains absent in the native call. Configure
the C manifest's ordinary `optional_arrays` presence flag for its integer
transport. Python accepts `None` for absence. Empty present arrays retain
presence. Optional-array copying remains restricted to numeric arrays and
cannot be used to bypass logical decoding. Existing presence-branch limits
still apply to calls with several independent optional arrays.

The same policy also supports reviewed `rank_dispatch` members at
ranks 0 through 15, including optional runtime-rank inputs listed in
`rank_dispatch.optional_arrays`. Their flat integer transports are decoded into
local logical targets and remapped to native ranks without `c_f_pointer`.
Absent optional inputs remain absent and their shape vectors are ignored.
Polymorphic inputs and argument aliases remain unsupported for logical-array
conversion. Scalar logical mappings retain their existing contracts.
`test_forward_logical_inputs.py` checks policy rejection, ranks 1/3/15 compilation,
checked/optimized C11/C++11/Python clients, empty arrays, invalid encodings,
protected complex outputs, layouts and concurrent calls.
`test_forward_optional_logical_inputs.py` additionally checks absent/null and
empty-present buffers, invalid presence flags, ranks 1/3/15, native shape
failures and checked/optimized function/subroutine C11/C++11/Python clients.

`test_forward_logical_rank_inputs.py` covers related-rank required/optional
logical inputs at all ranks 0..15, empty extents, invalid encodings, protected
logical results, concurrency and independent optional logical/real input ranks.
It also checks success-only required/promoted scalar publication. The compiled
checks use GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental), with checked flags
`-O0 -g -fcheck=all -fbacktrace -ftrapv` and optimized `-O3`; both profiles use
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. Strict C11/C++11 clients
and generated Python clients use the same libraries.

Run the focused generator tests with CMD:

```bat
set PYTHONPATH=tools\cabi_generator;tools\cabi_generator\tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_forward_logical_rank_inputs.LogicalRankInputTests test_independent_rank_dispatch.IndependentRankTests test_optional_rank_dispatch.OptionalRankDispatchTests -v
```

## Required scalar preconditions

A forwarding entry may review `scalar_limits` for required working-kind real
scalar inputs. Every selected argument requires `"finite": true`; optional
rules are `minimum_exclusive`, `maximum_exclusive`, `absolute` and
`nonzero_sine`. For example:

```json
"scalar_limits": {
  "pole": {"finite": true, "absolute": true, "minimum_exclusive": 0, "maximum_exclusive": 1},
  "angle": {"finite": true, "nonzero_sine": true},
  "gain": {"finite": true}
}
```

Bounds are finite numeric constants, not executable expressions; boolean bounds
and bounds that collapse to an empty binary64 interval are rejected. `absolute`
applies bounds to the magnitude. `nonzero_sine` checks `sin(argument) /= 0` after
the finite check. The generated module imports `ieee_is_finite` once and rejects
failed checks with the configured invalid status before native execution.
Existing output initialization/publication rules remain authoritative. The
native API and numerical body are unchanged. Optional scalars, integers, array
arguments and computed user expressions are outside this initial protocol.

`test_forward_scalar_limits.py` verifies policy rejection, unsafe native-call
prevention, endpoint/NaN/infinity handling, protected complex outputs and
concurrency with checked/optimized Fortran, strict C11/C++11 and Python clients.

## Pure predicates and logical rank outputs

A forwarding callback may use `mode: "pure_predicate"`, with reviewed `source`,
`module`, `interface`, `scalar_count` (2 or 3) and `lifetime: "call"`. The source
interface must be a pure logical function of required real scalars. The generated
`fb_pure_predicate_2` or `_3` interface returns a numeric decision, and the pure
native adapter maps exactly `1.0` to true; all other values map to false.

Configure the C callback with `signature: "pure_reals_to_real"`, its matching
`arity`, interface name and borrowed `context`. It has the same scalar ABI as
`reals_to_real`, but both its C interface and native adapter are pure. C callbacks
must not mutate inputs, context or external state. Return 1.0 or 0.0 for boolean
decisions. This pure protocol has no C failure status channel; Python exceptions
are recorded by the invocation's existing callback frame and re-raised before
publishing caller outputs. Optional callback absence is supported. Consuming
projects can require boolean Python results in their convenience layer.

Rank dispatch also accepts required default-logical output buffers. Review an
`initialize_inout` reason when adapting a native logical inout buffer to a fresh
output. It is initialized to `.false.`. Configure the C manifest's existing
`logical_outputs` integer mapping, allocation error status and reviewed
`native_array_attributes`. Runtime logical inputs require explicit
`logical_array_inputs` encodings; optional runtime inputs additionally require
the ordinary reviewed presence policy. Optional logical runtime outputs remain
unsupported.

The generated Fortran uses contiguous rank-one pointer remapping for logical
views, including scalar rank zero and empty extents. It never exposes default
logical storage through C or reconstructs it with `c_f_pointer`; the C adapter
converts between logical values and C integers. The
[C_F_POINTER documentation](https://gcc.gnu.org/onlinedocs/gfortran/C_005fF_005fPOINTER.html)
describes the interoperability requirement avoided by this approach.

`test_forward_pure_predicates.py` covers required and optional predicates of both
arities. `test_logical_rank_dispatch.py` composes predicates and output masks for
all ranks 0 through 15, including empty extents, failures and protected Python
outputs. Both compile checked/optimized Fortran and strict C11/C++11 clients.

## Capacity buffers for allocated function results

A numeric allocated-array function result can opt into caller capacities:

```json
"result_argument": "values",
"result_capacity": {"sizes": ["values_used1"], "allow_unallocated": false}
```

Provide one distinct new integer size output per native result axis, document
each output, and configure the result's dimensions as capacities in the C and
Python policies. The native function is called once. On native success, the
generated bridge publishes its allocated result extents, checks every capacity,
then copies into the leading result section. Insufficient capacity returns the
configured invalid status with the required extents available; no result prefix
is copied. Native failure preserves its status and leaves used extents zero.
Complex C outputs retain the existing publish-on-success contract.

The native function must return an allocated array, including an allocated empty
array on failure; `allow_unallocated` must be false. Scalar, fixed explicit-shape,
record and owned results cannot use this protocol. Existing exact-size result
contracts remain unchanged unless explicitly opted in. The protocol composes
with synchronous array-function callbacks and native optional inputs.

`test_forward_result_capacity.py` checks integer/real/complex rank-one and rank-two
results, oversized/undersized/empty capacities, native failures and used extents
with checked/optimized Fortran, C11/C++11 and Python. The allocated-callback tests
also check result capacities with callback exceptions, reentry and concurrency.

## Scalar-driven allocated callback vectors

A forwarding entry can adapt a native non-pure function callback with 1 through
8 required binary64 real scalar inputs and an allocatable real or complex vector
result. Review its result extent explicitly:

```json
{
  "mode": "allocated_array_function",
  "source": "src/provider.f90",
  "module": "example_provider",
  "interface": "sample_callback",
  "scalar_count": 2,
  "result_category": "complex",
  "extent_argument": "count",
  "extent_rounding": "ceiling",
  "lifetime": "call"
}
```

The generator checks the exact abstract interface, then emits the standard
paired-array callback interface `fb_alloc_pair_real_2_complex`. Its input vector
contains the native scalar values in declaration order, preserving fractional
values. Its output vector has `ceiling(count)` elements. Configure the C callback
as `arrays_to_arrays`, with a real rank-one input and the reviewed numeric
rank-one output; nullable callbacks preserve native optional absence. Python
callbacks receive the read-only scalar vector and return an exact-length result.
Project facades may unpack this vector into scalar arguments.

Only the `ceiling` rule is supported. Negative, nonfinite or greater-than
`real(huge(default_integer)-1,kind)` extent values are rejected before conversion
or callback invocation. Zero extents are permitted. Allocation failures use the
forwarding configuration's invalid status. Foreign callback return failures,
Python exceptions, output shape checking and buffer publication use the existing
paired-array protocol. Callbacks are synchronous and cannot retain borrowed
Fortran storage. There is no hidden registry or project-specific numerical code.

`test_forward_allocated_callbacks.py` compiles independent real/complex native
providers with checked/optimized Fortran, strict C11/C++11 and Python clients.
It covers fractional/zero/invalid extents, optional absence, callback errors,
protected outputs, exception identity, wrong shapes, reentry and concurrency.

## Required numeric argument aliases

A forwarding entry may review `"argument_names": {"shape": "extents"}` to
rename a required numeric input or output in its generated Fortran bridge. This avoids
shadowing an intrinsic used by generated checks. The native procedure and its
keyword name stay unchanged: the bridge calls `shape=extents`. Use the bridge
name in its shape/documentation and C policies, and the Python `input_names`
policy to retain the consuming project's public name when desired.

Aliases must be distinct new nonreserved identifiers. Required scalar and
fixed-rank numeric inputs/outputs are supported, including allocated outputs
with an explicit `output_capacity` review under their new bridge name. Unrenamed
owned inputs and method receivers can accompany them. Callbacks, runtime
dispatch, polymorphic specialization, output records and `allocatable_outputs`
remain outside this alias protocol. It does not rewrite numerical source. Existing entries
retain their argument names. `test_forward_argument_names.py` compiles an
intrinsic-shadowing native provider with checked/optimized C11/C++11/Python
clients, preserving optional-array presence and public Python names.

Capacity forwarding rejects argument/metadata names hiding `allocated`, `shape`,
`size` or `any`, rather than emitting an ambiguous intrinsic call. Property
getters similarly reject names hiding their helper intrinsics; choose a different
getter argument/output name. `test_forward_output_aliases.py` checks allocated
output aliases, native keyword preservation, empty/short/padded buffers and
strict checked/O3 C11/C++11/Python clients. The native argument may still be named
`shape`; the generated adapter uses its reviewed alias.

## Many independent optional input arrays

The default forwarding strategy emits explicit presence branches for up to four
optional arrays. An entry with more independent filters can opt into:

```json
"copy_optional_arrays": {"allocation_status": 8}
```

Each present native optional input is copied using `allocate(source=...,stat=...)`
into an invocation-local allocatable array. Absent inputs stay unallocated.
Passing those locals to native optional nonallocatable dummies preserves absence
under Fortran 2008 rules; allocated empty arrays remain present. This avoids
exponential source growth and null optional-descriptor expression problems.
Only plain read-only assumed-shape real, complex and integer inputs are allowed.
Callbacks, runtime rank dispatch, polymorphic inputs, mutable arrays and pointer
identity policies are rejected. Copy allocation failure returns the reviewed
positive status before invoking native code. Local copies add memory and copy
costs; consuming projects opt in after reviewing that tradeoff.

`test_optional_array_copies.py` compiles ten independent arrays of mixed numeric
categories and ranks 1-3. Checked/optimized Python tests exercise all 1,024
presence combinations, including allocated empty arrays, plus concurrent calls;
strict C11/C++11 clients also test absent versus present-empty inputs.

## Nonzero forwarding dimension minimums

A fixed-rank entry may add `"dimension_minimums": {"rows": 1, "cols": 2}`.
Keys name its reviewed dimensions; limits must be nonnegative signed C integer
values, and each dimension must be defined by a required array. The generator
emits matching `@require` annotations and checks those extents before invoking
native code. Configure the same minimums in the C manifest. Unknown dimensions,
optional dimension providers and runtime dispatch are rejected. Defaults remain
zero for existing entries. `test_forward_dimension_minimums.py` verifies matched
annotations, rejection of invalid policies, empty/undersized input guards and
checked/optimized native Fortran/C11/C++11/Python integration.

## Shared ownership across native providers

Separately generated consumers can share one ownership registry:

```json
{
  "schema_version": 1,
  "module": "example_shared_ownership",
  "status_argument": "status",
  "owned_types": {"model": {"...": "same reviewed owned_types policy as below"}},
  "output": "generated/shared_ownership.f90"
}
```

Use a complete existing `owned_types` policy in place of the illustrative
placeholder. The registry emits the exact native box types, imported type
aliases, and create/destroy procedures once. A forwarding consumer selects
`"ownership_registry": "bindings/shared_ownership.json"` instead of local
`owned_types`. It imports only the shared types it uses and emits no duplicate
factories. The output includes both the consumer and registry artifacts, so
forwarding `--check` validates their agreement. The standalone command is:

```text
python tools/cabi_generator/forward_ownership.py bindings/shared_ownership.json --check
```

The registry module and outputs must differ from native providers and consumer
modules/sources. Public Fortran box/type aliases are internal implementation
interfaces; explicitly exclude them from the ownership C manifest with reasons.
Only opaque handles cross C. Consumers must link the common registry and the
matching C release adapter in the same library. Box types with similar layouts
declared in different modules are never treated as interchangeable.

A C consumer names the ownership manifest using
`"opaque_releases": ["bindings/shared_ownership_c.json"]`. Referenced release
signatures are validated against their native declarations: one matching inout
handle followed by a required native status, with no dimensions or synthetic
status. Every referenced manifest must supply a used release signature. Names
must be unambiguous, and release manifests must define their releases directly;
indirection and cycles are rejected. C batches must include the release manifests.
The pipeline includes their adapters in the dependency closure even when they
have no Python group. C/Python caches track the referenced policy and source;
outputs cannot overwrite those policies, sources or generated owner artifacts.

Cross-group Python handles keep the same type, library and release-symbol
identity. Ordinary type/lifetime checks, locks, transactional results and
distinct-handle requirements apply. C callers retain the existing synchronization
and pointer-validity responsibilities.

`test_forward_ownership.py` compiles two independent native providers and separate
consumers against one registry, with checked/optimized C11/C++11/Python clients.
It checks cross-module results, rollback, private deep-copy storage, concurrent
independent objects, type/lifetime errors, registry checks, release-policy/source
cache invalidation and ownership-adapter inclusion without a Python owner group.

## Transactional serialized value states

`value_arguments` can opt into the existing allocatable-value ownership review
without exposing a handle or changing the C state-codec representation:

```json
"value_arguments": {
  "state": {
    "source": "src/state.f90", "module": "example_state", "type": "state_type",
    "copy_policy": "allocatable_value", "allocation_status": 8, "component_types": []
  }
}
```

The extra fields are a complete explicit review: partial policies are rejected.
The original provider and all nested types are inspected with the same pointer,
procedure-component, inheritance and resource restrictions as owned boxes. The
forwarder allocates a call-local copy and sends that copy to the native procedure.
It copies back only after native completion, result validation and all output
capacities succeed. Optional states retain absence and are copied only when
present. C still uses the consumer's ordinary `state_codecs` load/store mapping;
no native type or compiler descriptor crosses the boundary.

When combined with an owned function result, explicitly set
`owned_result.commit_inputs: true`. The state and destination then share the
same completion gate. Existing value policies containing only source/module/type
retain their previous behavior. `test_owned_value_states.py` checks required and
optional state, absence, native/predicate/capacity failures, destination/state
rollback, threads and C11/C++11/Python/direct-Fortran clients in checked/O3 builds.

## Owned native subroutine outputs

An `owned_arguments` rule may select a required scalar native `intent(out)`
record with `access: "output"` and an explicit completion review:

```json
"owned_arguments": {
  "result": {
    "type": "model",
    "access": "output",
    "completion": {
      "function": {
        "source": "src/model_checks.f90",
        "module": "model_checks",
        "procedure": "valid_model"
      },
      "success": true,
      "failure_status": 7
    }
  }
}
```

The existing ownership review must approve the exact record provider and all
nested allocatable values. The bridge argument is an input handle to a live
caller-owned destination. C uses the ordinary matching `opaque_handles` policy;
no native record or descriptor crosses the boundary. The generator allocates a
fresh trial record without copying the old destination. Native `intent(out)`
initialization and deallocation operate on that trial only.

After the native call, a nonzero native status returns before completion
predicates. Each staged output must then pass its reviewed status component,
read-only status method or pure validity function. A native status argument is
optional because completion is mandatory. Multiple outputs and transactional owned
inputs commit together only after all
completion and capacity checks succeed. Capacity-managed numeric side arrays
copy after those checks; ordinary scalar/native outputs retain their existing
error contract and should only be consumed on success.

Output handles must be distinct from every other owned argument. Null, released
or wrongly typed handles retain the existing transport rules. Failure preserves
the old output records and transactional input records. This protocol rejects
optional/promoted, allocated, pointer and array record outputs, function targets,
competing record/result channels and preconditions on uninitialized outputs.
Borrowed callbacks retain the existing snapshot-only restriction.

`test_owned_output_arguments.py` compiles checked/O3 C11, C++11 and Python
clients. It checks two output records and a transactional input, native and
predicate failures, empty/short/padded side buffers, status-free native outputs,
exact int64 scalar results, alias/null rejection, nested private storage and
concurrent independent owners.

## Owned native function results

An entry can assign a returned native value to a live caller-owned destination:

```json
"owned_result": {
  "argument": "destination",
  "type": "model",
  "completion": {"component": "status"}
}
```

The type label names an existing `owned_types` policy. The destination is a new
bridge input handle, created by that policy's factory. Configure its existing
C `opaque_handles` policy with the matching type and release symbol. The native
function receives only its original inputs; it never receives the box address.
The bridge allocates a trial value, evaluates the function, reads its native
completion code, and commits with `move_alloc` only for code zero. Native
failures leave the previous destination value intact. A destination cannot
alias another handle argument. Null and released handles follow the existing
ownership rules; C callers must not forge or reuse stale pointers.

Completion selects either an accessible plain default-integer scalar component
or `{"method": "status"}` naming a concrete public type-bound function. Such a
method must take only a required read-only scalar receiver, declare an explicit
result and return a plain default-integer scalar. Private components may remain
hidden behind this method. The generator checks declarations and binding access;
the consuming project must review the method's numerical and resource semantics.

A logical validity method uses an explicit mapping instead:

```json
"completion": {"method": "valid", "success": true, "failure_status": 1}
```

The same public/read-only/no-extra-input requirements apply. The method must
return a plain default-logical scalar. `success` is a JSON boolean selecting the
successful predicate value; `failure_status` is a positive signed C integer.
The generator evaluates the method once and maps success to zero entirely inside
Fortran. It exposes no native logical representation. Both true-success and
false-success predicates are supported. The same mapping can be used in reviewed
`object_preconditions` and owned record fields; it adds no project-specific
type or method names to the generator.

An owned-result function may also have the configured native integer `intent(out)`
status argument. It is always requested, and any nonzero native status returns
before result validation or destination replacement. A zero native status is
followed by the reviewed result completion check. Other native output arguments
and competing completion protocols remain unsupported here.

A result policy may explicitly set `"commit_inputs": true` when the function
also takes reviewed transactional owned inputs. Native work uses independent
trial values. Native status and result completion are checked before all input
trials and the result are committed with `move_alloc`. Failure preserves both
the original inputs and destination. The option requires at least one
transactional input; read-only result policies retain their existing behavior.
Ordinary native output arguments still require a separate reviewed protocol.

An optional native owned scalar can be made required at the bridge boundary by
setting `"promote_optional": true` on its `owned_arguments` rule. It is always
passed to the native routine; absence/fallback behavior is not exposed through
that entry. Only an actually optional native argument accepts this explicit
promotion. This is useful when an API requires caller-owned state.

Reviewed scalar owned arguments may have the native `target` attribute, including
required and explicitly promoted optional inputs, snapshots, transactional inputs
and staged outputs. The native procedure can associate temporary pointers with
its argument during the synchronous call. No descriptor or native pointer crosses
C, and the existing copy/commit rules still apply. Consuming projects must review
the native implementation to ensure those associations do not escape the call;
the value review continues to reject pointer components and finalizers. The
independent `test_owned_target_arguments.py` fixtures compile borrowed/private
component access and output rollback through C11/C++11/Python in both profiles.

Forwarding entries can also select required ordinary integer scalar inputs or
outputs through `integer_kinds`, using the same `{module, kind, bits}` records as
the consuming C policy. The native declaration/import identity must match.
The forwarding module imports each kind once and checks its equality with the
chosen C int32/int64 kind at compile time. The C policy must separately select
the matching width, retaining its exact Python range/type checks. Optional,
inout, array and integer-valued function-result forwarding remain unsupported
by this particular forwarding selection.

`test_forward_owned_streams.py` checks full int64 limits, exact values above
2**53, required optional-state promotion, native/result failures preserving both
state and destination, alias rejection, wrong-width compilation failure and
concurrent independent calls in checked/optimized Fortran, C11/C++11 and Python.

## Allocated native object-array outputs

A reviewed subroutine can publish one allocated value-array output into live
caller-owned destination boxes:

```json
"owned_array_output": {
  "argument": "values", "type": "worker", "size": "used_values"
}
```

The native dummy must be a required allocated rank-one `type` output of the exact
reviewed provider identity. On success it must be allocated, including empty
results. The bridge replaces it with a rank-one `type(c_ptr), intent(in)` list of
live result slots and adds a required integer used-count output. The C policy
uses `borrowed_handle_arrays`: the pointer list itself is borrowed/read-only,
while successful publication replaces the values inside its boxes. Python uses
the existing list validation and deterministic handle locking.

Every destination slot must be live, distinct from every other destination and
from all scalar or array object inputs. Slots are checked before native work.
Native failure leaves used count zero; insufficient capacity reports the actual
count and invalid status. Unrepresentable counts and missing successful native
allocations are rejected. Every returned value is copied into a local trial box
before any destination is replaced. All replacements and transactional input
commits happen only after validation/allocation succeeds. Unused capacity slots
retain their prior values. Empty result and destination lists are supported.
Nested intrinsic allocation/copy retains the native compiler's resource behavior.

This policy rejects functions, callbacks, runtime dispatch, ordinary side outputs
and competing result/record/capacity protocols. It does not expose descriptors,
native allocators or layouts. `test_forward_owned_array_output.py` checks private
nested values, optional empty results, native/capacity failure rollback, combined
transactional state, input/output aliases, duplicate/null/wrong/closed slots,
unchanged unused capacity and concurrent C11/C++11/Python calls in both profiles.

Native function results must be ordinary scalar values of the exact reviewed
type. Inputs are read-only unless explicitly selected for transactional commit.
This protocol rejects allocated/pointer results, callbacks, runtime rank dispatch and competing result or
completion channels. Existing optional input presence branches apply. Allocation
failure in the bridge returns the configured allocation status; resource failures
inside native algorithms or intrinsic copying retain the native implementation's
behavior. Box layouts and descriptors remain internal to Fortran.

`test_forward_owned_results.py` compiles independent constructors and a bound
method in checked and optimized builds. C11/C++11/Python clients check successful
replacement, failed replacement, deep-copied private storage, source preservation,
optional and empty inputs, null/aliased destinations, type/lifetime checks and
independent concurrent calls.

`test_forward_owned_predicates.py` additionally compiles true/false-success
predicates, a separate native completion status and precondition checks in
checked/optimized Fortran, strict C11/C++11 and Python clients. It verifies
failed replacement preserves the old value, native errors take precedence,
existing integer completion output is unchanged, and malformed policies,
private methods, arrays and owned/nondefault-kind predicate results are rejected.

## Owned fields in numerical result records

A function's `result_record` may add an `owned_fields` mapping alongside its
numeric `fields`. Review every non-status component exactly once:

```json
"owned_fields": {
  "model": {
    "argument": "destination",
    "type": "model",
    "completion": {"component": "status"}
  }
}
```

The type label selects the existing local or shared ownership policy. Each
component must be an ordinary scalar of that exact native type, with public
record access. Array, pointer, allocatable and mismatched derived components
are rejected. The record itself remains a public plain data record without
inheritance or type-bound procedures. Numeric fields retain their normal
capacity/used-extent review. Configure each new destination as a matching opaque
input in the C manifest and create its live box before calling the function.

The bridge validates destination pointers and distinctness from all native
object inputs and other destinations before the native call. It checks the
record status, each nested completion and all numeric capacities before
replacing any destination. Only then does it deep-copy the reviewed native
fields into invocation-local trial values and commit all model replacements
with `move_alloc`. A record error, nested error or insufficient diagnostic
capacity preserves every destination. The original input values stay unchanged.
Numeric failure outputs retain their existing adapter contract; read numerical
values only after success. Complex C output buffers publish only on success.

This opt-in protocol currently requires a function with read-only inputs and
no callbacks or runtime rank dispatch. Subroutine output records retain their
existing numeric protocol. Bridge trial allocation uses the configured error
code; allocation during native computation or intrinsic component copying keeps
native behavior. Descriptors and native layouts never cross C. The generic
implementation contains no project-specific model or numerical rules.

`test_owned_record_fields.py` compiles two nested destinations plus numeric
results with checked/optimized C11/C++11/Python clients. It covers record and
nested failures, capacity rollback, input/destination alias rejection, private
storage deep copies, type/lifetime errors and independent concurrent calls.

## Object preconditions before native evaluation

An opt-in forwarding entry can check reviewed object completion before calling
its native procedure:

```json
"object_preconditions": {
  "model": {"component": "status"}
}
```

Each key must be an existing native `owned_arguments` input. Completion uses the
same accessible integer component or read-only status-method protocol as
`owned_result`. A nonzero code returns immediately without evaluating the native
call. This is useful for functions whose failure path returns an unallocated
array: checking allocation after assigning that result can already be unsafe.

When validity depends on a conversion rather than just the original status,
review a preparation method explicitly:

```json
"object_preconditions": {
  "model": {
    "evaluate": {
      "method": "prepared",
      "completion": {"method": "status"}
    }
  }
}
```

The preparation must be a concrete public function taking only its required
read-only scalar receiver and returning an ordinary scalar of the exact same
reviewed native type. The bridge stores that value in an invocation-local
Fortran temporary and checks its completion before evaluating the original
call. It never replaces the caller's value. The consuming project must review
that the preparation establishes the required condition; the generator verifies
declarations and access, without inferring algorithmic semantics. Optional inputs
and method names remain project configuration. No model-specific rules live in
the generator. `test_object_preconditions.py` checks failed preparation, valid
results, source preservation, rejection of unsafe signatures, independent
concurrent calls, and checked/optimized C11/C++11/Python integration.

## Reviewed unlimited polymorphic numeric inputs

A forwarding entry can specialize native `class(*), intent(in)` inputs using
`"polymorphic_inputs": {"a": "real", "b": "complex", "count": "integer"}`.
Real and complex inputs use the configured working kind; integers use the
native default integer kind and the existing checked integer transport.
The bridge declares concrete numeric dummies and calls the original native
procedure. The compiler constructs any class descriptor inside Fortran;
no class layout or descriptor crosses the C boundary.

This opt-in accepts scalars and assumed-shape arrays of fixed rank 1..15,
including optional inputs and contiguous arrays. Assumed-rank inputs, explicit
bounds, ownership attributes, output/inout arguments, and derived classes are
rejected. Configure C optional-array/scalar presence policies separately.
Presence branches omit absent actual arguments, including present-but-empty
array distinctions. At most four optional inputs requiring these branches are
supported per entry. Native type-selection behavior and shape requirements
remain the consuming project's responsibility; the generator does not infer
which dynamic types a numerical implementation supports.

`test_forward_polymorphic.py` uses an independent compiled provider with real,
complex and integer specializations, optional scalars, all four-array presence
combinations, empty arrays, rank-fifteen inputs, and concurrent C/Python calls.

## Required Python inputs after optional inputs

Fortran permits required inputs after optional inputs. A consuming Python policy
can also give an earlier scalar input a default while keeping a later input
required. Generated array-group methods preserve their input order and insert
one keyword-only boundary before the first required input following a default:

```python
# Native inputs: x, optional scale, required shift.
def step(self, x, scale=None, *, shift, out=None):
    ...
```

That input and every later input are keyword-only. Required inputs remain
required; the generator does not invent numerical defaults. Output capacities
and `out` share the same keyword-only section. Native names and C argument
ordering remain unchanged, including when Python input aliases are configured.
Methods whose required inputs already precede defaults retain their existing
signatures. Real scalar results can use this form without an `out` parameter;
complex scalar results retain their optional zero-dimensional output buffer.

`test_keyword_only_inputs.py` exercises native optional scalars/arrays, configured
Python defaults, multiple interleaved required inputs, aliases, real/complex
scalar returns, empty arrays and independent threads. It compiles checked and
optimized native/C adapters with strict C11/C++11 and Python clients.

## Contiguous reconstructed array views

Rank-dispatch bridges reconstruct native array pointers with `c_f_pointer` over
flat, contiguous transport buffers. Generated nonscalar pointers carry the
`contiguous` attribute so native contiguous dummies can use the original buffer
without argument copies. Scalar pointer reconstructions omit that attribute.
The guarantee comes from the transport layout; it does not impose additional
constraints on unrelated native assumed-shape procedures. Empty and optional
views retain the existing validity and presence checks.

## Array-returning native callbacks

A reviewed `callback_adapters` member can use `mode: "array_function"`:

```json
{
  "source": "native.f90",
  "module": "original",
  "interface": "window_callback",
  "mode": "array_function",
  "category": "real",
  "result_category": "complex",
  "rank": 1,
  "lifetime": "call"
}
```

The native abstract function must have one required assumed-shape numeric
`intent(in)` array and a separately declared explicit-shape result of the same
rank. Each result extent must be `size(input,axis)`; rank one also accepts
`size(input)`. Input and result independently select the configured real or
complex working kind. Ranks 1..3 are supported. Pure/typed-prefix functions,
allocated/pointer results, explicit lower bounds, extra arguments, ownership
attributes, other extent expressions and escaping callback lifetimes are rejected.
Only declarations are inspected; native numerical bodies remain native.

The forwarding boundary exposes a paired `intent(in/out)` array subroutine named
`fb_pair_function_<input category>_<result category>_<rank>`. Configure it with
the existing `arrays_to_arrays` C callback protocol and matching argument
categories/ranks. Optional native functions can use `nullable_callbacks`;
C NULL and Python None preserve native absence. Native procedure pointers are
nullified in executable statements and remain local to each call.

The generator reconstructs the native function internally and returns the paired
callback output as its automatic array result. This also works inside native
functions whose numeric scalar/array result is forwarded to caller storage, and
inside subroutines with retained allocated outputs. Existing in-place callback
policies retain their record-result restriction. No native callback descriptor,
array result descriptor, complex memory representation or hidden callback state
crosses C. Existing borrowed-context, callback-error staging, Python exception
identity, shape validation and reentry rules apply.

`test_forward_array_functions.py` compiles independent real/complex category
pairs at ranks 1..3 in checked and optimized modes. C11/C++11/Python clients
exercise required/optional callbacks, absence, empty arrays, repeated calls,
partial callback failure, protected outputs, wrong result shapes, retained
read-only inputs, exceptions, concurrent calls and reentry. This is a generic
protocol; consuming-project names and numerical window conventions belong in
their own configuration and Python layers.

## Optional arrays in runtime rank dispatch

The `rank_dispatch` policy can opt into reviewed optional assumed-rank arrays:

```json
{
  "arrays": {"x": "x_shape", "y": "y_shape", "seed": "seed_shape", "last": "last_shape"},
  "minimum_rank": 1,
  "maximum_rank": 15,
  "optional_arrays": ["seed", "last"],
  "fixed_ranks": {"seed": 1, "last": 1}
}
```

`optional_arrays` must list every optional assumed-rank member exactly once.
The first mapped array must be required and have a varying rank; its shape
vector determines the base rank. Unlisted required members retain their existing
behavior. A member can instead have a `fixed_ranks` value in 0..15; it cannot
also have a `rank_offsets` entry. Omit `fixed_ranks` for optional members that
vary with the base rank. Offsets can also describe optional members. This is
fixed or coupled rank selection, not independent Cartesian rank dispatch.

Every shape vector remains a required integer buffer at the forwarding boundary.
When its corresponding data argument is absent, the vector's rank/product and
contents are not inspected, and no native pointer/descriptor is constructed for
that data argument. Transport lengths and buffer validity still apply. When the
argument is present, all rank, extent, element-count and byte-overflow checks run
before pointer construction. A rank-zero shape is an empty integer vector with
one data element; it differs from a positive-rank array with an empty extent.
NumPy callers should construct empty shape vectors with an explicit integer dtype.

At most four optional array arguments are supported in such a native call,
including ordinary optional arrays. Generated presence branches omit absent
actual arguments. The C policy separately supplies `optional_arrays` input flags
and `optional_outputs` output flags, with the existing staged output-publication
and `output_error_status` rules. Numeric real/complex/default-integer transport
and contiguous/target review remain required; no compiler descriptor crosses C.

`test_optional_rank_dispatch.py` compiles independent checked/optimized providers
and C11/C++11/Python clients. It covers all presence combinations, ranks 0..15,
fixed vector/scalar states, shifted result ranks, empty arrays, ignored absent
metadata, shape rejection, native failures, protected optional output buffers and
concurrent calls. Existing configurations emit the same forwarding bytes.

## Fixed-length character function results

A forwarding entry may set `character_result: {"choices": {"label": 0}}` to
copy a fixed-length scalar default-character function result into a configured
integer code. `result_argument` names the integer output, defaulting to `value`.
The exact native declaration is inspected, including typed-prefix results and
selected public generic specifics. Deferred/assumed lengths, character arrays,
allocated/pointer results and numeric results are rejected by this protocol.
Choices must be unique printable ASCII strings without trailing blanks, fit the
declared length and have distinct signed C-int codes. Unknown native labels
return the configured invalid status and a zero output. Native failure status
is preserved before label conversion. Optional arguments retain native presence.
No native character descriptor or compiler string representation crosses C.

`test_forward_character.py` compiles independent checked/optimized providers and
C11/C++11/Python clients, including quoted labels, integer limits, unknown values,
native failures, concurrent calls and invalid policy/declaration rejection.

## Public owned-component queries and long record statements

Forwarding configurations may add a nonempty `properties` list. Each entry
selects a configured owning `type`, public `component`, accessor `name`, input
handle `argument`, `output`, `shape`, per-axis `sizes`, `allow_unallocated`,
`description` and complete `argument_docs`. Getters share the module's existing
owning box and destructor. They do not return native storage or descriptors.
An empty `entries` list is permitted for a property-only module.

Numeric/logical scalars, fixed numeric arrays and allocated numeric arrays up to
rank fifteen are supported for the configured kind/default integer. Array
getters report required extents, validate every capacity before copying, and
zero-pad successful extra capacity. `allow_unallocated` applies only to allocated
arrays: an absent component then returns zero extents and zero-padded output.
Private data, pointer components, allocated scalars and nested record values
cannot be exposed with this protocol. Existing owner copy/provider review still
applies; accessibility is checked on the exact original type declaration.

Explicitly kinded integer fields require opt-in review. A getter uses
`integer_kind: {"module": "iso_fortran_env", "kind": "int64", "bits": 64}`;
a public record constructor uses `integer_kinds` mapping component names to the
same records. Widths 32 and 64 are supported. Native kind imports are checked in
the record's defining module, collected once per forwarding module, and asserted
against the matching ISO C kind at compile time. Configure matching
`integer_kinds` rules on the C adapter's input/output arguments. No real conversion
or default-integer narrowing occurs. Missing reviews, inconsistent imports and
arguments shadowing their kind are rejected.

Public record constructors also accept ordinary logical scalar fields, using the
existing C `logical_inputs` flag mapping. Logical array components remain outside
this constructor protocol. Numeric component accessibility, exact shape review,
allocation, completion predicates and destination commit rules are unchanged.
`test_forward_record_integer_kinds.py` checks full signed endpoints, values above
2**53, copied/endian/empty arrays, capacity metadata, logical flags, rollback and
concurrent owners through checked/O3 C11/C++11/Python clients.

Fixed-length default-character scalars require explicit `choices` mapping
printable native literals to distinct C integer codes. Getters match the trimmed
native value and reject an unrecognized value. No compiler character layout or
string descriptor crosses C. Consumers document their code meanings and Python
conventions; the generator does not embed project-specific enum tables.

Generated long free-form statements are folded only at unquoted token boundaries.
Quoted literals and doubled delimiters are preserved. Long readable shape
comments can continue over adjacent FORD lines; only an explicitly started,
unfinished trailing shape is reassembled for review. Structured assertions stay
on one physical line and are never inferred from continued prose. Unbreakable
tokens remain errors. Lines already within 132 columns are unchanged.

Allocated record forwarding reuses an already inspected provider tree when its
source identity is exactly the same as the native provider. This avoids repeated
parsing without emitting or executing projected numerical bodies.

`test_forward_properties.py` covers typed scalar/array/enum reads, private-data
rejection, absent allocations, short capacities, padding, concurrent owners,
property-only modules and C11/C++11 clients. `test_forward_high_rank_records.py`
compiles rank-fifteen complex record transport, checks every used extent and
empty/short-capacity behavior, and verifies literal-safe folding and parse reuse.

## Snapshot values during callbacks

An owned argument may opt into `access: "snapshot"` when its native dummy has
`intent(in)`. The bridge copies the reviewed native value into an invocation-local
allocation before calling the provider and never commits it. After the copy,
it does not access the original owning box. A synchronous callback can therefore
mutate or destroy the original owner without invalidating the provider's reads.
Existing exact-provider and intrinsic-copy suitability checks still apply.
Snapshot allocation reports the configured allocation status on checked failure;
native allocation/assignment retains its existing runtime behavior.

Forwarded procedures with callbacks require snapshot access for every owned
input. Direct read borrowing and transactional mutation remain rejected there.
The ordinary C adapter additionally requires explicit `callback_input_handles`,
a nonempty list covering its `intent(in)` opaque scalar and borrowed-array handle
inputs. This is a
reviewed lifetime promise from the consuming native integration, not proof
inferred from a `c_ptr` declaration. Output/inout handles, unknown/repeated names,
and policies without callbacks are rejected. Newly owned callback outputs retain
their existing behavior.

Python ownership locks and type checks remain unchanged. Snapshot copying makes
same-thread callback closure/reentry safe without exposing components, adding a
global registry or changing ordinary owned-handle serialization. C callers must
still synchronize object access and keep the source owner alive until copying
has completed; unsynchronized destruction from another thread is outside the
contract.

A raw capacity query may run the numerical provider and its callbacks before
reporting required sizes. Retrying such a query can repeat callback side effects.
Consuming facades should determine capacities from reviewed coordinate/shape
queries before entering callbacks when a single invocation is required.

`test_forward_snapshot_callbacks.py` compiles checked/optimized native, C11,
C++11 and Python fixtures. It covers owner destruction from a C callback,
callback mutation/closure and nested calls from Python, independent threads,
exact exception identity, protected caller outputs and metadata rejection.

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_forward_snapshot_callbacks.py -v
```

## Reviewed type-bound forwarding

Forwarding entries may set `method_receiver` to a native passed-object dummy
already listed in `owned_arguments`. `target` then selects a public binding on
that exact owned type. For public generics, `specific` must name an exact member
binding, which may be private. The bridge calls the public generic through its
owned value; it never imports a private implementation. Renamed bindings and
explicit `pass(name)` are inspected. Inheritance, deferred/external implementations
and `nopass` methods are unsupported by this protocol. Native compilation checks
the actual generic resolution. Source/provider/type identities remain explicit
consuming configuration.

Initializers that report completion in their object may opt into
`"object_status": {"argument": "self", "component": "status"}`. The component
must be an accessible default-integer scalar on the exact reviewed type. Its
value becomes call status after native return, before any transactional commit.
Nonzero status discards the trial object. This completion channel cannot combine
with a native status argument, record status or `native_status_output`. The
consuming project must review the status field's numerical meaning.

Native subroutines returning a scalar `type(...), intent(out)` record may select
`output_record`. Its policy has the same source/module/type/status/fields as
`result_record`, plus `argument` naming that required output dummy. Existing
all-field metadata, capacity checks, zero padding and success-only field copies
apply. No record layouts or descriptors cross C. Optional, pointer, allocated
or array record dummies and competing completion channels are rejected.

Literal explicit extents such as `bounds(4)` are supported in forwarding dummies
and ordinary function results. Caller array shapes are checked against the
declared literal extents; arbitrary expressions and named constants are not
evaluated by this feature. Function results are staged and copied only into an
exactly matching output buffer.

Python array-group configuration may use `input_names`:

```json
"input_names": {
  "frequency_count": {"self": "plan"}
}
```

Aliases change Python input parameter names only; native names, C symbols,
transport metadata and output dictionary keys are preserved. Defaults remain
keyed by native names. Aliases must cover actual inputs, be valid nonreserved
Python identifiers, and avoid each other and output-capacity parameters. Empty,
unused and ambiguous mappings are rejected. Reduction facades cannot combine
with this opt-in policy.

The non-executable inspection projection splits multiple type-bound bindings
into equivalent individual declarations and normalizes generic arrow spacing
for the installed parser. It preserves binding targets/access and records both
features in audit metadata. Projected numerical bodies are never compiled.
Independent method/record fixtures compile the unchanged original providers,
generated bridges and C/Python clients in checked and optimized configurations.

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_forward_methods.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_forward_output_records.py -v
```

## Owned native value objects and streaming outputs

Forwarding modules may opt into `owned_types`. Each named policy specifies
`source`, `module`, public `type`, `create`/`destroy` procedure names,
positive `allocation_status`, `copy_policy: "allocatable_value"`, and a
`component_types` list of exact `{source, module, type}` providers for nested
components. Private components are permitted: the generated bridge never reads
them. Their declarations are inspected recursively to reject pointers, procedure
components, finalizers, type-bound defined assignment, inheritance, type
parameters, unreviewed nested types and unsupported source constructs.

This structural review is necessary but does not prove the semantics of every
resource represented by an integer or other value. The consuming project must
review that intrinsic value copying is appropriate for the original type.
No type layout, allocatable descriptor or component is exposed through C.
Generated factories allocate a private box holding one native allocatable value;
destroy releases it and nulls the caller's handle slot. Repeated null destruction
succeeds. Live handles must come from the matching factory in the same library;
C callers must not forge, reuse freed or mix differently typed handles. Existing
Python `OwnedHandle` type/lifetime checks and locks apply through the consuming
`opaque_handles` policy. A handle owns native memory, not global module state.

Entries select the reviewed native dummy and access contract:

```json
"owned_arguments": {
  "state": {"type": "worker", "access": "transactional"}
}
```

`read` requires a native required scalar `type`/`class` dummy with `intent(in)`.
Required scalar `intent(out)` dummies use the [output protocol](#owned-native-subroutine-outputs).
`transactional` requires `intent(inout)`. The bridge deep-copies the reviewed
native value into an invocation-local allocation, calls the unchanged original
procedure and commits with `move_alloc` only after native success and bridge
output validation. The stable box address remains the owning C handle. Native
errors and capacity errors discard the trial value, permitting an identical
input retry without advancing state. Two object arguments must reference distinct
boxes; aliasing returns invalid status before native execution. C callers must
synchronize access to a shared mutable box. Independent boxes can run concurrently.
Allocation behavior inside native routines and intrinsic component copying still
follows the compiler/native implementation; the generator does not promise
recovery from every possible resource failure.

Reviewed rank-one arrays of native values can use a separate policy:

```json
"owned_array_arguments": {
  "items": {"type": "worker", "access": "snapshot"}
}
```

The original dummy must be required assumed-shape `type`/`class`, rank one and
`intent(in)`, with the exact reviewed provider identity. The forwarding bridge
accepts a rank-one `type(c_ptr)` input; the consuming C policy selects
`borrowed_handle_arrays` with the corresponding type tag and release symbol.
Each live box is intrinsically copied into an invocation-local native value
array before the unchanged native procedure is called. Empty lists and repeated
handles are permitted; the native routine decides whether an empty value array
is mathematically valid. Null elements return the configured invalid status.
The pointer array and native value array never transfer ownership. Private
allocatable components follow the same reviewed value-copy contract as scalar
objects; outer allocation failure uses the configured allocation status.

Owned-result destinations must differ from every borrowed array element and
ordinary owned input. Repetition within input lists is allowed. A scalar input
may also appear in a list: the list holds an independent snapshot. Python uses
the existing frozen borrowed-list validation and deterministic handle locking;
C callers keep all objects alive while the bridge reads them and synchronize
shared access. Closure during a callback is permitted only after the native
integration has prepared the reviewed snapshots described below.
Mutable/optional object arrays are rejected. Synchronous callbacks may accompany
snapshot arrays: the forwarding bridge copies every input value before native
execution, so later callback mutation or closure of the original handles cannot
change those snapshots. In the C policy, explicitly include every borrowed handle
array name in `callback_input_handles`, alongside any scalar snapshot inputs.
This is a reviewed lifetime promise by the native integration; a `c_ptr` array
declaration alone does not establish it. An unreviewed C array/callback combination
is rejected. The pointer list remains borrowed; foreign callback code must not
retain it. Python freezes the input list and validates and locks its elements
before entering native code, using the existing per-call callback error handling.
`test_forward_array_snapshot_callbacks.py` checks repeated and empty lists,
source-list mutation, source closure, nesting, concurrency, exact Python exceptions,
unchanged error buffers and strict C11/C++11 clients in checked/optimized builds.
Reviewed numeric `rank_dispatch` can accompany the snapshots: shape validation, destination/list
alias checks and copying occur before the selected native call. Function
dispatch retains its existing single required numeric-input and owned/capacity
result restrictions. The object array itself remains fixed-rank; see the
multidimensional-object-array policy below for its additional shape review.
No project-specific native types or numerical operations are built into the
generator. `test_owned_array_rank_dispatch.py` verifies ranks 1..15, empty and
repeated lists, rollback, alias/null/wrong/closed handles, invalid shapes,
capacity outputs and threaded checked/optimized C/C++/Python calls.

`test_forward_object_arrays.py` checks independent nested-value counters,
optional numerical weights, empty/repeated inputs, scalar/list overlap,
destination alias rejection, null/wrong/closed elements, native failure rollback,
capacities and concurrent calls in checked/optimized Fortran, C11/C++11 and Python.

Mutable owned entries reject borrowed callbacks and retained native allocatable
bridge outputs. For allocated native output arguments, select `output_capacity`
so validation occurs before state commit rather than later in the C transport:

```json
"output_capacity": {
  "values": {"sizes": ["rows_used", "frames_used"], "allow_unallocated": false},
  "times": {"sizes": ["times_used"], "allow_unallocated": false}
}
```

Each selected argument must be an allocated numeric or logical native output of reviewed
rank 1 through 15. Optional outputs become required bridge outputs and are always
requested. The entry's ordinary `shapes` define caller capacities, while new
integer `sizes` report each actual native extent. Every field is checked before
field data are copied. Insufficient capacity reports required extents and the
configured invalid status, with no object commit. Oversized successful buffers
are zero-padded. A permitted unallocated field has zero used extents. This protocol
can also be used without an object. It is distinct from `allocatable_outputs`,
which leaves allocation checks to the outer exact-size C adapter.

On native errors, used sizes are zero. Transport errors may prevent metadata
publication; inspect status before reading other outputs. Complex C buffers retain
the existing success-only publication rule. A successful empty array may still
have nonzero extents in other axes, so callers must honor every reported extent.
The consuming C policy uses explicit output capacities, ordinary output arrays
and `opaque_handles`; it must not configure these fields as `allocatable_outputs`.
Native completion codes with usable data can use `native_status_output` before
capacity validation and state commit. Deciding those codes is project policy.

Numeric/logical function results can combine `result_capacity` with reviewed
allocated side outputs in `output_capacity`. The generator reports all actual
extents, validates every selected capacity, then copies the result and side
outputs together. Native errors leave used extents zero. Logical buffers are
initialized to false and use the existing C `logical_outputs` integer mapping;
the C policy also selects its logical staging `output_error_status`. Python
decodes logical arrays to NumPy booleans. `publish_on_error` retains its existing
C publication rules. This does not add object-array outputs or ordinary output
arguments to owned-result function policies.

`test_forward_logical_capacity.py` compiles allocated logical function results
and real results with independently sized optional logical side outputs. It
checks empty/padded arrays, nondefault C flag encodings, native errors, joint
capacity failure without partial array copies, and strict C11/C++11/Python
clients in checked and optimized builds.

`test_forward_capacity.py` and `test_forward_objects.py` compile independent
Fortran providers and C11/C++11/Python clients in checked and optimized profiles.
They cover private nested allocations, wrong/closed/null handles, repeated close,
capacity retry, native-error rollback, completed warnings, empty extents, padding,
optional-array presence, alias rejection and concurrent independent objects.
The generator reads declarations and emits adapters; it never copies numerical
procedure bodies. Project type names, numerical policies and Python stream
classes belong in consuming configurations and integration layers.

## Optional enums and in-place native callbacks

Reviewed `character_inputs` may also appear in `optional_scalars`. C receives
an integer presence flag and an integer enum. With flag zero the enum is ignored
and the original native argument remains absent; with flag one the enum is
validated and decoded. Python `None` preserves absence. Configured numerical
or enum defaults are rejected for presence-controlled inputs, so the consuming
native procedure remains authoritative for defaults and argument conflicts.

Forwarding recipes for reviewed record-result functions and subroutines may specify
`callback_adapters`. Each entry identifies the native callback's exact `source`,
`module`, `interface`, `category` (`real` or `complex`), `rank` (one through three)
and `lifetime` (`call`). The generator verifies a non-pure abstract subroutine
with one assumed-shape `intent(inout)` array of the configured kind. It emits a
paired input/output callback and an invocation-local adapter which copies the
paired result back into the original segment. No procedure body is copied.
Other signatures, ownership attributes and retained callbacks are rejected.

`mode: "array_subroutine"` may additionally name a trailing default-integer
`intent(out)` status through `native_status_argument`. The bridge interface then
appends `fb_native_status` to its reviewed array arguments. Its C callback policy
must select that generated name as its own `native_status_argument`, so foreign
success/failure is visible to the native algorithm before it returns. The
generated interface name has a `_status` suffix; `interface_name(rule)` in
`forward_array_subroutines.py` computes it. Explicitly recursive non-pure native
array callback interfaces are accepted. Pure callbacks retain their separate
contracts.

An optional array-subroutine callback can be required at this bridge boundary
with `promote_optional: true`. It is always passed to the native routine; use
another reviewed entry to preserve native absence. Promotion is accepted only
for actually optional callbacks and only with the explicit true value. Native
status propagation, optional promotion, exception identity, failure staging,
reentry and independent concurrent callbacks are compiled in
`test_forward_callback_native_status.py` for checked/optimized C11/C++11/Python.

The paired callback can use the existing `nullable_callbacks` policy: a null C
function or Python `None` preserves actual optional absence. Per-call pointers,
scratch arrays and failure state permit nested/concurrent calls without global
mutable state. Adapter allocation failure returns the configured invalid status
before result data is copied. Existing callback transport handles foreign errors
and Python exception identity; callers must keep callbacks and contexts alive
until return. Consuming projects must review their native reentry behavior.

Independent `test_forward_procedures.py` and `test_optional_characters.py`
fixtures cover checked/optimized Fortran, C11/C++11 and Python, private abstract
interfaces, higher-rank arrays, enum absence, native argument conflicts, nested
calls and concurrent calls. Project-specific recipes and Python conventions
remain outside this tool directory.

## Initialized outputs, allocated outputs and rank offsets

Forwarding entries can opt into three additional reviewed protocols:

```json
"initialize_inout": {"result": "this entry selects zero as the initial buffer"},
"allocatable_outputs": ["frequencies", "times"],
"rank_dispatch": {
  "arrays": {"x": "x_shape", "result": "result_shape"},
  "minimum_rank": 1,
  "maximum_rank": 14,
  "rank_offsets": {"result": 1}
}
```

`initialize_inout` exposes a required numeric native inout array as an output,
initializes its entire buffer to zero and passes it to the unchanged provider.
Each name requires a short review reason. This selects an explicit initial-value
contract; the generator does not infer that a native routine ignores its input.
It rejects optional, owned, pointer and nonnumeric buffers.

`allocatable_outputs` retains reviewed nonpointer numeric native output arrays
as allocatable inside the Fortran bridge. Native optional allocated outputs
become required outputs of this entry and are always requested. The consuming C
policy must also select `allocatable_outputs`, explicit output dimensions and an
`output_error_status`; native descriptors/ownership never cross C. These are
exact-size outputs, distinct from the caller-capacity record protocol.

`rank_offsets` is optional. Its integer offsets relate each native array rank
to the dispatch rank; omitted offsets are zero. The first shape vector determines
the dispatch rank after subtracting its offset. Every array rank, including the
ends of the reviewed interval, must remain between zero and fifteen. Shape-vector
lengths and flat-buffer products are checked before local pointer association.
Positive and negative offsets support adding or removing dimensions without
emitting hundreds of fixed-rank entry points. Native shape relationships are
still checked by the original provider.

## Native completion-status channel

A forwarding entry with a native integer status output may opt into:

```json
"native_status_output": {"argument": "completion", "completed": [0, 2]}
```

The new integer output retains the original native code. Reviewed completed
codes map the bridge call status to zero, allowing allocated results to be
validated and published even when a native completion code conveys a warning.
Other native codes retain their call status. Completed codes must be distinct
signed C integers and include zero. Negative codes must be explicitly listed;
this permits native failure diagnostics to be transferred when their buffers are
valid. No negative code is accepted implicitly. The new output cannot shadow an existing
argument. Read completion metadata only when the final C call status is zero;
transport, capacity or callback errors can prevent result publication.
Choosing which native codes have valid data belongs to the consuming project.

For a reviewed native contract in which every nonnegative status carries usable
results, `"completed": "nonnegative"` accepts the entire nonnegative C-integer
range. This supports iteration counts and other open-ended completion codes
without enumerating them. With this selector, negative native codes remain call failures. The exact
native code is retained; accepted codes still require successful result
validation and sufficient output capacities before publication or owner commit.
The generator assigns no mathematical meaning to the codes. The consumer must
review the provider's contract before selecting this policy. Existing explicit
code lists retain their behavior.

`test_nonnegative_native_status.py` exercises zero, positive, maximum signed-int
and negative boundary codes through checked/optimized Fortran, C11, C++11 and
Python clients, including short-capacity rollback and empty results.

Validation on Windows used GNU Fortran 16.2.0 (MinGW-UCRT r3) and GNU Fortran
17.0.0 20261129, each with matching GCC/G++. With the selected compiler directory
first on `PATH` and the generator/test directories on `PYTHONPATH`, the command
was `python -m unittest test_nonnegative_native_status -v`. Both compiler runs
passed. The fixture compiles with `-std=f2018 -fimplicit-none
-Werror=implicit-interface` and both `-O0 -g -fcheck=all -ftrapv` and `-O3`;
its C11/C++11 clients use `-pedantic-errors -Wall -Wextra -Werror`.

Forwarded scalar functions may declare their intrinsic result type in the
function prefix instead of a separate local declaration. The supported types
remain the configured real/complex kind, default integer and default logical.
Separate ownership or shape attributes on such prefix-only results are rejected.
The independent `test_forward_buffers.py` fixture checks initialized/allocated
outputs, rank addition/removal through rank fifteen, typed results, completion
codes, callback absence/failure, nested calls and concurrent calls in checked
and optimized builds.

Native array-procedure arguments named `kind` are supported. The emitter obtains
the default integer kind in module scope for these adapters, so the argument
does not hide the intrinsic used by the native/C kind compatibility check.
The character-enum fixture compiles this case in checked and optimized builds
and exercises C11, C++11 and generated Python calls.

## Complex-valued scalar callbacks

`complex_to_complex` and `complex_and_integer_to_complex` support reviewed
non-pure native functions of a complex scalar, optionally followed by a default
integer, returning the configured complex kind. Explicit result declarations and
typed complex function prefixes are recognized. Pure interfaces, explicit integer
kinds, array inputs/results and pointer attributes are rejected.

```json
"callbacks": {
  "func": {"interface": "scalar_function", "signature": "complex_to_complex",
           "context": "func_context", "error_status": 9},
  "derivative": {"interface": "scalar_derivative", "signature": "complex_and_integer_to_complex",
                 "context": "derivative_context", "error_status": 9}
},
"nullable_callbacks": ["derivative"]
```

The C functions return int status and receive real/imaginary input doubles by
value, an optional C int, separate result real/imaginary double pointers and a
borrowed context pointer. Return zero after writing both result components.
Nonzero callback status maps to the configured positive call error status,
preserves outputs and suppresses later foreign callback invocations. No C complex
return layout is used. NaN/infinity values are transported; numerical acceptance
belongs to the consuming native procedure.

Python callbacks receive Python complex and, where applicable, int arguments.
They may return a numeric scalar, including a NumPy zero-dimensional numeric
value. Nonnumeric/nonscalar results raise TypeError. Original BaseException
identity and output protection follow the existing callback frame rules.
Optional complex-function callbacks may opt into `nullable_callbacks`: C NULL or
Python None preserves actual native absence, without a fabricated callback.
Required callback behavior is unchanged. The independent fixtures cover C/C++/
Python, checked/optimized builds, contexts, absence, failures, signed zero,
nonfinite components, nested calls and concurrent calls.

## Complex predicate callbacks

The reviewed signatures `complex_to_logical` and `two_complex_to_logical`
transport non-pure native functions of one or two complex scalars returning
default logical. Native interfaces may use `logical function f(...)` or an
explicit logical `result(...)`. Complex inputs must use the configured kind.
Other result kinds, array inputs, pointer attributes and pure interfaces are
rejected. No compiler complex or logical representation crosses C.

```json
"callbacks": {
  "select": {
    "interface": "eigenvalue_selector",
    "signature": "complex_to_logical",
    "context": "select_context",
    "error_status": 17
  }
},
"nullable_callbacks": ["select"]
```

The C callbacks return `int` and receive `(double real, double imag, void *context)`
or two real/imaginary pairs followed by context. Return exactly 0 for false or 1
for true. Other values produce the positive configured call status, preserve all
outputs and suppress subsequent callbacks in that call. Calls are synchronous;
contexts may be null and may be mutated by these non-pure callbacks. The callback
and context must remain valid until return. Never unwind a foreign exception
through Fortran.

Python receives Python complex scalars and must return bool or NumPy bool_.
Invalid result types raise TypeError. Callback exceptions, including BaseException,
are deferred and re-raised with original identity before publishing caller
outputs. The independent fixtures cover mixed real/predicate callbacks, nested
calls and concurrent calls; consuming native algorithms still require their own
reentry review.

The opt-in `nullable_callbacks` list supports these reviewed predicates and the
complex-valued scalar signatures above. Every selected dummy must be native
OPTIONAL. Its C null function pointer or Python None means actual native absence,
preserving PRESENT/default behavior.
Generated Python methods default it to None. The adapter uses a per-call native
procedure pointer, without saved or global state. Other callbacks retain their
existing required C/Python behavior, even when their native dummy is optional.
The independent tests exercise both absence and supplied callbacks in checked
and optimized C11/C++11/Python builds.

Malformed callback-signature values are rejected with ValueError, including
nonscalar/list values. These cases are included in the passing regression suite.

## Public scalar constants

The optional `constants` object selects public, locally declared scalar
`PARAMETER` entities. Each entry supplies `symbol` and a printable ASCII
`description`. Default integer, configured real/complex kind, and default logical
parameters are supported. Logical entries additionally require distinct C-int
`logical_values`, for example `{"false": 0, "true": 1}`. Arrays, characters,
explicit integer kinds, mutable variables, imported reexports and standalone
PARAMETER statements are not supported by this initial policy.

```json
"constants": {
  "maximum_order": {"symbol": "example_maximum_order", "description": "Read the native order limit."}
}
```

The generated C subroutine writes `value` and status 0 through valid nonnull,
nonoverlapping output pointers. Integers/logicals use C int; real values use
double; complex values use a real/imaginary double pair. Pure recursive getters
read the compiled native parameter directly. The generator never evaluates its
initializer or copies a literal value into Python. Rebuilding the native module
and its dependent getters changes returned values without regenerating Python.
Python array groups may include constant-only manifests; getters take no inputs
and return int, float, complex or bool. Complex getters accept a zero-dimensional
`complex128` output buffer under the existing scalar-result rules.

Constant exports participate in symbol collisions, public coverage, dependency
planning, freshness checking and generated contract documentation. Generated
exports remain covered when another consuming manifest excludes them: exclusions
describe that manifest, and cannot erase an interface supplied elsewhere.
Independent checked/optimized C11/C++11/Python fixtures cover computed parameters,
type rejection, mixed procedure/constant manifests, recompiled values, signed zero,
logical mappings and concurrent reads.

## Logical outputs

`logical_outputs` maps reviewed default-kind native `logical, intent(out)`
arguments to distinct C-int values, for example
`{"used_dense": {"false": 0, "true": 1}}`. The adapter calls native code with a
local Fortran logical and encodes the result into a caller-owned C `int` output.
Neither Fortran logical layout nor C/C++ bool representation crosses the ABI.
Generated Python methods return bool for scalars and NumPy boolean arrays for
assumed-shape ranks one through fifteen. Other logical kinds, INOUT,
logical-array inputs without forwarding conversion, and allocatable logical
native outputs remain unsupported.

Array outputs use reviewed `shapes`, ordinary explicit C-int element buffers and
local native logical stages. Supply positive `output_error_status` for stage
allocation failures. Dimensions/flags and nonempty element counts are checked
before native execution; a count above the default/C integer maximum returns
`invalid_status`. Empty extents are permitted when the configured minima allow
them. Presence-controlled arrays use the existing `optional_outputs` protocol;
promoted optional arrays use `required_optional_outputs`. Required/promoted
stages publish native failure metadata by default, so the reviewed native procedure must
define every element on every return path. Optional stages publish only on
native success. Caller-provided Python `out` arrays hold the mapped C integers;
the result object contains separate decoded boolean arrays. No Fortran logical
layout or C/C++ bool layout is assumed.

For a required or promoted result defined only on native success, add
`"publish_on_error": false` to that result's mapping, for example
`{"mask": {"false": 0, "true": 1, "publish_on_error": false}}`.
The C adapter then reads and publishes that native logical stage only on status
zero, preserving the caller's integer buffer on failure. The omitted/default
policy remains publication of native failure metadata. The field must be a JSON
boolean and is rejected for presence-controlled optional outputs, which already
publish only on success. This policy applies to scalars and arrays and is
recorded in coverage, Python metadata and the C header.

By default, required outputs and `required_optional_outputs` retain native failure metadata;
the reviewed native procedure must define those outputs on every return path.
Combining `logical_outputs` with `optional_outputs` preserves absence and publishes
only on native success; Python returns None for absence/failure. Invalid adapter
dimensions/flags preserve outputs before native execution. Fill-callback failures
return before logical result publication; original Python callback exceptions
are re-raised. No global state is introduced. Coverage and shape tables record
the integer mappings.

The independent `test_logical_outputs.py` and `test_logical_array_outputs.py` fixtures cover nonstandard mappings,
required/promoted/optional outputs, native failure metadata, empty arrays,
invalid flags/extents, strict C11/C++11 clients, Python booleans, callback exception
identity and concurrent calls in checked/optimized builds.
The complete generator suite passed 248 tests on December 11, 2026, using
GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental) on Windows with Python 3.13.3
and fparser 0.2.5. This does not establish another project's compiled integration.

## Complex scalar values and fixed character inputs

Complex scalar INTENT(IN/OUT) arguments use caller-owned buffers containing
real and imaginary doubles, in that order. No native complex representation
crosses C. Buffers must be valid, nonnull and nonoverlapping. Scalar inputs are
decoded into ordinally named local complex values; scalar outputs publish only
on status zero, preserving caller buffers on failure. Optional complex scalar
inputs use `optional_scalars` presence flags and preserve native defaults when
absent. Optional complex scalar outputs use the existing `optional_outputs`
selection and success-only publication rules. Complex INTENT(INOUT) remains
unsupported.

Python accepts numeric scalars and returns Python `complex` results. A supplied
scalar output buffer must be a writable, aligned, native-endian zero-dimensional
`complex128` array. Subroutines accept it in the `out` mapping; a complex scalar
function accepts it directly as `out=array`. The returned result remains a
Python complex value. Output staging also protects these buffers when a Python
callback raises. Present zero and absent optional inputs are distinct.

The `array_functions` schema also supports scalar and explicit rank-one/two
complex results. Existing size-from-input result-extent rules remain in force.
Scalar functions can declare their intrinsic return type in the procedure
prefix or in a result declaration. Configured real/complex kind restrictions
still apply. Existing real scalar function signatures are unchanged.

`character_inputs` accepts scalar default-kind `character(*)` and literal
`character(n)`/`character(len=n)` inputs. For a literal fixed length, every
reviewed enum choice must have exactly that length. No truncation or padding
policy is inferred. Symbolic lengths and nondefault character kinds remain
unsupported; the existing printable-ASCII and enum validation rules still apply.
Only C integer enums cross the ABI, including for native length-one options.

The independent `test_complex_scalars.py` and `test_fixed_character_inputs.py`
fixtures compile checked and optimized Fortran with strict C11/C++11 clients.
They exercise exact fixed lengths, a maximum-length native scalar argument name,
optional presence, failure canaries, zero-dimensional output buffers, scalar and
array function results, signed zero/NaN/infinity components, endian conversion,
alias rejection, nested callbacks, original exception identity and concurrency.

## Fixed input buffers and optional numeric arrays

`optional_arrays` accepts reviewed native OPTIONAL INTENT(IN) real, integer or
complex arrays of rank one through fifteen. Each argument maps to a distinct
presence flag. Existing real-array configurations keep their C declarations and
presence semantics. Complex inputs are decoded only when present; integer-kind
policies still select default, fixed-width 32-bit or fixed-width 64-bit integers.
Python accepts `None` for absence, including a distinction from present empty
arrays, and allocates correctly typed ignored buffers. All C pointers remain
required, valid, full-sized and nonoverlapping even when deselected.

Native literal explicit-shape input arrays require a reviewed mapping:

```json
{
  "explicit_input_shapes": {"indices": [2], "weights": [2, 3], "empty": [0]},
  "optional_arrays": {"indices": "has_indices", "weights": "has_weights"},
  "required_optional_outputs": ["count"]
}
```

Every configured native declaration must have exactly those literal nonnegative
extents, omitted lower bounds and numeric INTENT(IN). Ranks one through fifteen
and extents representable as nonnegative C ints are supported. Symbolic bound
expressions and explicitly written lower bounds remain unsupported. The usual
`shapes` map still associates axes with reviewed dimension names. The generator
derives fixed dimension values, rejects conflicting/minimum-incompatible policies,
and guards matching C extents before native execution or output writes. Python
derives these constants automatically, validates supplied array shapes and needs
no caller-provided dimensions when all defining inputs are absent. Literal native
declarations already state shape, so redundant trailing shape comments are not
required. Constrained assumed-shape arguments retain their readable shape comments
and structured review requirements.

`required_optional_outputs` explicitly promotes selected native OPTIONAL
INTENT(OUT) numeric arguments to required, always-present C output buffers. It
adds no selection flags or local optional-output staging. Ordinary adapter
publication rules apply: real/integer scalar failure metadata is returned,
whereas complex outputs retain the existing success-only publication contract
and callback failures retain their existing output protection. Inspect status
before interpreting unsuccessful results. This policy differs from
`optional_outputs`, whose deselected/unsuccessful results preserve caller buffers
and become Python `None`. Required status arguments, nonoptional native outputs,
conflicting policies and unsupported categories are rejected.

The independent `test_numeric_input_arrays.py` fixture compiles checked and
optimized Fortran with strict C11/C++11 clients. It covers all combinations of
integer/complex/fixed-width/rank-four optional arrays and fixed empty inputs,
exact literal-size guards, selected native failures returning count metadata,
correct Python placeholder dtypes, concurrent callers and a dedicated flat
rank-fifteen optional complex input path. Existing optional-array fixtures also
cover unchanged real-array behavior and the broadened numeric/rank policies.

## Explicit adapter reentry

An explicit-array entry can opt into `"recursive_adapter": true`. This emits a
`recursive subroutine` adapter even when the entry has no callback or opaque
handle policy. The option must be a JSON boolean. Omitting it or setting false
preserves the previous declaration; callback/handle adapters remain recursive
under their existing rules. C signatures and buffer contracts are unchanged.

Use this only after reviewing the consuming native call chain for reentry and
independent local storage. It does not make nonrecursive native dependencies
safe, add synchronization, or establish numerical thread safety. Consuming
SVD/QR entries opt in after a checked concurrent regression exposed the adapter's
own compiler recursion guard. The independent `test_recursive_adapter.py`
fixture deterministically reenters the same callback-free adapter through a
native C interface, with both checked and optimized builds, strict C/C++ callers
and concurrent Python calls. It contains no consuming-project names or policies.

## Native optional outputs, scalar inputs and character choices

Reviewed subroutine policies can combine the following independent mappings:

```json
{
  "optional_outputs": {"rank": "want_rank", "pivots": "want_pivots"},
  "output_error_status": 6,
  "optional_scalars": {"rcond": "has_rcond"},
  "character_inputs": {"method": {"auto": 0, "qr": 1, "svd": 2}}
}
```

`optional_outputs` requires native OPTIONAL INTENT(OUT) numeric arguments:
real/integer/complex scalars or arrays of rank 1 through 15. Complex scalars use
double-pair buffers as described above. Supply a positive C-int
`output_error_status` for temporary allocation failures. Presence flags are new,
distinct C inputs accepting exactly 0 or 1. Absent native arguments receive
unallocated allocatable actuals. Present outputs use local storage and publish
only after native success and other output validation. Absence, native failure
and callback/transport failure preserve optional caller buffers. Buffers must
remain valid and full-sized even when absent; they must not alias other buffers.
Python returns `None` for absent or unsuccessful optional results, preserving
any supplied buffer; successful selected arrays preserve supplied-buffer identity.

`optional_scalars` requires native OPTIONAL INTENT(IN) numeric scalars.
The C signature includes a presence flag and a placeholder, passed by value for
real/integer inputs or through a double-pair buffer for complex inputs. Zero means
absent and ignores the placeholder; one means present, including an explicit
numeric zero. Python hides the flags and accepts `None` for absence. Do not
configure Python defaults for these inputs: the native implementation owns its
default calculation. Existing default/fixed-width integer policies still apply.

`character_inputs` requires a native scalar default-kind character INTENT(IN) argument,
which may be optional. Each reviewed literal maps to a unique signed 32-bit C
integer. There must be 1 through 256 choices, each 1 through 128 printable ASCII
characters. Invalid enums return the configured invalid status before native
execution. A deferred-length local preserves the selected literal's exact length,
including trailing blanks. Character representations never cross C. Python accepts
a configured literal or integer enum, rejects booleans/nonintegers/unknown choices,
and permits a configured literal or integer default. Every selected character
argument is passed to native code; this policy does not model character absence.
Literal fixed-length arguments require exact-length choices as described above.

The generator validates native category/rank/intent and rejects conflicting
argument policies. The independent `test_optional_outputs.py`,
`test_optional_scalars.py` and `test_character_inputs.py` fixtures compile checked
and optimized Fortran plus strict C11/C++11 clients. They cover presence
combinations, zero extents, failure canaries, long names/literals, exact character
lengths, integer extrema, native defaults and concurrent calls. SciFort's SVD/QR
configuration is a consuming integration of these reusable transport features.

This is an original MIT-licensed, project-independent generator under development
inside SciFort. All project names, source paths, symbol names, kind names, and
argument policies come from a JSON manifest. Its independent arithmetic fixture
does not depend on SciFort. The intended extraction boundary is this directory;
SciFort configuration and integration artifacts remain in the parent project.

## Cross-project compatibility targets

The generator is intended to serve SciFort,
[fstatsmodels](https://github.com/Beliavsky/fstatsmodels) and
[fscikit-learn](https://github.com/Beliavsky/fscikit-learn). This is a development
requirement, not a claim that the latter two projects have working generated
bindings today. The independent arithmetic fixture establishes basic
project independence; it does not validate those projects' numerical APIs,
build dependencies or object lifetimes.

Current implementation and ABI work is focused on SciFort. Defer integration
with fstatsmodels and fscikit-learn until explicitly requested; their needs
guide reusable design, not the current implementation scope. In particular,
the next int64 work should first serve SciFort interfaces and independent
generator fixtures. Cross-project integration is not a prerequisite for
improving SciFort's ABI.

Keep three layers separate:

1. The reusable parser, contract validation, C/Fortran generation, Python
   runtime, dependency planning and tests belong in this tool directory.
2. Each consuming project owns its manifests, symbol prefix, kind mapping,
   status/option/RNG policies, shape contracts, dependency configuration and
   thin native bridge procedures. Do not embed a project's names, layouts or
   numerical conventions in reusable generation logic.
3. Each project owns its Python package and ergonomic model/result interfaces.
   Generate transport and ownership plumbing where supported; preserve
   project-specific fit, predict, inference and missing-value semantics in
   that project's bridge/facade layer.

Representative integration targets are:

| Project | First compiled integration | Requirements to exercise |
| --- | --- | --- |
| SciFort | Existing array utilities and persistent samplers | Shapes, flags, explicit RNG, buffers and handle lifetime |
| fstatsmodels | OLS with coefficient and covariance retrieval | A returned derived-type result, optional fitting options, array results and diagnostics |
| fscikit-learn | A fitted scaler or linear regressor with transform/predict | Type-bound methods behind owning handles, feature dimensions and repeated calls |

The latter two rows are proposed validation cases, not implemented interfaces.
Inspect each exact native interface before designing its manifest. In
particular, fstatsmodels' public OLS example returns a `regression_results`
object; the inspected fscikit-learn sources use estimator types, sparse
matrices and allocatable results, and its FPM configuration includes vendored
dependencies. Do not assume the existing scalar/array subset wraps these
directly or that the present build planner covers their complete dependency
graphs.

Prioritize shared capabilities with concrete uses across these projects:

- Explicit int32/int64 scalar and array contracts, checked conversions and
  Python dtypes. Sparse indices and large dimensions need an explicit width
  and index-base policy; do not silently narrow them.
- Stateful fit/predict/result objects using reviewed native bridges and opaque
  owning handles, with dimension queries and caller-owned output buffers.
  Allocatable arrays and derived-type layouts must remain inside Fortran.
- Explicit variable-output capacity/query protocols, optional arguments,
  enum/string options and status/diagnostic policies. Do not guess these from
  procedure names or expose compiler-dependent character descriptors.
- Project-selectable source roots and dependency/link inputs, plus isolated
  builds that account for vendored numerical code and module-name collisions.

Require a small native/C/Python agreement test from each target project before
claiming cross-project support. Include invalid shapes/options, output sizing,
close/use-after-close behavior and build reproducibility where relevant.
Keep generator regression fixtures small and independent of the consuming
repositories; put full numerical comparisons in each project. Do not copy
numerical implementations into the generator to make integration tests pass.

There should be one maintained generator implementation, eventually published
as a separately versioned tool. Consumers should pin that version and own
their configuration and checked-in artifacts. While development remains in
SciFort, preserve this directory as the extraction boundary rather than
creating diverging copies in the other projects. Python facades can use the
generated C ABI; future R, MATLAB and Octave interfaces should reuse it.

Version 0.3 supports private-by-default modules with explicit public exports,
directly defined functions with `result(...)`, explicit scalar `real(kind)`
argument/result declarations, and `intent(in)` inputs. Elemental functions can
also receive a bulk wrapper with one varying input and uniform scalar parameters.
The native real kind and its module are configured; conversion to/from
`c_double` is explicit. SciFort's initial integration uses binary64 throughout.
Rank-one/rank-two arrays and rank-three through rank-fifteen numeric input/output arrays can receive explicit-shape
`bind(c)` adapters, with a native integer status output or an explicitly
configured synthetic call status. Their native
implementations are unchanged; no C implementation or pointer conversion is needed.
Scalar-result functions with array inputs use the separate `array_functions`
pattern described below, including explicit promotion of optional real arrays.

The generator uses [fparser 0.2.5](https://pypi.org/project/fparser/0.2.5/)
to parse Fortran syntax. It does not parse declarations using regular expressions
or copy numerical implementations. Python 3.10+ and the pinned parser are needed
only to regenerate/check artifacts. Ordinary FPM builds use checked-in wrappers
and do not need Python or fparser.

## Regeneration

For normal development, use the unified reviewed-interface workflow:

```text
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check
```

The pipeline now uses a local content-addressed cache by default at
`build/cabi-generator-cache`. Add `--timing` to print elapsed seconds and cache
statistics. `--check` can read this cache but never creates or updates it.
`--no-cache` ignores disk entries while retaining current-run parse/result reuse;
`--cache-dir PATH` selects a different local cache. Individual generator commands
retain their existing uncached behavior. See the
[incremental-generation guide](../../docs/cabi_generator_incremental.md) for
invalidation rules, reproducibility checks and measured local results.

In-memory parser trees use a least-recently-used cache capped at 16 sources.
Evicted sources are reparsed when needed; the cap does not change generated
artifacts or persistent result-cache validation. Programmatic callers can set
`GenerationCache(max_trees=...)`: zero disables tree retention and `None`
retains all trees. The bounded default avoids retaining every parsed source
throughout a large generation or inventory run.

On a Python bundle miss, unchanged array groups can reuse their rendered methods
and metadata independently. Group settings, native sources, manifests, referenced
release declarations and scalar-group collision names determine reuse. Enclosing
package assembly and changed groups still run. Direct array-helper callers with
custom formatters retain uncached validation/execution. This optimization does
not alter generated public interfaces or introduce project-specific behavior.

This refreshes/checks C wrappers, Python artifacts, dependency build inputs,
aggregate header and combined coverage together. The individual commands below
remain useful for debugging but do not update the complete build plan.


From the SciFort repository root, in CMD:

```text
python -m pip install -r tools/cabi_generator/requirements.txt
python tools/cabi_generator/generate.py bindings/cabi_config/manifests.json --batch
python tools/cabi_generator/generate.py bindings/cabi_config/manifests.json --batch --check
```

The configuration path is relative to the current directory. `--root PATH`
sets the base for all source and output paths in the manifest. The command
produces a Fortran module, a C/C++ header, and a JSON coverage record. Output
contains no timestamps or absolute paths; the source SHA-256 uses UTF-8 with
line endings normalized to LF, so Windows and Unix checkouts agree. `--check`
exits nonzero if any artifact
is missing or differs, and never writes files. Invalid manifests and unsupported
selected interfaces are rejected before outputs are written.

`--batch` reads a nonempty JSON list of manifest paths relative to the list file.
It validates every manifest and rejects duplicate outputs/symbols or outputs that
would overwrite any source/configuration before writing. `--check` works with
single manifests and batches and never changes artifacts. File-system failures
during writing are not transactional; correct the failure and regenerate.

## Configuration and contract

### Known-size allocatable outputs

An opt-in subroutine policy can stage native allocatable results inside Fortran
and copy them to explicit-shape caller buffers after successful validation:

```json
"allocatable_outputs": ["roots", "values"],
"output_error_status": 3,
"dimension_inputs": {"nz": "nt"}
```

The ordinary `shapes` policy still declares the C buffer shapes, for example
`roots: ["nz"]` and `values: ["nz"]`. The native declarations must be
nonoptional `allocatable, intent(out)` numeric arrays of rank one through fifteen.
Real, default/fixed-width integer and complex arrays use their existing type
policies. Allocatable inputs, inout arrays and allocatable function results are
not supported by this policy. Every selected native allocation must be listed;
unconfigured allocatable arguments remain rejected.

The adapter passes local allocatables to the native procedure. If native status
is nonzero, it returns without publishing these result buffers. On success it
checks that every selected result is allocated and has the exact configured
shape before copying any selected result. Missing or wrong-sized allocations
return the configured positive `output_error_status`; the caller's selected
buffers remain unchanged. Other native outputs retain their existing semantics.
Complex arrays retain the existing interleaved-double C layout. No allocator,
descriptor, ownership transfer or compiler-specific object layout crosses C.
Local native allocations are released when the adapter returns. This adds a
copy; it does not promise direct computation into the caller's memory.

`dimension_inputs` maps dimensions to required native integer scalar inputs.
The adapter checks equality before any native call. Python infers these extents
from the scalars, allocates exactly sized results, and validates supplied `out`
buffers against those shapes. A dimension cannot simultaneously use a Python
output-dimension default. Counts, dimensions, status policies and native result
semantics remain explicit project configuration, rather than inferred from
procedure names or executable allocation statements.

A scalar-derived dimension may also use a reviewed nonnegative constant offset:

```json
"dimension_inputs": {"count": {"argument": "n", "offset": 1}}
```

This requires `count == n+1`, as for results containing orders zero through n.
The offset must be a nonnegative C int, and the declared dimension minimum must
be at least the offset. C checks `count - offset == n` after the dimension
minimum guard, avoiding addition overflow in the native integer kind. Python
adds using its integer arithmetic, then validates the C extent range before
allocating. Negative offsets, arbitrary expressions, optional/noninteger inputs
and malformed rule objects are rejected. The existing string form remains
unchanged and means offset zero. Both policy forms are recorded in generated
metadata, headers and shape reports. Independent compiled tests include zero-based
native allocations and rejected INT_MIN/INT_MAX inputs.

A positive C-int `multiplier` may be added to the offset object, for example
`{"argument": "m", "multiplier": 2, "offset": 1}` for extent `2*m+1`.
The adapter first rejects extents below the offset, then checks the remainder
and quotient of `(extent-offset)/multiplier`. It never multiplies an unchecked
C integer. Python uses unbounded integers before checking the final C extent.
The multiplier defaults to one; zero, negative, Boolean and noninteger values
are rejected. No expression strings are executed.

Numeric subroutine input/output arrays and staged allocatable outputs now
support ranks through fifteen. Complex rank-six arrays use physical Fortran shape
`(2,d1,d2,d3,d4,d5,d6)`, preserving the same component-first interleaving used at lower
ranks. Optional arrays remain limited to real rank one through three, and
higher-rank function results remain unsupported. The independent
`test_rank_four_affine.py` fixture checks all numeric categories, zero extents,
C/C++ clients, Python conversion/caller buffers, lower-bound rebasing,
transactional publication and affine overflow guards in checked and optimized
builds. It has no SciFort dependency.

The independent `test_rank_five_six.py` fixture compiles both new ranks for
real, integer and complex data with C11, C++11 and Python clients in checked
and optimized builds. It verifies sixth-axis shape annotations, caller-owned
buffers, strided/endian input conversion, empty extents, non-unit lower bounds
and atomic publication of multiple allocated outputs, including native errors,
missing results and one incorrectly sized allocation. Rank-eleven arrays,
higher-rank `intent(inout)` tensors and optional inputs above rank three remain
rejected. No project-specific names or reduction policies enter the generator.


This first contract covers results whose sizes are known before computation.
It intentionally requires exact buffer sizes; spare-capacity buffers, ragged
results and sizes discovered only during computation need separate reviewed
capacity/query protocols. Airy and Bessel zeros use the caller's requested
root count, so a separate size-query call would add no information. Native
allocation failures without a returned status are not intercepted; the output
error status handles a violated result contract, not general out-of-memory
recovery.

Independent compiled fixtures exercise real, int64 and complex results, empty
arrays, native errors, missing allocations, wrong sizes and group publication
only after all selected results pass validation. Shape documentation and Python
metadata record both the staging policy and scalar-derived dimensions.

### Explicit fixed-width integer arguments

Subroutine policies can opt individual scalar or assumed-shape integer
arguments into a fixed-width ABI. For a native `integer(int64)` declaration:

```json
"integer_kinds": {
  "lower": {"module": "iso_fortran_env", "kind": "int64", "bits": 64},
  "values": {"module": "iso_fortran_env", "kind": "int64", "bits": 64}
}
```

The configured kind name must match the native declaration. Module and kind
names are project configuration; a project can instead export its own named
kind. Bits must be 32 or 64. The generated adapter imports that kind and checks
its equality with `c_int32_t` or `c_int64_t` at compile time. A wrong native kind
is a build error, rather than an implicit conversion. C headers include
`stdint.h` and use `int32_t`/`int64_t` with the appropriate value or pointer
passing. Shared kind imports are placed at module scope.

Scalar and rank-one, rank-two or rank-three array `intent(in)`/`intent(out)`
arguments are supported. Integer `intent(inout)`, optional integer arrays and
integer-valued function results remain unsupported. An optional integer scalar
still needs the existing explicit promotion policy. This facility does not
change default-integer arguments, existing C symbols, status codes or extent
types: dimensions and status remain C `int` with their existing limits.

Python accepts exact integer inputs and checks their signed range before
conversion. Arrays use native-endian NumPy int32/int64, including supplied
`out` buffers. Scalars use the corresponding ctypes value or pointer and
return Python integers. Out-of-range unsigned inputs, floats, booleans and
wrong output dtypes are rejected. A same-width byte-swapped or strided input
can be copied after validation; no float intermediate is used for integers.

`integer_limits` may further restrict a fixed-width input within that signed
range. The signed int64 minimum is emitted as a subtraction expression to avoid
an out-of-range positive Fortran literal. `integer_sums` remains limited to
32-bit input arrays: its widened-sum proof does not apply to int64 elements,
so combining it with an int64 argument is rejected.

Independent fixtures exercise signed extrema, C11/C++ declarations, scalar
outputs, 2D buffers, rank-three compilation, endian/stride conversion, empty
arrays, unsigned rejection and mismatched native kinds. SciFort integration
uses the same mechanism for QMC integer bounds/results and engine counts.

See the [normal manifest](../../bindings/cabi_config/normal.json) for a complete
schema-version-1 example, and the [linear-algebra manifest](../../bindings/cabi_config/linalg.json)
for schema version 2 with explicit-shape adapters. The top-level fields are:

| Field | Meaning |
| --- | --- |
| `source`, `module` | Fortran source and native module to inspect |
| `kind_module`, `kind_name` | Module exporting the real kind used by inputs/results |
| `wrapper_module`, `header_guard` | Generated Fortran module and C include guard |
| `outputs` | Paths for `fortran`, `header`, and `coverage` artifacts |
| `argument_docs` | One ASCII description per native input argument |
| `functions` | Public functions to wrap and their C interface policies |
| `subroutines` | Optional mapping of assumed-shape subroutines to explicit-shape adapters |
| `excluded` | Every remaining explicit public export, with a reason |

A function policy requires `symbol` or `vector_symbol` (or both).
`vector_symbol` and `array_argument` request a bulk entry point for an elemental function. `finite` and `positive`
list uniform parameters checked before any output is changed. These constraints
are explicit decisions, not guesses based on argument names. Native optional
arguments require `optional_policy: "required"`: callers must supply them at
the C boundary, and no defaults are inferred from procedure implementations.
Scalar wrappers delegate numerical validation to the native procedure.

A function policy may provide `symbol` for a generated scalar wrapper,
`vector_symbol` for a generated bulk wrapper, or both. At least one is required.
For bulk-only generation, `existing_scalar_symbol` optionally records a scalar
entry point maintained elsewhere. It is mutually exclusive with `symbol`, is
never emitted or redeclared, and does not contribute to `generated_symbol_count`.
The coverage record separates this existing symbol from generated `symbols`.
This is an explicit compatibility declaration, not automatic discovery or
signature verification of an external ABI; integration tests must verify it.
Existing symbols cannot collide with symbols generated in the same batch.
See the [exponential manifest](../../bindings/cabi_config/exponential.json).

For elemental bulk functions, `array_style` selects `explicit` or `pointer`.
Schema version 2 defaults to `explicit`; version 1 retains the original `pointer`
default. Existing normal manifests explicitly select `pointer` to preserve their
published null-buffer checks. Both styles have the same C pointer-and-length
prototype, but different buffer preconditions. Explicit wrappers declare ordinary
Fortran arrays such as `real(c_double) :: x(n)` and require valid non-NULL buffers,
even for zero-length calls. Pointer wrappers validate null buffers and allow NULL
for zero-length calls.

Elemental bulk calls use `size_t`, uniform doubles, and a caller-owned integer
status. Status 0 means success; 1 means an invalid uniform parameter, invalid
pointer where checks are provided, or length exceeding the compiler's default
Fortran integer maximum. Output remains unchanged on call-level errors. Empty
calls still validate uniform parameters. Invalid individual input values retain
the native function's NaN/infinity/endpoint behavior and do not become call-level
status failures. The status pointer must always be valid. Arrays must be suitably
aligned, hold the declared number of doubles, and must not overlap.

### Assumed-shape subroutine adapters

Each `subroutines` entry supplies `symbol`, `dimensions` (an ordered list of
objects with `name` and `minimum` fields), `shapes` (array names mapped to lists of dimension names),
`status_argument`, `invalid_status`, and a one-line `description`. Thus the
linear-solver manifest maps native `l(:,:)`, `b(:)`, and `x(:)` to adapter
arguments `l(n,n)`, `b(n)`, and `x(n)` with a by-value `integer(c_int)` order.
Dimension names must differ from native argument names. Shared dimensions express
required shape relationships; bounds and output sizes are explicit policy.
Dimension-list order defines the leading C arguments and is recorded explicitly
in coverage, so reordering JSON object keys does not change the ABI.

Adapters accept explicit real scalars and assumed-shape arrays declared on the
entity, for example `real(dp), intent(in) :: a(:,:)`, plus default-integer scalar
`intent(out)` results (C `int *`). A native status argument must be
default-integer `intent(out)`. Default-integer scalar/rank-one/two array inputs
are also supported. Reviewed allocatable outputs and synchronous callbacks have
opt-in policies below; arbitrary pointer and callback signatures remain unsupported.

An optional `logical_inputs` object explicitly maps native scalar `logical,
intent(in)` arguments to distinct integer `false` and `true` codes. For example,
`"logical_inputs": {"allow_singular": {"false": 0, "true": 1}}` emits a required,
by-value C `int` and converts it to a local native logical. Native optional logical
inputs are supported only with this explicit mapping; their defaults are never
inferred or applied at the C boundary. Other optional argument types remain
unsupported for subroutines; `array_functions` has an explicit required-input policy.
Unrecognized flag values return the configured invalid status
before touching any output apart from status. All scalar output pointers must be
valid, non-NULL and disjoint from input and other output storage. No Fortran
logical representation is exposed through C.
Compile-time checks require the native real kind to equal `c_double` and the
native default integer kind to equal `c_int`. Arrays are passed directly to the
native procedure, without conversion buffers or wrapper allocation.

Required shapes belong in the documentation of every constrained assumed-shape
procedure, public or private, independently of C wrapper selection. Define extent
names, minimum sizes, allowed empty extents and capacity inequalities, without
inventing restrictions for unconstrained arrays. Before generating an adapter,
review these native requirements against the manifest. For example:

```fortran
    !! Solve L*x = b; n = size(b), n >= 1.
    real(dp), intent(in) :: l(:,:) !! shape (n,n); lower-triangular matrix
    real(dp), intent(in) :: b(:) !! shape (n); right-hand side
    real(dp), intent(out) :: x(:) !! shape (n); solution
```

Define dimension names and their minimum sizes in the procedure documentation,
then record matching dimensions/shapes in the manifest. The generator compares
trailing FORD comments against the reviewed manifest, accepting `shape (n,n)` or
`(n,n)` at the beginning of a comment (whitespace and case are ignored). It reads
only declarations identified by the Fortran AST, including continued declarations.

Missing, unsupported or mismatched tuples appear in the coverage record's
`native_shape_documentation_review` list. Generation and `--check`, including the
unified pipeline, print a `documentation review` advisory to stderr. An empty list
means the documented tuples match the configuration. Advisories do not fail a
build or rewrite native source; resolve them through human review. A successful
`--check` verifies artifact freshness and can still print documentation advisories.

The generator audits only procedures selected in its adapter manifests; it does
not audit the documentation of the entire native library. The contributor rule
also applies to procedures outside those manifests.

This is a deliberately narrow documentation check, not semantic proof: it does
not infer shapes from executable code, validate prose dimension definitions or
minimum sizes, or understand alternative mathematical notation. More complicated
relationships and any intentional dimension renaming need manual review.

All arrays use contiguous column-major storage. Callers must provide valid
non-NULL buffers, including for permitted empty arrays, and adequate storage for
every declared extent; these adapters cannot check buffer addresses or capacities.
Output and mutable arguments use `intent(inout)` at the adapter boundary so an
invalid-extent return preserves caller data. After validation, native status
codes and output-on-failure semantics are preserved. Numerical failures can
therefore leave native partial results. No leading dimensions, arbitrary strides,
or pointer-style subroutine adapters are implemented yet.

Every explicit public export must be generated or explicitly excluded. Public
generics, reexports, derived types, callbacks and unsupported function forms
cannot silently become scalar wrappers. Reviewed explicit-array function policies
are handled separately. This is not yet
a whole-project scanner or a full Fortran semantic resolver. Default-public
modules are rejected because complete reexport discovery needs more analysis.
Python scalar/elemental and selected explicit-array binding generation are
described below. Other interface patterns remain unsupported.

### Synchronous callbacks

A subroutine can opt into a reviewed callback signature:

```json
"callbacks": {
  "stat_func": {
    "interface": "statistic_callback",
    "signature": "real_vector_to_real",
    "context": "statistic_context"
  }
}
```

The native dummy must be `procedure(statistic_callback)`, optionally with
`optional` or `intent(in)`. Its local abstract interface must be a pure function
with one assumed-shape `real(kind), intent(in)` vector and a scalar `real(kind)`
result, where `kind` is the manifest's configured real kind. Imported interfaces,
procedure pointers and other signatures are rejected. `two_real_vectors_to_real`
accepts two independently sized assumed-shape real input vectors with the same
scalar result. Its C callback arguments are `(int nx, const double *x, int ny,
const double *y, void *context)`. Both vectors may be empty; their lengths need
not agree. Native optional callbacks
are always present through this C interface. Each context name must be a distinct
new argument, with an entry in `argument_docs`.

The generated C arguments are a function pointer followed by a context pointer:

```c
double (*stat_func)(int count, const double *values, void *context),
void *statistic_context
```

Callbacks are synchronous and never retained. Their vector is borrowed,
read-only and valid only during the callback; `count` may be zero. The native
procedure must supply vectors whose lengths fit a C `int`. Context may be null;
otherwise its storage must remain valid throughout the call. Callbacks must obey
the native pure-function contract: no mutation of borrowed inputs, context or
external state, and no exception unwinding through Fortran. A null function
pointer returns `invalid_status` before native execution or output publication.
Conversion uses standard `c_f_procpointer` and a generated internal procedure;
no compiler descriptors, name mangling or process-global callback slots cross C.
Compiler support for internal procedure callbacks is required. Adapters are
recursive; reentry additionally requires the selected native implementation and
its dependencies to support recursion.

Generated Python methods accept a callable in place of the native procedure
argument. Context transport is internal to the generated runtime. Each invocation
owns its ctypes callbacks until the native call returns, and each callback gets
an independent, read-only NumPy vector it can safely retain. The return must be
one real scalar. Exceptions, including `BaseException` subclasses, are caught
inside the callback; subsequent invocations return NaN without calling user code.
The original exception is raised after Fortran returns. Array outputs are staged
so supplied `out` buffers remain unchanged on a callback exception. This does not
roll back side effects performed by user Python code.

Reviewed state codecs can accompany either signature. For Python calls with
callbacks, serialized state is copied before native execution and published only
after the callbacks return without an exception. A deferred exception preserves
both original state bytes and supplied output buffers. This does not change the
C codec policy: C state is exported after native execution, including native
numerical-error statuses where configured. Native failures without a callback
exception preserve their existing state/status semantics.

Generated state calls guard each `StateBuffer` against overlapping use. Reentry
with an active state, or concurrent reuse of that state, raises `RuntimeError`;
independent states remain independent. This avoids deadlock and lost updates
during staged callback calls. Snapshots inside the owning callback see the
pre-call state; snapshots from another thread during an active call are rejected.
The consuming project's direct state-mutating methods must use the same
`state._using()` context. Raw foreign writes and other user Python side effects
are outside the transaction. The independent compiled state/callback fixture is
`tests/test_state_callbacks.py`; it also checks native-error advancement, empty
vectors, C context pointers, owner guards and exception recovery.

Opaque-handle adapters also declare recursion explicitly, so checked compiler
builds do not confuse concurrent calls on independent owners with recursive
entry. Per-owner locking still protects close/call lifetime. Native procedures
must themselves permit concurrent/reentrant execution; the generator cannot
infer this from handle ownership or add it to the consuming implementation.

This policy supports subroutines without non-codec native `intent(inout)`
arguments. Callback constructors may return newly owned handles under the
[staged ownership contract](#callback-constructors-and-owned-results).
It does not support asynchronous callbacks, retained callbacks, callback
presence flags, automatic gradient inference or arbitrary callback signatures.
The independent compiled regression is
`tests/test_callbacks.py`; SciFort's numerical bridge integrations are separate.

#### Scalar real callbacks

The reviewed `real_to_real` signature supports a non-pure scalar function:

```json
"callbacks": {
  "func": {
    "interface": "scalar_callback",
    "signature": "real_to_real",
    "context": "callback_context"
  }
}
```

Its local abstract interface must have no prefix, exactly one scalar
`real(kind), intent(in)` argument and one explicitly declared scalar real result
named by `result(...)`. The kind must match the manifest's configured real kind.
Arrays, implicit results, extra attributes, initializers and bindings are
rejected. This signature intentionally differs from the pure vector-function
contracts above; a pure scalar interface needs a separately reviewed signature.

The generated C callback is `double callback(double x, void *context)`; the
input is passed by value. It is synchronous and never retained. Context may be
null and otherwise must remain valid throughout the call. Explicit context
mutation follows the native non-pure interface; do not unwind exceptions through
Fortran. Context and other callback side effects cannot be rolled back.
The generator does not prescribe numerical range, finiteness or mathematical
meaning for scalar inputs/results; those policies belong to the consumer.

Generated Python methods accept `func(x)` with a Python float. One real numeric
scalar must be returned. NaNs and infinities are transported without substituting
numerical policy. Exceptions, including `BaseException`, are caught inside the
callback; subsequent callbacks in the invocation skip user code and return NaN.
The original exception is re-raised after native return, preserving supplied
output arrays. Existing state-codec staging also applies when configured.
Scalar and vector signatures may coexist in a module; their internal binding
names remain distinct. Reentry additionally requires recursive/reentrant native
implementations and independent caller resources.

`tests/test_scalar_callbacks.py` compiles independent C11/C++11/Python clients
with checked and optimized Fortran builds. It covers local contexts, scalar and
vector signatures in one module, empty calls, nonfinite inputs, deferred failure,
output canaries, reentry and independent concurrency. Focused CMD commands:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_callbacks.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p "test*callbacks.py" -v
```

#### Scalar input plus parameter-vector callbacks

`real_and_vector_to_real` extends the non-pure scalar-result transport with a
required, read-only real parameter vector. Its local abstract interface has two
inputs: scalar `real(kind), intent(in)` and `real(kind), intent(in) :: params(:)`,
followed by an explicitly declared scalar real result. Parameter length/content
are unrestricted; numerical meaning belongs to the consuming project.

```json
"callbacks": {
  "func": {
    "interface": "parameter_callback",
    "signature": "real_and_vector_to_real",
    "context": "callback_context"
  }
}
```

The C callback is `double callback(double x, int count, const double *params,
void *context)`. The scalar/count are passed by value; parameters are borrowed
for `count` entries and must not be modified or retained. Count may be zero;
do not dereference the pointer then. Context follows the native non-pure
contract. A native vector length exceeding C `int` returns NaN without calling
foreign code, before narrowing the length. This is a transport limit, not a
project-specific numerical error policy.

Python receives `func(float_point, params)`, where `params` is an independent,
owned, read-only float64 vector, including for empty vectors. It may be retained;
mutation cannot affect native scratch arrays. Return validation, deferred
exceptions, output staging, reentry and lifetime rules match the scalar case.
No automatic parameter expansion or broadcasting occurs in this transport.

`tests/test_scalar_vector_callbacks.py` compiles independent checked/optimized
C11/C++11/Python clients with scalar, scalar/vector and pure vector signatures
in one module. Cases cover full/empty parameter vectors, explicit contexts,
owned copies, mutation rejection, exception identity, output canaries, reentry
and independent concurrency. Use the focused `test*callbacks.py` command above
to check every supported callback signature together.

#### Explicit-state vector-output callbacks

The additional reviewed `state_to_real_vector` signature supports synchronous
sample generators. It references a state codec already configured for the main
procedure; codec type, serialization, validation and numerical meaning belong to
the consuming project:

```json
"callbacks": {
  "rvs": {
    "interface": "sample_generator",
    "signature": "state_to_real_vector",
    "context": "generator_context",
    "state_codec": "state",
    "error_status": 5
  }
}
```

The local abstract interface must be a subroutine with exactly two arguments:
a scalar `type(codec_type), intent(inout)` state and an assumed-shape
`real(kind), intent(out)` vector. This reviewed declaration has no prefix,
additional attributes or binding. `state_codec` names the main procedure's
`state_codecs` entry, not a new codec definition. `error_status` must be a
positive C `int`; choose a documented value distinguishable from other errors.

```c
int (*rvs)(int count, int64_t *state, double *values, void *context),
void *generator_context
```

The callback fills `count` values, updates the codec's serialized state and
returns zero. These borrowed buffers may be mutated only during the callback;
do not retain their pointers. Count may be zero and must fit a C `int`.
The adapter validates returned state through the configured codec before
updating its local native state. A nonzero callback return, oversized count or
invalid returned state sets `error_status`. Later generator and scalar-statistic
callbacks in that call skip user code. Native code may continue internally,
receiving NaNs from the failed adapter. On return, caller state and every result
buffer are preserved; the status output reports the failure. This applies to
ordinary scalar/array outputs as well as native allocatable results. Existing
native-error semantics remain in effect when callbacks succeed.

Generated Python callbacks use `rvs(serialized_state, values) -> None`, with
independent owned, writable `int64` and `float64` arrays. Values initially contain
NaNs. The callback must preserve array shapes and dtypes; buffer contents are
copied back only after it returns successfully. Exceptions are deferred and
re-raised after native execution, preserving caller state and output buffers.
Invalid state rejected by the native codec produces the configured status
without inventing a Python exception. A project-specific facade may present its
own state class or sample-returning convention above this transport.

`tests/test_fill_callbacks.py` is an independent, non-SciFort integration. It
compiles C11/C++11 clients and exercises generated Python bindings in checked
and optimized builds, including late callback failure, ordinary/allocated output
rollback, invalid serialized state, empty vectors and concurrent independent
state owners. Its focused CMD command is:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_fill_callbacks.py -v
```

The callback fixture compiles with `-std=f2018 -fimplicit-none
-Werror=implicit-interface`, using both `-O0 -g -fcheck=all -fbacktrace` and
`-O3`. C11 and C++11 clients use `-Wall -Wextra -Werror`. Local callback
validation used GNU Fortran 17.0.0 20261129 (experimental) on Windows; this is
validation evidence, not a minimum compiler requirement or a macOS/Linux claim.
In a SciFort checkout with the documented generator environment, CMD commands are:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_callbacks.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s bindings/cabi_config/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

## Checks

```text
python -m unittest discover -s tools/cabi_generator/tests -v
python -m unittest discover -s bindings/cabi_config/tests -v
```

The first command tests only the reusable generator and independent arithmetic
fixture. The second is SciFort-specific integration and remains outside this
directory when the generator is extracted into its own repository.

The tests require fparser. Compiled tests additionally require GNU Fortran and
GCC (override with `FC` and `CC`); they are explicitly skipped if unavailable.
If `g++`/`CXX` is available, the umbrella header is also checked as C++17.
Compiled tests run both `-O0 -g -fcheck=all -fbacktrace` and `-O3`, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. A C11 client is compiled
with `-Wall -Wextra -Werror`, linked through GNU Fortran, and executed.

Coverage includes an independent arithmetic module, source discovery, unsupported
interfaces, explicit optional policies, duplicate symbols, stale generated files,
and errors that must not overwrite existing outputs. SciFort integration compares
all ten new normal-distribution symbols against direct native calls, including
endpoints, tails, NaN/infinity, invalid scales, scalar/bulk agreement, and
independent standard-library references. It also checks null/empty/oversized
bulk calls and output preservation.

The family integration test additionally compiles unchanged production scalar
wrappers for the seven benchmark families, plus direct native-call oracles.
It checks 53 scalar/bulk pairs (the five generated normal methods and all eight
methods of the six added families), endpoints, tails, invalid uniform parameters,
empty/oversized calls, output preservation, C clients and C++ declarations.
The three original normal bulk methods remain unchanged.

Windows validation of version 0.3 on 2026-11-23 passed 21 focused tests
(18 reusable tests and three SciFort integration tests), using
Python 3.13.3, fparser 0.2.5, and GNU Fortran/GCC/G++ 17.0.0 20260510
(experimental). The commands above and the generator's `--check` command were
run with `build/cabi-generator-venv/Scripts/python.exe`. Other operating systems
and compilers have not yet been validated for this generator.

These focused checks cover the generator and configured ABI integrations; the
numerical implementations, existing C symbols, and global build configuration
are unchanged. Run the full project suite before release or merge as required
by the repository rules.

## Next interface patterns

1. Additional scalar/elemental distribution families and bulk parameters.
2. Additional explicit-rank array procedures, strides, and output sizing policies.
3. Allocatable results using size-query/fill interfaces.
4. Derived types using opaque handles with defined lifetimes.
5. Callbacks, strings, and generic resolution with explicit policies.

Keep these rules reusable; project-specific mathematical constraints and ABI
compatibility decisions belong in manifests and integration tests. fparser is
an external build tool, not vendored code or a linked numerical dependency;
see [provenance](../../CODE_PROVENANCE.md) and its retained
[license text](../../LICENSES/fparser-BSD-3-Clause.txt).

## Generated Python layer

`generate_python.py` reads a separate Python policy referencing the same C
manifests. The policy maps native procedure prefixes to Python method names,
provides explicit finite numeric defaults and identifies any existing excluded
C functions. Native scalar signatures still come from fparser; parameter defaults
are never inferred. Each selected function needs scalar and bulk C symbols.

```text
python tools/cabi_generator/generate_python.py bindings/cabi_config/python.json
python tools/cabi_generator/generate_python.py bindings/cabi_config/python.json --check
```

It emits `_generated.py`, a copy of the reusable `python_runtime.py`, and
supplementary Fortran adapters for the focused standalone development build.
The runtime depends on NumPy and Python ctypes, not fparser or SciFort-specific
module names. Generated code exposes a generic `API` owner; SciFort's package
exports it as `Scifort`. All numerical functions remain native. Both scalar and
array paths, alignment, byte order, output aliasing, statuses and empty inputs
are tested in the [Python integration](../../bindings/python/README.md).

The supplements must not be linked alongside a full C ABI object defining the
same symbols. They let a small distribution-only library build without compiling
unrelated modules. The regular SciFort source and C ABI remain unchanged. Python
policy/runtime and supplement outputs have their own read-only drift check.

## API inventory and draft manifests

`discover.py` inventories explicit public exports in private-by-default modules,
including dummy types, ranks, shape declarations, optional flags and function
results. Unsupported signatures, unresolved generics/types/constants/reexports,
and default-public modules are reported explicitly. Scalar/elemental support is
checked by the same signature validator used for generation. Array subroutines
need reviewed dimension/status policies and are not automatically drafted as
scalar functions; configured array adapters are counted separately.

```text
python tools/cabi_generator/discover.py src/stats/gamma.f90 src/stats/beta.f90 src/stats/student_t.f90 --abi-source src/c_api --manifest-batch bindings/cabi_config/manifests.json --python-policy bindings/cabi_config/python.json --output build/cabi-discovery/inventory.json
```

Inputs may be files or directories (recursive `.f90` discovery); `--abi-source`
can be repeated. JSON records full argument details and reasons. Sibling Markdown
shows separate counts for native exports, supported scalar/elemental patterns,
observed C function/procedural bindings, configured scalar/bulk wrappers and
Python methods. Counts apply only to inspected native files. Parser/module-access
failures make the report incomplete and produce a nonzero exit status. Large
data-initialization modules can take a long time in fparser; prefer a bounded set
of numerical API files when reviewing a family. `--max-source-bytes N` explicitly
skips larger native files, records their names/reasons and returns a nonzero
incomplete report; the default has no size limit. It does not limit ABI-source
parsing. `--progress` prints each native filename before parsing. The demonstrated
complete report covers the three added families, not the whole repository.

Observed C symbols come from `bind(c)` module procedures, linked to native
exports through explicit `use ..., only:` imports, including renames. Both
positional and keyword function references are recognized. These are syntactic
links: no interprocedural tracing, implicit imports, external procedures or ABI
compatibility proof is claimed. Configured coverage is read from explicit C
manifests and Python policy; it does not assert that generated files, installed
packages or loaded libraries exist. Other integer/array/callback patterns remain
explicitly outside scalar/elemental draft generation.

To create drafts in a new directory:

```text
python tools/cabi_generator/discover.py src/stats/gamma.f90 src/stats/beta.f90 src/stats/student_t.f90 --kind-module scifort_kinds --symbol-prefix scifort_ --draft-directory build/cabi-discovery/new-drafts --output build/cabi-discovery/draft-inventory.json
```

`--kind` defaults to `dp`; the kind module and symbol prefix must be supplied for
drafting. Each draft includes `draft: true` and review instructions, which make
it invalid input to the wrapper generator. Argument meanings, varying inputs,
optional handling, finite/positive constraints and Python defaults remain
unresolved. Symbol/output names are proposals, not API commitments. Existing
C symbols must be reviewed before retaining or replacing proposed scalar symbols.

Review and replace every placeholder, choose exclusions and output paths, then
remove the draft/review metadata. The gamma/beta/t manifests show the result
of that process. Existing drafts are never overwritten; inputs and referenced
policies are protected from report writes. Normal filesystem failures during
report writing are not transactional. The tool generates no numerical code.

## Unified reviewed interface workflow

`pipeline.py` reads [pipeline.json](../../bindings/cabi_config/pipeline.json),
which names the C batch, Python policy, source search directories, build-plan
output, coverage output and aggregate-header output/guard. Project names and
mathematical policies remain in configuration. The reusable tool does not contain
a family list or a special case for the chi-square distribution.

The command validates and computes all artifacts before writing, and leaves
unchanged outputs untouched. `--check` is
read-only and reports missing/stale C, Python, header, build-plan or coverage
artifacts. Invalid dependencies, source/config/template collisions or unresolved
review policies fail before any files change. Filesystem write failures are not
transactional; correct the failure and regenerate. Existing handwritten source
and aggregate-header targets cannot be overwritten by regeneration.

The build planner indexes MODULE statements with fparser's logical-line reader,
then reads module boundaries and USE statements in the required source closure.
It follows module and procedure-local USE statements, chooses providers by module declaration rather than filename,
and sorts dependencies before dependents. Multiple modules in one file must
already appear in a compilable order. Missing or ambiguous providers, dependency
cycles and forward references within a file produce explicit diagnostics.
Intrinsic USE statements do not need source providers. For implicit module nature,
a configured source provider takes precedence; otherwise the standard intrinsic
module set is recognized. NON_INTRINSIC imports always require a source provider.

The planner supports free-form module and USE statements accepted by fparser's
statement grammar; numerical bodies are validated by the compiler. Submodules,
preprocessing, INCLUDE inputs, separately
compiled external modules, non-module procedure dependencies and non-Fortran link
inputs need explicit future support; they are not inferred from filenames.
Required submodule/preprocessor/INCLUDE sources are rejected. Other standalone
external procedure calls are outside module-dependency analysis and can still
produce compiler/linker errors. Dependency inspection does not parse
numerical bodies or large data initializers.

The checked-in [build_sources.json](../../bindings/python/build_sources.json)
records ordered files, dependency edges, module providers, Python group names
and normalized UTF-8/LF source hashes. The development builder reads that plan
without fparser and rejects changed source hashes with a regeneration diagnostic.
Consequently even a dependency-body edit requires refreshing the reviewed
pipeline before using this optional development build. Ordinary FPM builds are
unchanged. This guard prevents silently compiling against stale build metadata.

[interface_coverage.md](../../bindings/cabi_config/interface_coverage.md) and its
JSON sibling report reviewed exports, scalar C symbols, bulk C symbols, array
adapters and Python methods. They do not claim whole-project coverage or SciPy
parity. The generated aggregate header keeps `scifort.h` declarations synchronized
with the C batch without a handwritten list of family includes.

To extend the workflow: review a native module's C manifest, list it in the C
batch, and add its Python mapping/defaults when desired. Run the unified command
and focused tests. Source dependencies, header aggregation, build ordering and
coverage then update automatically. The chi-square addition exercises this path.

## Per-element parameters

A function policy may additionally specify `elementwise_symbol`. This emits a new
explicit-shape C entry point with `size_t n`, one `const double *` per native
argument in declaration order, `double *output`, and `int *status`. The native
function must be elemental. All input arrays have length n; input arrays may
share storage, but output must not overlap any input. Every buffer must be valid,
aligned and non-NULL even for n=0. The status pointer is always required.

Status 1 rejects lengths exceeding the default Fortran integer maximum and leaves
output unchanged. Status 0 includes invalid per-element parameters, whose results
follow the native scalar function. The existing `finite` and `positive` policies
apply only to uniform-parameter bulk symbols. No broadcast rules live in C.

The generated Python runtime uses this optional symbol when any parameter has
nonzero rank, broadcasts all inputs in NumPy, validates output shape and overlap
against every original input, and prepares contiguous aligned binary64 buffers.
All-scalar and uniform-parameter calls retain their existing paths and contracts.
All eleven reviewed distribution configurations provide this pattern for all eight methods.
Regenerate with the unified pipeline so the development build hashes and combined
coverage also include the new symbols.

## Native shape-documentation review validation (2026-11-24)

The following CMD command passed all 43 focused generator/workflow tests:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
```

New tests cover matching/missing/mismatched tuples, rank/order differences,
continued declarations, bare tuples, case/whitespace, coverage records, CLI
advisories during generation and `--check`, and unchanged native source content.
The existing independent ABI fixtures also compiled and ran with GNU Fortran,
GCC and G++ 17.0.0 20260510 (experimental) on Windows under runtime checks and
`-O3`, using the flags documented above. The native solver and fixture changes
are comments only; no numerical suite was rerun. Other platforms remain unverified.

## Structured shape-contract prototype

The four [matrix-helper adapters](../../bindings/cabi_config/matrix_helpers.json)
pilot a SciFort-specific annotation convention. It is not FORD or Sphinx syntax.
Readable trailing `!! shape (...)` comments remain the exact array-shape contract.
Initial procedure documentation may add:

```fortran
    !! @dimension n = size(l,1)
    !! @dimension k = size(b,2)
    !! @require n >= 1
    !! @require k >= 0
    !! @when k == 0 : Right-hand sides and triangular diagonals are not evaluated.
```

Opt in with `"shape_contract": true` on a subroutine policy. Every configured
dimension then needs exactly one `@dimension` definition and one `@require`
minimum. Definitions accept `size(array,axis)` or `size(vector)`. The referenced
array axis must carry the same dimension in the manifest. Minimums and trailing
shape tuples must match that manifest exactly. Missing, conflicting, repeated or
unsupported annotations are errors before any output is written. Existing
non-opted-in adapters retain the advisory shape-comment review.

`@when dimension == integer : description` is a structured conditional behavior
note. Its dimension/value are validated, and its text is rendered in the generated
documentation. It does not introduce a conditional runtime assertion or prove the
behavior described; focused native/C tests check that behavior. This prototype
does not yet support arithmetic extent expressions, capacity inequalities,
optional-array conditions or general logical expressions. Unsupported constructs
are rejected rather than evaluated or guessed. Source annotations never replace
explicitly reviewed ABI policies, and executable source is not analyzed for them.

An optional `outputs.shape_documentation` path ending in `.md` generates a
[dimension and argument table](../../docs/matrix_helper_shapes.md), alongside
Fortran/header/coverage outputs. The source-derived contract also appears in
coverage JSON. The unified pipeline generates/checks the Markdown file, aggregates
the new header and updates reviewed-interface coverage. The Markdown can be
included in documentation builds that support Markdown tables; no automatic
FORD/Sphinx integration is introduced in this prototype.

## Python array groups

Python policy schema 1 optionally accepts `array_groups` alongside distribution
`groups`. Each array group supplies a list of reviewed C `manifests` and an explicit
`defaults` dictionary keyed by native procedure name. The SciFort `linalg` group
combines `linalg.json` and `matrix_helpers.json`, with
`"defaults": {"psd_decompose": {"allow_singular": true}}`.

The reusable `generate_arrays.py` validates native declarations, C policies and
opted-in structured contracts, then emits typed method metadata/signatures.
Dimension definitions must reference input arrays so dimensions can be determined
before allocating outputs. Exact array shapes and minimum sizes come from those
checked contracts. All selected subroutines in the supplied manifests are exposed;
names/defaults and group collisions are validated. Numeric real/integer/complex
scalars and rank-one through rank-fifteen subroutine arrays are supported, with
scalar logical inputs requiring explicit C mappings. Python `intent(inout)`
arguments need a reviewed state or handle policy; optional numeric input arrays
need a presence policy.
Methods return `ArrayResult(status, outputs)`;
numerical statuses and partial outputs are retained.

The runtime validates shapes, C integer extent limits, real numeric dtypes,
column-major storage and buffer overlap. Inputs can be converted; caller-provided
outputs must already satisfy the exact native-endian float64, complex128 or integer-kind
Fortran layout declared by the native output category.
Input/input, input/output and output/output overlap are conservatively rejected
against original arrays. It supplies valid disjoint buffers for zero-size arrays
and keeps all inputs/outputs and the shared-library owner alive through each call.

The pipeline includes these primary C adapter roots in the optional development
library's dependency closure and records array groups separately from distribution
families. Array adapters use their primary C implementations, with no duplicate
compatibility adapters. Combined coverage and discovery include the eight Python
matrix methods. Regenerate/check with the unified workflow so the source plan,
Python runtime copy and all contract tables stay current.

## Functions with array inputs and scalar/array results

An optional `array_functions` manifest mapping uses the explicit-array policy
fields (`symbol`, ordered `dimensions`, `shapes`, `status_argument`,
`invalid_status`, `description`, optional `logical_inputs` and `shape_contract`)
plus two required fields: `result_argument` and `optional_policy: "required"`.
The result/status names are synthetic C output arguments, distinct from all
native dummy and dimension names. Selected names must be disjoint from
`functions`, `subroutines` and `excluded`.

This pattern accepts directly defined non-bind(c), non-impure functions with an
explicit scalar or rank-one/two `real(kind)` result declaration and `result(...)`. Native inputs
must be `intent(in)` real/default-integer scalars or rank-one/rank-two assumed-shape arrays,
or scalar logicals with explicit integer mappings. Reviewed state codecs also
allow scalar derived-type intent(inout) arguments. Optional real/logical inputs
are promoted to required C inputs unless optional_arrays explicitly preserves
array absence through flags. Arrays still require declared shapes; no callbacks,
C descriptors or native algorithm changes are introduced.

The adapter is a `void` C subroutine with ordered dimensions, native inputs,
result buffer pointer and status pointer. It checks extents/flags before modifying
the result, calls the native function and sets status 0. A valid call can return
NaN/infinity: status denotes call validity, not numerical parameter validity.
All pointer/alignment/column-major/nonoverlap contracts of explicit-array adapters
apply. See the reviewed [multivariate normal policy](../../bindings/cabi_config/multivariate_normal.json).

Python `array_groups` may specify a `prefix` stripped from native method names;
default policies remain keyed by full native names. Scalar-result methods return
Python float and expose no `out` argument. Explicit defaults for optional real
arrays may be `{"fill": "zeros"}` or `{"fill": "identity"}` (square matrices only).
They generate `None` defaults and materialize native binary64 arrays after input
rank/dimension validation. Dimension definitions normally use required inputs.
A defaulted dimension source requires explicit `dimension_defaults` as described
below. Defaults are configured explicitly, not inferred from source comments,
procedure names or executable branches. Existing subroutine methods
retain `ArrayResult(status, outputs)` and their caller-buffer behavior.

## Explicit array-valued results and dimension choices

An `array_functions` policy may include the synthetic `result_argument` in
`shapes`, with rank one or two. The native result must be explicitly declared
with default lower bounds and extents exactly of the form `size(input)` (rank-one
input) or `size(input,axis)` (axis 1/2). The AST-identified extent must map to the
same reviewed dimension as the input axis. Allocatable/deferred/assumed-shape
results, literal or general expression bounds and ranks above two remain
unsupported. Native result declarations need matching trailing shape comments.
Generated shape tables show their explicit extents and identify the adapter's
result buffer. No mathematical output size is inferred from a function name.

The C adapter assigns the native function result to caller-owned explicit-shape
storage. It preserves the output on call-validation errors. The compiler/native
function may create temporary storage for an array result; caller-owned C output
does not promise an allocation-free numerical call. Python returns the ndarray,
with optional `out=ndarray` identity preservation, exact shape/native-float64/F-layout
checks and input/output nonoverlap checks. Matrix subroutines retain their existing
`out={name: buffer}` and `ArrayResult` conventions.

An optional `length_choices` policy maps a declared dimension to a finite list
of another dimension plus nonpositive integer offsets, for example:

```json
"length_choices": {"m": {"dimension": "k", "offsets": [0, -1]}}
```

Its matching source directive is `!! @require m in (k,k-1)`. Both dimensions must
be declared and distinct; offsets must be unique nonpositive C-int values.
Positive offsets and arbitrary expressions are rejected. This restricted grammar
uses no eval, source execution or inference. C guards run after extent minima,
using safe subtractions; invalid choices preserve output and return the configured
invalid status. Python checks the same choices before allocating outputs or
calling C. Structured contracts require exact source/policy agreement and render
the choices in Markdown. `@when` prose remains descriptive, not a checked assertion.
See the [reviewed Dirichlet manifest](../../bindings/cabi_config/dirichlet.json).

## Integer inputs and explicit overflow policy

Default-integer native `intent(in)` scalars map to by-value C int; rank-one/two
integer inputs map to const C-int buffers with reviewed explicit shapes. Integer
kinds other than the native default and integer inout arguments remain unsupported.
Default-integer scalar and rank-one/two array outputs map to caller-owned C-int
buffers with explicit shapes. Python allocates `np.intc` arrays initialized to zero
or accepts exact native-endian, aligned, writable, Fortran-contiguous `np.intc`
outputs. Empty outputs use correctly typed nonnull scratch buffers. Existing
scalar integer outputs are unchanged.
Direct association requires native default integer kind to match `c_int`.
Real-valued function results may depend on integer input sizes.

Python accepts integer dtype inputs, including signed/unsigned and different
endianness, checks their range, then converts arrays to aligned Fortran-contiguous
`np.intc` buffers. It rejects floats, booleans, strings and object arrays; integer
scalars also require integer dtype. Dimension checks precede element scans and
output allocation. Output arrays remain binary64. Original-input nonoverlap
checks apply even if conversion would create separate storage.

Optional `integer_limits` maps integer input names to inclusive signed-C-int
minimum/maximum values. Optional `integer_sums` maps rank-one integer input names
to a nonnegative C-int absolute-sum ceiling, for example:

```json
"integer_limits": {"n": {"minimum": -2147483648, "maximum": 2147483646}},
"integer_sums": {"m": 2147483646, "x": 2147483646}
```

These are explicit reviewed safety policies, not inferred from executable code.
C adapters check them before the native call, returning configured invalid status
and preserving results. Comparisons and absolute sums widen to `c_int64_t` before
arithmetic, including before abs(INT_MIN). Rank-one C-int extents/elements bound
the widened sum below 2**63. Python checks bounds before narrowing and uses the
same widened sum. Signed 32-bit limits are the initial supported integer contract.
Guards, bounds and sum limits appear in C headers, coverage and shape tables.

The multinomial/hypergeometric policies cap n and hypergeometric absolute sums at
2147483646 to protect existing default-integer sums and n+1/count+1 expressions.
This deliberately bounds foreign calls without changing the native numerical
API. Numerical parameter errors inside these bounds retain native NaN/zero
semantics and valid-call status 0. See the reviewed
[multinomial](../../bindings/cabi_config/multinomial.json) and
[hypergeometric](../../bindings/cabi_config/multivariate_hypergeom.json) policies.

## Scalar dimension aliases

Reviewed shape contracts may use a scalar alias such as
@dimension rows = m when dimension_inputs maps rows exactly to the required
integer input m. Equivalent affine policies with multiplier one and offset zero
are accepted; shifted/scaled aliases require their own supported source syntax.
The input must be nonoptional, scalar, integer and intent(in). The definition
and configured minimum remain mandatory for each dimension. This permits
callback-driven/output-only procedures to describe dimensions without inventing
an input array or evaluating the size of an absent optional buffer.

Python derives these extents from the reviewed scalar inputs and applies the
existing C-int range checks. C adapters retain their exact scalar/extent
consistency checks. The independent test_scalar_dimension_contract.py fixture
covers metadata rejection, empty matrices, invalid aliases, native dimension
mismatches and checked/optimized C11, C++11 and Python calls.

## Optional-array dimension defaults

An array group may opt into fallback extents when a dimension-defining optional
array is omitted. Configure `dimension_defaults` by full native procedure name,
for example:

```json
"dimension_defaults": {
  "matrix_normal_entropy": {"m": 1, "n": 1}
}
```

The procedure must also configure identity/zero fills for its optional arrays.
The fallback keys must cover exactly the dimensions whose declared sources are
defaulted arrays. Values must be integers (not booleans), satisfy the declared
minimum, and fit a signed C int. Unknown procedures/dimensions, missing fallbacks
and fallbacks for required input sources are rejected. Existing policies without
defaulted dimension sources need no change.

Python uses the provided source array's extent when present, otherwise the
configured fallback. Each dimension resolves independently, before default
arrays are allocated. Another argument's size never overrides the declared
source or its explicit fallback. Normal shape, extent and alias checks still
apply. C callers always supply explicit dimensions and arrays; fallback policies
exist only in the Python wrapper layer.

## Reviewed public generic selections

A manifest may supply `generic_specifics`, mapping a public named generic to
one locally defined module procedure declared in its interface:

```json
"generic_specifics": {
  "poisson_binom_pmf": "poisson_binom_pmf_real"
}
```

The AST supplies the selected procedure's argument/result types and source shape
annotations. The emitted Fortran imports and calls the public generic, allowing
the compiler to resolve the reviewed specific from those argument types; private
specific procedures are never imported by name. Per-manifest coverage records
`native_specific`, and shape tables identify the selection. Public export
coverage remains keyed by the generic name, not its private members.

Selections must name generated public generics and actual, local module-procedure
members. Unknown/private generic names, nonmember or unresolved imported targets,
and selections for excluded procedures are rejected. Unconfigured generics remain
unsupported and require explicit exclusion. This adds no automatic overload
choice, descriptor ABI or general Fortran semantic resolver. The existing
scalar/array signature restrictions still apply to the selected procedure.

## Subroutines without native status

A reviewed `subroutines` entry may set `"synthetic_status": true`. Its
`status_argument` then names a new, distinct output appended after all native
arguments at the C boundary. The generator never forwards this argument to the
native subroutine. The opt-in must be a JSON boolean; omission or false retains
the existing native-status requirement. Array functions already synthesize a
status and reject this subroutine-only option.

Dimension, flag and integer guards return `invalid_status` and preserve all
other outputs. After a valid native call, the adapter sets status 0 even when
numerical inputs produce NaN or infinity. It does not infer numerical success
or intercept native failures. This distinction is recorded in coverage and
headers; the native Fortran signature remains unchanged.

Python returns `ArrayResult(status, outputs)`, with named scalar/array outputs
and optional caller-owned array buffers through `out={"name": array}`. The same
shape, type and alias checks apply as for native-status subroutines. See the
[Poisson-binomial manifest](../../bindings/cabi_config/poisson_binom.json) and
[derivative contract](../../bindings/python/README.md#poisson-binomial-score).

## Ordered optional dimension sources

A Python array group may configure `dimension_sources` by full procedure name,
then dimension. The ordered candidates have the same `argument`/`axis` format
as structured dimension definitions (`axis: null` for a vector's length):

```json
"dimension_sources": {
  "multivariate_normal_entropy": {
    "n": [{"argument": "mean", "axis": null}, {"argument": "cov", "axis": 1}]
  }
}
```

The first candidate must equal the declared source. Every candidate must be a
distinct configured optional/defaulted array axis with the same required shape
dimension. The dimension must also have an explicit `dimension_defaults` value.
Missing, malformed, repeated, mismatched or unused policies are rejected.
Python uses the first supplied candidate, then the fallback if none is supplied.
It validates every provided shape against that dimension; conflicting arrays
raise rather than silently changing the selected dimension. Rank and C-int
extent checks precede allocation. C still receives every input explicitly.
This policy must be reviewed against native inference order; annotations alone
do not prove native optional-argument behavior.

## Python zero-based index inputs

A Python array group may configure `zero_based_indices`, mapping full procedure
names to `{ "integer_input": "bound_dimension" }`. For example:

```json
"zero_based_indices": {
  "multivariate_normal_marginal": {"dimensions": "n"}
}
```

Only required rank-one/two integer input arrays qualify. The bound must be a declared
dimension. Unknown/unused policies, defaults and combinations with native integer
range/sum guards are rejected. Python checks every index in `[0,n)` before
narrowing, copies it into widened signed storage, adds one, and passes C-int
indices to C. Caller arrays remain unchanged. Invalid ranges raise `ValueError`;
floats and booleans raise `TypeError`. Empty arrays still obey normal minimum
shape rules. The C ABI, native annotations and Fortran procedures remain
one-based; uniqueness and other native constraints remain native validations.

## Presence-controlled optional arrays

A `subroutines` policy may explicitly map native optional array inputs to new
C presence flags with `optional_arrays`:

```json
"optional_arrays": {
  "fixed_mean": "has_fixed_mean",
  "fixed_cov": "has_fixed_cov"
}
```

Only real rank-one/two/three `optional, intent(in)` arrays are supported, in selected
subroutines and array-input functions. Optional scalar/output arrays, unknown
arguments, flag-name collisions and
non-identifier flags are rejected. The mapping must be nonempty when supplied.
Each by-value C-int flag precedes its corresponding explicit-shape array in the
C signature: 0 means absent, 1 means present. Other values return the configured
invalid status before native calls or optional-input copies, preserving outputs.
Dimension guards run first. Every C buffer remains required, nonnull, fully
sized, aligned and disjoint, including absent-array placeholders. Placeholder
values are ignored, not inspected for numerical validity.

After validating all flags, the adapter copies present optional inputs into
local allocatable arrays. It leaves absent ones unallocated and forwards those
to nonallocatable optional native dummies, preserving Fortran 2008+ absence
semantics. Descriptors remain inside Fortran; no descriptors or allocatables
cross the C boundary. This avoids generating exponentially many call branches,
at the cost of copies for present optional inputs. No numerical routine is
rewritten, and no synthetic numerical success is inferred from native status.

Coverage records `optional_arrays` separately from optional arguments promoted
to required. Shape tables retain each array's shape and name its presence flag.
Python hides these flags and exposes `None` defaults, passing None as absent
and validating supplied arrays normally. Optional arrays cannot define Python
dimensions or also configure fill/default policies. The Python wrapper allocates
full-sized uninitialized placeholders when absent; it never substitutes zeros or
identity as a native default. These placeholders and native present-input copies
add memory overhead. Native partial outputs and statuses remain unchanged.

## Reviewed serialized state codecs

Forwarding recipes can preserve a scalar native value-state argument with an
explicit `value_arguments` mapping:

```json
"value_arguments": {
  "state": {"source": "state_provider.f90", "module": "example_states", "type": "state_type"}
}
```

This requires a required or optional scalar `type`, with `intent(inout)`, whose
public, local, nonparameterized provider type is reviewed explicitly. Native
import renames are resolved and optional presence is retained. The generated
module imports the type once and forwards the native object directly; it does
not inspect its components, copy its numerical implementation, serialize it or
make it interoperable. Unsupported attributes, wrong providers and generated-name
collisions are rejected. A consuming C policy must still supply a reviewed codec
or another supported transport; an unconfigured native derived type is rejected
by the C generator. For an optional state required at the C boundary, select the
existing codec's `promote_optional: true` policy explicitly.

`test_forward_values` compiles required/optional states and renamed imports with
checked/optimized Fortran, strict C11/C++11 and Python clients. It checks invalid
serialized states, concurrent independent streams, native failure advancement,
native absent-state calls, capacity outputs and separate completion statuses.
Ordinary output writes on native failure retain their existing semantics;
value forwarding does not make those outputs transactional.

A `subroutines` or `array_functions` policy may opt into `state_codecs` for scalar
`type(name), intent(inout)` arguments. Each entry declares `module`,
`type_module`, `type`, `load`, `store`, fixed positive `length`, and positive
`invalid_status`. For example the Dirichlet policy names the native `rng_state`,
SciFort's RNG bridge load/store procedures, six int64 components, and status 3.
No automatic derived-type layout inference or arbitrary structure exposure is
performed. Names and declaration type/intent are validated, while helper
signatures/behavior require review and compiled tests.

The C boundary is a caller-owned `int64_t[length]`; descriptors stay in Fortran.
After extent/flag guards, the adapter decodes state into a local native object.
A nonzero decoder status returns the configured invalid-state status with state
and outputs unchanged. Valid state is required even for empty calls. After the
native call, state is always serialized back, including on numerical failure;
this preserves native stream advancement. Independent streams require separate
buffers, with no shared mutation during a call. The codec helpers must preserve
state on rejected input and export only initialized native states.

Python accepts a library-bound `StateBuffer` (SciFort exposes `RandomState`),
checks its int64 storage, extent, ownership and buffer disjointness, and passes
that live state without copying. Snapshots are copies. States cannot have Python
defaults. A required native integer status may opt into `optional_status: true`
when its declaration is optional; C always supplies it. Other optional status
forms remain unsupported. A codec can explicitly set `promote_optional: true`
for a native optional state argument. This flag must be true when supplied and
must match an optional native declaration; omit it for required native state.
C/Python still require the state buffer and the native function sees it present.
No absent-state branch or hidden RNG is introduced.

## Output-defined dimensions

An array group's `output_dimensions` maps native procedure names to dimension
names and nonnegative C-int defaults, for example
`{"dirichlet_rvs_array": {"n_samples": 1}}`. The dimension must be declared
in the native structured contract using an output array axis; all array shapes
must still agree with the C policy. Python exposes it as a keyword-only integer
parameter, validates it before allocation and uses it for caller-owned output
shape checks. Boolean, negative, oversized, unknown and reserved dimensions are
rejected. Required input-defined dimensions continue to be inferred normally.

Procedures may have no native inputs at all: output buffers and status alone
are sufficient. Their generated Python method accepts only keyword output
dimensions and `out`, for example `api.grid(rows=2, cols=3)`. The independent
`tests/test_output_only_arrays.py` fixture compiles this case in checked and
optimized builds, including multiple dimensions, empty extents, supplied buffers
and invalid extents. No project-specific order or numerical policy is inferred
from an output length; such interpretation belongs in the consuming bridge.

No dimension is inferred from an unvalidated output buffer or hidden default.

## Required optional scalar inputs

A subroutine policy can explicitly list `required_optional_scalars`, for example
`["df"]` for multivariate Student t sampling. Each name must identify a native
optional real or default-integer scalar `intent(in)`. C always supplies the
by-value argument; the native procedure always sees it as present. This policy
is distinct from presence-controlled optional arrays. It does not infer a
native default, generate a scalar presence flag, or allow None. Python defaults
must be reviewed and configured separately (Student t uses `df=1.0`).

Coverage lists these arguments in `optional_promoted_to_required`. Unknown or
repeated names, nonoptional dummies, arrays, logicals, derived types, status
outputs, other intents and function policies are rejected. Existing scalar
function promotion and other interfaces retain their behavior. See the
[multivariate sampler contract](../../bindings/python/README.md#multivariate-vector-batch-sampling).

## Rank-three numeric inputs and outputs

Reviewed subroutines may expose required real, default-integer and complex
`intent(in)` or `intent(out)` arrays with three declared extent names.
Real arrays use caller-owned C double storage, integers use C int storage,
and complex arrays use the interleaved transport described below. Native structured
annotations accept `size(array,3)` for an input- or output-defined batch extent. Python
allocates native-endian float64 Fortran-contiguous tensors, or accepts exact
shape/dtype/alignment/writeability through the existing out mapping. The first
axis varies fastest in C storage; a matrix batch `(p,p,n_samples)` stores each
matrix contiguously. Empty extents use valid nonnull scratch buffers.

Rank-three through rank-fifteen intent(inout) tensors, ranks above fifteen and
rank-three through rank-fifteen function results remain unsupported. Optional real inputs remain
rank one/two/three. Shape annotations still validate the referenced axis against the
actual rank and configured extent. The independent cube-input fixture runs C11,
C++17 and Python clients for all three numeric categories in checked and optimized
builds, including all axis orders, strided/endian conversions and empty extents.
See the independent rank-three output fixture and
[Wishart sampling contract](../../bindings/python/README.md#wishart-and-inverse-wishart-batch-sampling).

## Stateful functions and optional arrays

Array-input functions can combine serialized state codecs with optional-array
presence flags. They return their native scalar/array result through caller-owned
C storage and append call-level status, as other array functions do. State is
decoded before the function call and exported afterward, including when the
native result is NaN. Status 0 means a valid call, not numerical success or
convergence. Extent/flag errors and codec errors preserve result/state.

Python puts state parameters first so required state can precede native optional
inputs; C keeps native argument order with array flags and result/status appended.
Scalar functions return float, with no out mapping. A nonzero C call status raises
RuntimeError; Python storage/ownership validation raises before C. State objects
have no default and must belong to the same loaded library instance. Coverage
and shape tables record native optional state promoted to required C state.
The native optional_policy field remains required: C array pointers are always
required, even when a configured flag makes the corresponding native array absent.

Long Fortran adapter formal lists wrap below the free-form limit. Other existing
short signatures are unchanged. The independent stateful-function fixture tests
optional presence, scalar results, state export on NaN, guards, promotion review
and compiled C/Python behavior. See the
[multivariate CDF contract](../../bindings/python/README.md#multivariate-box-cdf-and-normal-log-cdf).


## Module scope in generated Fortran

Generated adapters use one module-level `implicit none`; contained wrappers
inherit that rule. Intrinsic kinds and shared RNG codec imports appear before
`contains`, alongside native-procedure imports. Codec imports are grouped by
module and reused for identical bindings. Distinct codec bindings receive
separate private aliases, including when different procedures use the same
state argument name; aliases also avoid public wrapper names.

This changes source organization without changing C symbols, prototypes,
argument order, numerical formulas, or state transport. Generator regression
fixtures compile shared and distinct codecs with checked and optimized builds.

Validation commands from the repository root (CMD):

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
python -m unittest discover -s bindings/python/tests -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check
```

## Comments on explicit-shape arguments

Generated declarations omit a leading `shape (...);` or `(...);` comment when
it matches the explicit extents already shown in the declaration. Descriptions,
value constraints, and native assumed-shape annotations are retained. RNG buffer
comments describe the caller-owned components without repeating the declared
component count.

## Rank-three integer outputs

Explicit-array adapters now accept default-integer `intent(out)` arrays with
rank three, alongside real rank-three outputs. C uses `int *`; Python allocates
or validates Fortran-contiguous `np.intc` output cubes. Dimension and state
policies are unchanged. Rank-three through rank-fifteen intent(inout) arrays and ranks
above fifteen remain unsupported. The independent rank-three fixture compiles real and integer C and
Python clients; the random_table manifest exercises this pattern in SciFort.

## Complex explicit-array transport

Complex arguments of the configured native kind are supported for ranks one through fifteen
intent(in/out) arrays. Native complex scalars,
intent(inout), higher ranks and complex function results are rejected. Existing
real/integer interfaces keep their transport and error behavior.

The C ABI uses `const double *` inputs and `double *` outputs with interleaved
(real, imaginary) pairs. Generated real(c_double) bind(c) dummies prepend an axis
of length 2 to the logical shape. Local complex(cg_kind) allocatable arrays are
allocated only after extent, input-policy and state validation. Inputs are
converted with cmplx; output real/imaginary components are exported only when the
native status is zero. State codecs export state even after native errors.
This avoids copying unspecified native outputs on failure, at the cost of
workspace and copies. Caller complex buffers remain unchanged on every error.

Coverage records label complex arguments `interleaved_f64`; generated shape
documentation shows physical pair-axis shapes. The Python runtime allocates and
validates native-endian, aligned, Fortran-contiguous complex128 buffers. Complex
inputs accept numeric real/complex arrays; all input/output overlap remains
forbidden. No language complex object layout or Fortran descriptors cross the
C ABI. The independent complex fixture compiles and runs C11, C++17 and Python
clients with bounds-checked and optimized Fortran builds, including deliberately
partial/undefined native output on error.

## Reviewed scalar-only adapters with paired outputs

A `subroutines` or `array_functions` entry may set `"scalar_only": true` with
`"dimensions": []` and `"shapes": {}`. This explicitly selects the existing
status/output-pointer adapter convention for procedures without native arrays.
Without that opt-in, an empty dimension policy remains an error. Scalar-only
policies reject native arrays or declared dimensions. Serialized RNG state is a
scalar native object with its existing separately reviewed state codec.

Scalar subroutines may return multiple real/integer outputs. Status-free natives
still require `synthetic_status`; optional real/integer inputs still require
`required_optional_scalars`. Function policies retain `result_argument` and
`optional_policy`. Numerical NaN/infinity is retained on call-level status 0.
Coverage records distinguish `scalar_subroutine` and `scalar_function`; the
aggregate report's historical `array_adapters` category includes these reviewed
output/status adapters as well as adapters with array arguments.

The normal-inverse-gamma manifest demonstrates scalar joint densities, paired
moments, paired single sampling and matching batch output vectors. Python uses
one group with scalar density calls and `ArrayResult` for paired outputs.
See [the native shape contracts](../../docs/normal_inverse_gamma_shapes.md).

## Opaque owned objects through reviewed flat bridges

A subroutine policy can declare `opaque_handles`, for example:

```json
"opaque_handles": {
  "handle": {
    "type": "gaussian_kde",
    "release_symbol": "scifort_gaussian_kde_destroy_f64"
  }
}
```

For `opaque_handles`, the native argument must be a nonoptional scalar `type(c_ptr)` with explicit
`intent(in)`, `intent(out)` or `intent(inout)`. Input pointers become C `void *`
values; output/inout slots become `void **`. Arrays of pointers, optional handles,
function results, state-codec/handle overlap and implicit ownership inference are
rejected by that policy. Each release symbol must be selected in the same manifest and accept
exactly one matching inout handle followed by a required native integer status,
in that order. Status-first release declarations are rejected because the Python
owner uses the same portable `(void **handle, int *status)` calling convention.
It must
clear its slot on success and accept a null slot as already closed.

`type` is a reviewed Python identity tag, not a C object layout or a runtime C
pointer validator. An owning output must be released exactly once. Raw C callers
must never pass foreign, fabricated or dangling addresses, duplicate ownership,
or unload the library while an object is alive. A null input can be handled by
the native bridge; its status is bridge-specific. Array extents/layout/buffer
requirements still apply. The C ABI never exports native object fields or
Fortran descriptors. There is no global handle registry.

Rank-one borrowed pointer lists use a separate `borrowed_handle_arrays` mapping
with the same `type` and `release_symbol` fields. Native arguments must be
nonoptional assumed-shape `type(c_ptr), intent(in)` arrays. The generated C
argument is `void *const *`, with an explicit reviewed length; empty lists still
need a valid array pointer. Entries borrow live objects, may repeat, and never
transfer ownership. The release procedure remains selected and checked in the
same manifest. Function results are excluded. Callback procedures require an
explicit `callback_input_handles` review for every borrowed array and a native
integration that snapshots those values before any callback can run; generated
`owned_array_arguments` with snapshot access provide that integration.

Python accepts a list or tuple of `OwnedHandle` values. It freezes the sequence,
retains every owner, validates its full type/release policy and library identity,
and locks all distinct owners in identity order through the native call.
Closed, foreign, mistagged and nonhandle entries are rejected before C execution.
C clients must prevent concurrent mutation or destruction and must never provide
fabricated/dangling pointers. Null-entry behavior belongs to the native bridge.
The independent `test_borrowed_handle_arrays.py` counter fixture checks empty
and repeated lists, C11/C++11 clients, Python validation, reverse-order calls and
concurrent close in checked and optimized builds. It imports no SciFort module.

Generated Python groups return an `OwnedHandle` for every nonnull handle output,
including native failure outputs if a bridge supplies one. A null output is
`None`. Handles retain the loaded library, reject copying/pickling and release
storage on explicit `close()` or finalization. Input handles are checked against
the library instance and full type/release policy. Per-object reentrant locks
serialize C calls against close; multiple handles are locked in identity order.
Closed handles are rejected before entering C. Cleanup errors are reported by
explicit close; finalizers suppress exceptions. Existing numeric-only calls use
a fast path without handle-lock processing.

This first implementation generates adapters for **flat bridge procedures**;
it does not infer constructors, type-bound dispatch, allocatable result storage,
or ownership from arbitrary derived-type definitions. The project-specific
[Gaussian KDE bridge](../../src/c_api/gaussian_kde_bridge.f90) owns a native
estimator and calls its type-bound methods, copying allocatable evaluation
results into caller-owned buffers. Its small Python facade provides an estimator
API. Further types can reuse the pointer policy and runtime with their own
reviewed flat bridges. The independent `test_opaque_handles.py` fixture checks
this mechanism with a non-SciFort counter in checked/optimized Fortran, C11,
C++17 and Python, including concurrent close/call serialization.

The KDE integration/resampling/marginal manifest also composes these existing
policies: two borrowed input handles, one borrowed input plus an independently
owned output, and handles combined with explicit RNG state codecs. No new
runtime special case is needed. The counter fixture verifies returned ownership
and concurrent reverse-order calls; KDE tests verify type-bound dispatch,
native RNG consumption and copied marginal storage. Python coordinate-index
normalization remains in the estimator facade; the flat C marginal bridge uses
the native one-based coordinate convention.

The reviewed KDE bridge also exposes copied covariance/inverse matrices and a
transactional bandwidth update. It composes existing opaque input handles,
scalar-only status procedures and output dimensions; no generator special case
for type-bound methods is required. See the [Python contract](../../bindings/python/README.md#kde-covariance-and-bandwidth-updates).

The reviewed ECDF bridge composes two independently owned outputs for CDF/SF
construction and for confidence bounds, with scalar information queries and
output-defined exact array lengths. Native ECDF/Greenwood shape constraints are
listed in [ecdf_shapes.md](../../docs/ecdf_shapes.md).

Dependency inspection reads module boundaries and USE statements (including
procedure-local imports) with fparser's logical-line reader and statement
parsers. It does not interpret numerical bodies, which may use Fortran 2018
assumed-rank, SELECT RANK or STOP QUIET syntax. Original sources are hashed and
compiled. Module termination, duplicate providers, ordering, cycles, preprocessing,
INCLUDE and submodule restrictions remain checked. Numerical syntax/semantics
are the compiler's responsibility; reviewed interface generation still uses its
full parser and existing supported grammar.

The reviewed logrank bridge uses existing rank-one input arrays, four independent
nonnegative dimensions and two scalar outputs. Its status guard validates finite
data and alternative codes before native calls; zero variance retains native
NaN results with success status. No generator/runtime changes were needed.
The lightweight interval type reduces the binding build closure without changing
existing type import paths. See [logrank_shapes.md](../../docs/logrank_shapes.md).

The reviewed censored-likelihood bridge uses five rank-one inputs with four
independent nonnegative dimensions; the lower and upper endpoint arrays share
one dimension. Existing policies enforce that pairing without extending the
generator. Python converts `(ni,2)` interval matrices to the two vectors; native
construction, parameter validation and likelihood calculations remain outside
the generator. See [censored_shapes.md](../../docs/censored_shapes.md).

Lognormal, gamma and beta censored adapters extend the same reviewed policy with
one or two explicit scalar shape parameters. No parser, code generator or Python
runtime change is needed. Native parameter-vector shapes and the finite rounded
upper-support restriction for beta are documented in the shared censored contract.

Logistic, Laplace, Cauchy and Rayleigh censored methods reuse the same flat adapter
policy without shape parameters. Native private helper vectors and the shared
location/scale helper require `params(2)`; the generator/runtime and dependency
graph are unchanged. Their censoring, endpoint and scale conventions are recorded
in the shared censored contract.

The complete 29-family censored policy now includes all 19 remaining native
location-scale-only families (38 additional symbols). It uses existing array,
scalar and status policies; no generator/runtime extension is involved. Bounded
adapters reuse native empty-data parameter checks rather than duplicating support
arithmetic. Packed specialist, inverse-Gaussian and compact helper array shapes
are documented in the shared censored contract.

A further 26-family positive-shape batch adds 52 symbols using one required
binary64 scalar shape before location/scale, with no generator/runtime changes.
All 110 censored adapter methods retain reviewed explicit lengths and status
outputs. Native empty-sample parameter validation preserves reciprocal-power and
bounded-width constraints; the contract lists shape keyword names and packed
helper layouts, including generalized-normal six-component vectors.

The remaining 25 one-shape censored families add 50 symbols (80 families,
160 methods total) using the same generator/runtime. Signed, zero, bounded and
integer shapes retain native parameter validation. Student t permits positive
infinite degrees of freedom. Nakagami's scalar `nu_shape` avoids collision with
the exact-observation count `nu`; the high-level Python keyword remains `nu`.
See the [one-shape limits and helper layouts](../../docs/censored_shapes.md#remaining-one-shape-batch-limits).

The final 29 censored families add 58 symbols: all 109 implemented native
families now have log-likelihood and NNLF adapters (218 methods). Existing
policies support two to four ordered scalar shapes and the same five vectors;
no generator/runtime extension is needed. Native empty-data validation retains
coupled bounds, finite-support guards and specialist parameter subsets.
See [multi-shape limits](../../docs/censored_shapes.md#multi-shape-batch-limits).
The reviewed bounded-fit bridge adds ordinary and censored fits for all 109 native continuous
families (218 entry points). It flattens native allocatable parameter results and
logical success flags into caller-owned vectors and integer/real scalar outputs.
The generator's existing dimensions, integer outputs and status policies handle
these adapters without a parser/runtime extension. Adapter status is distinct
from optimizer status; see [fitting contracts](../../docs/fit_shapes.md).

Fitting adapters call the native public overloaded fit names. Censored-specific
implementations remain private and are selected through a `censored_data`
argument. Importing their private specific names is not a supported native API.


The fitting policy also covers all 21 native discrete families, with real and
C integer observation arrays (42 additional symbols; 260 total fitting symbols).
The reviewed dimensions handle variable-length Poisson-binomial parameter
vectors without a parser or runtime change. Native/Python integer projection
and parameter-vector contracts are documented in
[discrete fitting contracts](../../docs/fit_shapes.md#discrete-families-and-lattice-contracts).


The reviewed ordinary discrete-likelihood bridge adds 84 entry points for all
21 native discrete families. Existing real/integer array/scalar, independent
dimension and output-status policies handle the adapters without a generator
or runtime extension. Native numerical results are retained separately from
extent-validation status. See the
[ordinary likelihood contracts](../../docs/discrete_likelihood_shapes.md).


The ordinary continuous-likelihood policy adds 218 entry points for all 109
named native continuous families, joining the same Python `likelihood_bridge`
group as the 84 discrete methods. Existing scalar/array/status policies handle
the bridge without a generator/runtime extension. Source comments record every
native observation dimension and empty-sample reduction. See the
[continuous likelihood contracts](../../docs/continuous_likelihood_shapes.md).

The reviewed univariate sampling policy adds 130 batch entry points using the
existing state-codec and synthetic-status policies. It exposes independent
sample/probability lengths for Poisson-binomial sampling and supplies required
location/scale values through thin native bridges. No parser or runtime
extension is needed. See [sampling contracts](../../docs/sampling_shapes.md).


Twenty scalar-parameter discrete probability policies exercise the existing
scalar, pointer-bulk and explicit-shape elementwise backends (480 available
symbols: 60 established scalar symbols reused and 420 new symbols).
Thin elemental bridges resolve native real generic overloads, normalize the
varying argument to `k`/`q`, and escape `lambda_`. Python parameter-name adapters
retain SciPy's `M`/`N` spelling without changing generator/runtime rules. No
extra uniform numerical filter is imposed, so all forms retain native results.
See [discrete probability contracts](../../docs/discrete_probability.md).

Twenty additional continuous location/scale probability policies use the same
scalar, pointer-bulk and explicit-shape elementwise backends: 480 available
symbols, reusing 60 established scalars and adding 420 symbols. Their thin
elemental bridges supply required location/scale arguments and normalize
probabilities to `q`. Native numerical validation is retained without imposing
an extra bulk-only parameter filter. No parser, runtime or build-script change
is required. See [location/scale probability contracts](../../docs/location_scale_probability.md).

Twenty single-shape continuous probability policies use these same backends,
adding a required scalar/broadcastable shape parameter before location/scale.
They provide 480 available symbols, reusing 60 established scalars and adding
420 symbols. Their required-argument bridges preserve native shape domains,
including triangular endpoint modes and negative/zero generalized-Pareto
shapes. Inverse Gaussian uses `mu` at the bridge/Python boundary while native
Fortran retains `mu_shape`. Probability comments describe the tail generally
so that shared argument documentation applies to both PPF and ISF. No parser,
runtime or build-script extension is needed. See
[single-shape probability contracts](../../docs/single_shape_probability.md).

The remaining 29 single-shape continuous policies use the same backends,
providing 696 symbols with 87 existing scalar definitions and 609 additions.
Native scalar contracts include signed/nonnegative shapes, integer-valued
counts and unwrapped circular von Mises tails; no generator/runtime change
is required. A thin Python exponnorm adapter exposes SciPy's `K` spelling.
See [remaining single-shape contracts](../../docs/remaining_shape_probability.md).

Twenty continuous policies with two to four shape parameters use the same
scalar, pointer-bulk and explicit-shape elementwise backends. They reuse 60
scalar symbols and add 420, retaining native parameter order and coupled
shape validation. No generator/runtime or build-script change is required.
See [multiple-shape probability contracts](../../docs/multi_shape_probability.md).

The final nine continuous probability policies reuse the same scalar,
pointer-bulk and explicit-shape elementwise backends. Their 216 symbols
reuse 27 established scalars and add 189 symbols. Required-argument bridges
preserve native noncentral, coupled hyperbolic and S1 stable contracts.
No generator/runtime extension is needed. The standalone library builder
uses GCC response files to avoid Windows command-line length limits with
the expanded source closure. All 109 native
continuous families and 20 scalar-parameter discrete families now expose
eight probability methods (129 groups, 1,032 methods). See the
[final continuous-family contracts](../../docs/final_probability.md).

The `distribution_special` policy exposes 47 native distribution special
helpers through the existing scalar, pointer-bulk and explicit-shape
elementwise backends. The generated `special` Python group has no defaults
and keeps native argument ordering. Required real-valued bridges validate
integer-valued binary64 counts before the six native integer-argument calls;
continuous-count parameter inverses remain real. There is no generator or
runtime extension. See the [helper contracts](../../docs/distribution_special.md).

The same policy now includes 24 core probability special functions (71 methods,
213 symbols total), forwarding existing beta/gamma, normal, logistic and entropy
kernels. No backend extension is needed. See the
[core kernel contracts](../../docs/core_probability_special.md).

The same `special` group now also covers 17 stable elementary/error/Bessel and
Box-Cox methods: 88 methods and 264 symbols total. The bridge maps native
Box-Cox `lambda` to Python-compatible `lmbda`; no backend change is required.
See [contracts](../../docs/stability_special.md) and the
[distribution shape audit](../../docs/distribution_shape_audit.md).

The special policy additionally exposes 19 real gamma/combinatorial/factorial,
hypergeometric and Owen-T functions (107 methods, 321 symbols total). Four
functions have guarded binary64-to-default-integer adapters; polygamma orders
and multigammaln dimensions reserve one integer unit for native increments.
No generator backend extension is required. See
[contracts](../../docs/gamma_probability_special.md) and
[power-transform shape documentation](../../docs/power_transform_shapes.md).

The special policy also covers 25 error/Bessel and normalizer methods (132
methods, 396 symbols total). Six named normalizer helpers are SciFort extensions;
kn/yn reuse the checked binary64 integer adapter. No backend change is required.
See [contracts](../../docs/bessel_probability_special.md) and
[probability-plot shape comments](../../docs/probability_plot_shapes.md).


The special policy now includes eight zeta/exponential-integral methods (140
methods, 420 symbols). The separate integrals policy demonstrates paired scalar
outputs and matching array outputs with the existing scalar_only/subroutine
backends. Python api.integrals returns ArrayResult for both forms. No backend
extension is needed. See [contracts](../../docs/zeta_integral_special.md).

The paired integral bridge opts into the existing structured shape prototype.
Its `n=size(x)>=0` annotations and matching output shapes are checked against
`integrals.json`; scalar paired policies use empty dimension contracts.


The probability_plot policy exposes five named plotting adapters through the
existing structured array backend. Python api.plots uses output-dimension
defaults for grid capacity and returns n_used for the meaningful prefix,
including zero for empty normality plots. Stable integer IDs select native
names; the bridge validates parameter counts, brackets and native terminating
input paths. No string/callback/backend extension is introduced. See
[contracts](../../docs/probability_plot_c_api.md) and the
[generated shape tables](../../docs/probability_plot_bridge_shapes.md).


The power_transform policy adds eleven status-returning fits, optimizers and
likelihood calls with the existing structured-array backend. Column reductions
use native scalar kernels on shape-(n,k) data, returning shape-(k) likelihoods;
power grids share one shape-(n) sample across k candidate powers. There is no
backend/runtime extension. See [contracts](../../docs/power_transform_c_api.md)
and [generated shape tables](../../docs/power_transform_bridge_shapes.md).


The power_transform_nd policy adds two flat-buffer reduction symbols to the
existing power_transform Python group. Checked shape products and integer axes
keep descriptors out of C; the PowerTransforms compatibility facade inherits generated support for
NumPy axes, shaped outputs and original-input alias checks. Existing eleven
methods and their generated specifications are preserved. No shared backend
or runtime change is needed. See [contracts](../../docs/power_transform_nd_c_api.md)
and [shape tables](../../docs/power_transform_nd_bridge_shapes.md).


## Opt-in multidimensional reduction facades

A Python array group may add a `reductions` object keyed by the native procedure
name. Each entry describes reviewed flat-buffer roles, for example:

```json
"reductions": {
  "power_boxcox_llf_reduce": {
    "name": "boxcox_llf_nd",
    "input": "flat",
    "shape": "dims",
    "output": "values",
    "output_shape": "out_shape",
    "output_rank": "rank_out",
    "count": "k",
    "axis": "axis",
    "keepdims": "keepdims",
    "max_rank": 15
  }
}
```

The selected raw procedure must already have a reviewed structured shape
contract. Input values are required rank-one binary64 or C-int arrays; output values
are required rank-one binary64 arrays. Input
shape and output shape are required rank-one integer arrays of the same
length; result rank is an integer scalar. Input count, rank-vector length and
output count must be three distinct dimensions defined by their respective
buffer lengths. The output-only count dimension needs an `output_dimensions`
default of one. Axis and keepdims are required integer scalar inputs with raw
defaults of zero. Output fields are exactly the values, shape and rank roles.
Additional inputs may be ordinary required/defaulted scalar parameters, or
explicitly reviewed shared real vectors as described below.
Other array-conversion policies, handles, optional arrays and state codecs
cannot be combined with this prototype.

Native semantics require axis zero for all elements, otherwise a one-based
axis; keepdims is zero or one. Output count is exactly the retained product,
or one for an all-elements scalar, and the output shape buffer has the input
rank's length. The generator checks role types and dimension relationships;
it does not prove the native product/indexing algorithm or infer these
semantics from comments. Review them against native validation and tests.

A generated method takes `data`, required scalar parameters, `axis=None`,
`keepdims=False`, defaulted scalar parameters and keyword-only `out=None`.
It uses NumPy zero-based/negative axes and returns shaped `ArrayResult`
values, including zero-dimensional scalar arrays. Axis tuples are unsupported.
`max_rank` must be an integer in [1,15]. Rank, extents and Python-integer
products are checked before packing and output allocation. `out` is one
aligned, writable, native float64 Fortran-contiguous ndarray of exact shape;
its overlap is checked against the original input before any packing copy.

Only opted-in groups inherit `ReductionGroup`. The generator emits the helper
as `_reductions.py` from `python_reductions.py`; `_runtime.py` stays unchanged.
Raw `_specs`, raw methods and C symbols are preserved. Public facade subclasses
can remain for import compatibility without duplicating shape handling.
The power-transform policy opts in both existing multidimensional likelihoods.
The independent `test_reductions.py` fixture uses differently named weighted
sum buffers and parameters, including checked/optimized compilation and NumPy
sum references. Run the entire generator suite with:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
```


The continuous_likelihood_nd manifest applies the opt-in reduction metadata to
218 existing continuous likelihood/NNLF methods. All family parameters remain
scalar; nobs, ndim and nout avoid collisions with native shape parameters n and
k. The Python likelihood_nd group has 218 raw flat-buffer methods and 218
shaped convenience methods, generated with the existing backend and helper.
Its bridge shares the local checked product/indexing implementation and calls
the existing native vector adapters. No runtime or generator backend extension
is needed for this family batch. See [contracts](../../docs/continuous_likelihood_nd_c_api.md)
and [shape tables](../../docs/continuous_likelihood_nd_bridge_shapes.md).


### Integer reductions and shared vectors

The reduction input category is inferred from the reviewed native declaration.
Integer observations require integer NumPy dtype, exclude booleans/floats and
are range-checked before C-int conversion. No automatic real/integer method
selection is introduced; distinct raw procedures and convenience names retain
their distinct parameter types. Real observation paths retain binary64 behavior.

A rule may add `"shared_arrays": ["p"]`. Each named argument must be a required
rank-one real input with its own independent dimension defined by its length.
It cannot be a reduction-role argument, have a configured fill/default or reuse
another dimension. These lengths join the three reduction dimensions in the
reviewed raw contract. Extra shared vectors are passed unchanged to every
slice; they have no observation axis and do not broadcast.

Output aliases are checked against original observations and shared vectors
before conversions. Shared vectors are then copied into disjoint C buffers,
so read-only input/input aliases are accepted without hiding output overlap.
Empty vectors are allowed when their native reviewed contract permits them.
The typed/shared compiled sum fixture verifies this independently of SciFort.

The discrete_likelihood_nd manifest adds 84 real/integer reduction symbols for
21 discrete families to the existing likelihood_nd group. Four Poisson-binomial
procedures use independent shared p vectors. Existing continuous and power-
transform policies need no metadata edits. See
[contracts](../../docs/discrete_likelihood_nd_c_api.md) and
[shape tables](../../docs/discrete_likelihood_nd_bridge_shapes.md).

### Named reduction facades

The optional top-level `reduction_facades` policy emits `_facades.py` mixins
with keyword-only model parameters and explicit public-to-native aliases:

```json
"reduction_facades": {
  "LikelihoodNDMethods": {
    "group": "likelihood_nd",
    "methods": {
      "binomial_nnlf_nd": {
        "method": "binomial_nnlf_nd",
        "integer_method": "binomial_nnlf_int_nd",
        "parameters": {"n": "n", "p": "p", "loc": "loc"}
      }
    }
  }
}
```

Each target must already be a reviewed shaped reduction. Aliases must cover
its model parameters exactly once; defaults come from that group's existing
policy. An optional integer partner must have matching reduction roles,
parameters, defaults and declarations, differing only in observation category
and permitted real-to-integer scalar input categories. Unknown, private,
reserved and duplicate aliases are rejected. Names retain Python case for
conventions such as `M`, `N`, `K` and class names.

The public owner inherits the generated class and supplies its reduction group
as `_nd`. The separate `python_facades.py` template implements range checks,
typed dispatch and call-status errors; shape, axis, shared-vector and output
handling remain in the existing reduction helper. `_runtime.py` and raw methods
are unchanged. Without this policy, no facade artifact is emitted. All 260
ordinary SciFort likelihood methods opt in; no distribution mathematics is
encoded in the generator. See the [usage guide](../../docs/likelihood_facade_nd.md).

### Grouped censored reductions

The opt-in top-level `censored_reductions` policy emits `_censored_nd.py` from
`python_censored_reductions.py`, with a `CensoredNDMethods` mixin for an owner
that supplies the raw group as `_censored_nd`. It is separate from the shared
runtime, single-input reduction helper and ordinary named facade generator.

```json
"censored_reductions": {
  "group": "censored_nd",
  "methods": {
    "normal_nnlf_nd": {
      "method": "normal_nnlf",
      "parameters": {"loc": "loc", "scale": "scale"}
    }
  }
}
```

Each raw procedure must match the reviewed five-buffer/four-shape censoring
protocol: `uncensored`, `left`, `right`, paired `lower`/`upper`, four shape
vectors, real scalar model parameters, integer axis/keepdims options and the
value/shape/rank outputs. Six independent dimensions have explicit zero minima
and reviewed buffer definitions. Output capacity defaults to one for the raw
all-elements call. Conversion/state/optional-array policies cannot be combined
with this protocol. The generator rejects inconsistent shapes, categories,
definitions, defaults, aliases and missing roles before emitting artifacts.

Public aliases cover model arguments exactly once and preserve existing raw
defaults. The helper checks independent reduced lengths, common retained
extents, paired endpoint axes, counts, output layout and aliases before making
disjoint copies. It performs no distribution mathematics. Native adapters call
existing vector routines. The independent fixture in `test_censored_reductions.py`
uses named weighted sums to verify packing and shape semantics. See the
[complete contract](../../docs/censored_nd_c_api.md).


## Batched bounded fitting protocol

The opt-in top-level `fit_batches` policy generates `_fit_batches.py`. It names
an existing array group and public methods, each with a raw `method`, explicit
`parameter_count` (or null for variable length), `censored` flag and optional
`integer_method`. The generator checks exact argument categories, ranks, intents,
shapes, dimension sources/minima, status role, outputs and shared defaults before
emitting methods. Integer partners must match the real protocol and defaults.
Other conversion or reduction policies cannot be mixed into this protocol.

Ordinary matrices use `n,np,nbatch`; censored matrices use
`nu,nl,nr,ni,np,nbatch`, independently sized sample groups and paired interval
matrices. A consumer inherits `FitBatchMethods` and supplies `_batch_bridge`.
SciFort configures 239 public methods over 260 raw adapters. See the
[full storage, shape and diagnostic contract](../../docs/fit_batch_c_api.md) and
[generated native shape table](../../docs/fit_batch_bridge_shapes.md).


## Shaped sampling facade protocol

The opt-in `sampling_facades` policy emits `_sampling_nd.py`. Each reviewed
method names a raw array adapter, a complete public-to-native `parameters` map,
finite public `defaults`, and a `probabilities` role (null for ordinary scalar
parameters). Public aliases may retain conventional uppercase letters.

The generator verifies exact parameter ranks/intents/categories, common
`n_samples` vector shapes, `n_samples=size(loc)`, a single explicit state codec,
status and output roles, and zero minimum lengths. An optional probability
matrix has shape `(n_prob,n_samples)` with `n_prob=size(p,1)`. Other conversion
or reduction policies are rejected. Defaults apply at the shaped Python layer;
the raw parameter arrays are always explicit. A consumer inherits
`SamplingNDMethods` and supplies `_nd_bridge`. Broadcasting and output shape
conventions belong to that Python layer; the C boundary remains contiguous
parameter arrays and caller-owned state. See the
[full contract](../../docs/sampling_nd_c_api.md) and
[generated shapes](../../docs/sampling_nd_bridge_shapes.md).


## Distribution summary batch/event protocol

The opt-in `summary_facades` policy generates `_summaries.py`. Each named
method identifies a raw adapter, `parameters` and `outputs` maps of event
shape symbols, and explicit facade `defaults`. Scalar event parameters use an
empty list; event vectors use one dimension; inputs and outputs may have two event axes.
Repeated event symbols enforce square matrices. Independent symbols allow separate
row and column covariance dimensions. `nbatch` is inferred from the first parameter
after its event axes, or from its vector length for a scalar event parameter.
The raw layout appends `nbatch` after those event dimensions. The generator
checks exact dimensions/sources, ranks, categories, intents, zero batch minimum,
output roles and defaults; state, optional, index and other conversion policies
cannot be mixed into this protocol. Raw array parameters always remain explicit.

The generated facade broadcasts leading batch axes, packs event axes first for
C, then restores event axes last. It validates original input/output overlap
before copying and preserves caller outputs on call-level errors. A consumer
inherits `SummaryMethods` and supplies `_bridge`; SciFort exposes this as
`api.summary`, backed by `api.summary_batch`. The reviewed manifests wrap 28 existing
methods across twelve multivariate families. See the
[complete contract](../../docs/summary_batch_c_api.md) and
[generated native shapes](../../docs/summary_batch_bridge_shapes.md) and
[matrix-family shapes](../../docs/matrix_summary_batch_bridge_shapes.md).

## Vector/matrix density batch protocol

The opt-in `density_facades` policy uses the same reviewed event/batch validation
and packing template as `summary_facades`, generating `_densities.py` with
`DensityMethods`. A consumer supplies `_bridge`; SciFort exposes it as
`api.density` backed by `api.density_batch`. The legacy template filename
`python_summary_facades.py` now contains the shared `_EventFacade` helper. The
existing `SummaryMethods._summary_specs` metadata remains available unchanged.

Density rules may additionally declare a `booleans` list. Each entry must name
an integer input with an empty event shape, transported as an integer vector
over the batch. Its Python default must be Boolean, and runtime values must
have Boolean dtype; integer 0/1 inputs are reserved for the raw C interface.
Original Boolean storage is retained for overlap validation before conversion
to C int. The bridge validates every flag as 0 or 1 before evaluation. Summary
rules do not accept this additional policy.

The twelve reviewed PDF/log-PDF bridges preserve native singularity and
nonfinite behavior without numerical changes. Required model arrays remain
explicit; only native scalar defaults are promoted at the high-level facade.
No state, optional-array, logical-conversion or index policies are mixed into
this event protocol. See the [complete contract](../../docs/density_batch_c_api.md)
and [reviewed shapes](../../docs/density_batch_bridge_shapes.md).

The same unmodified protocol also covers twelve simplex/count/table/directional
PDF/PMF and logarithmic methods, for 24 total `api.density` methods. Integer
metadata preserves strict C-int inputs for hypergeometric counts and contingency
tables, including rank-three table batches. Multinomial and Dirichlet-multinomial
evaluation counts remain native real arrays. Their trial/draw upper bounds and
hypergeometric absolute-sum checks reside in the native bridge, before every
output write; the event protocol does not mix in integer conversion policies.
Dirichlet point and concentration vectors use independent positive event
dimensions; the native bridge checks the documented full/shortened relationship.
These numerical and relational guards are not inferred from executable code.
See the [additional contract](../../docs/categorical_density_batch_c_api.md)
and [reviewed shapes](../../docs/categorical_density_batch_bridge_shapes.md).

The reviewed [multivariate sampling batch manifest](../../bindings/cabi_config/multivariate_sampling_batch.json)
adds eleven explicit-state array-group methods without changing generator logic.
Each native bridge calls one existing single-draw sampler per parameter slice,
returning native per-draw statuses separately from call-level shape/count/state
errors. The Python `MultivariateSampling` facade uses generated raw shape/type
metadata for event-axis packing; it supplies broadcasting and caller-buffer
validation without adding descriptors to C. See the
[contract](../../docs/multivariate_sampling_batch_c_api.md) and
[shape documentation](../../docs/multivariate_sampling_batch_bridge_shapes.md).

The reviewed [multivariate probability batch manifest](../../bindings/cabi_config/multivariate_probability_batch.json)
adds five explicit-state array-group methods for normal CDF/log-CDF, Student t
CDF and centered normal/t boxes. It reuses the existing shape-contract, logical
option and state-codec machinery. The handwritten Python `Probabilities` facade
packs broadcast event axes using generated raw metadata and preserves integer
diagnostic outputs. Numerical errors are per-point; call-level guards precede
evaluation. Box status zero does not imply convergence to the requested target.
See the [contract](../../docs/multivariate_probability_batch_c_api.md) and
[reviewed native shapes](../../docs/multivariate_probability_batch_bridge_shapes.md).

The [multivariate parameter batch manifest](../../bindings/cabi_config/multivariate_parameters_batch.json)
adds normal fitting and normal/t marginal extraction. Optional rank-three real
input arrays retain native presence semantics for covariance batches; required
rank-two integer index arrays use the explicit Python-only zero-based policy.
Independent fixtures exercise both capabilities without SciFort dependencies.
The `MultivariateParameters` facade packs trailing row-observation/event axes,
broadcasts fixed parameters/index lists, and preserves native per-slice fit
statuses and partial results. See the [contract](../../docs/multivariate_parameters_batch_c_api.md)
and [reviewed array shapes](../../docs/multivariate_parameters_batch_bridge_shapes.md).

The [distribution batch manifest](../../bindings/cabi_config/distribution_batch.json)
adds twelve Poisson-binomial and normal-inverse-gamma probability/score/density/
paired-sampling adapters using the existing explicit-array and state-codec
protocols. The two family facades use a shared handwritten metadata-driven batch
packer, also used by multivariate parameter operations. Probability-vector
scores retain their event axis, while paired samples have two scalar outputs
per parameter slice. The generator itself is unchanged in this batch. See the
[contract](../../docs/distribution_batch_c_api.md) and
[reviewed native shapes](../../docs/distribution_batch_bridge_shapes.md).

The reviewed `bindings/cabi_config/score_batch.json` manifest defines fifteen
standardized distribution score batches. It exercises existing generated
explicit-shape rank-one inputs and multiple real/integer outputs; generator
templates are unchanged. See the
[score batch contract](../../docs/score_batch_c_api.md) for numerical guards and
[shape annotations](../../docs/score_batch_bridge_shapes.md).

## Public API coverage candidates

The project-independent `audit.py` reports public module procedures without a
configured interface or an observed C call path. It follows explicit import
renames and same-module calls across native and bridge files; indirect
reachability is recorded separately from a reviewed interface contract. Generic
overloads, unresolved exports and unsupported source syntax remain visible.
The report lists declared arrays for subsequent manual shape review.

```bat
python tools/cabi_generator/audit.py src/stats src/special --abi-source src/c_api --manifest-batch bindings/cabi_config/manifests.json --python-policy bindings/cabi_config/python.json --output docs/cabi_uncovered_apis.json
```

Add `--check` to check the saved JSON/Markdown without writes. Inspection errors
produce a saved, explicitly incomplete report and a nonzero exit code; they
are not treated as evidence of a missing API. The
[current SciFort report](../../docs/cabi_uncovered_apis.md) scopes native
inspection to probability/statistics and special-function sources. It does not
claim numerical parity or require every public helper to become a stable C ABI.


## Audit compatibility and progress

The audit accepts private- and public-default modules without weakening the
wrapper generator's explicit-public/private-default requirement. Known local
and ONLY-import declarations can be inventoried; wildcard reexports remain
unresolved. Add `--progress --timing` to the audit command for per-source progress,
elapsed seconds and cache statistics.

An interface/inventory parser projection handles two-argument ATAN, QUIET on ERROR STOP,
assumed-rank declarations and SELECT RANK with a simple named selector, including
`select rank (alias => array)`. Associated names keep their lexical scope and
do not create false imported-function calls when used as array references.
Recursive elemental function prefixes are projected without `recursive` for the
F2008 inventory parser; the feature is recorded explicitly. The
report lists every projected source and feature. Assumed rank is recorded as
`rank: null`, `shape: ".."`, `assumed_rank: true`; all rank branches are visited
conservatively. Argument expressions and imported call names are preserved.
Component/expression selectors and other unsupported syntax remain explicit
inspection errors. Projected numerical
bodies are never emitted or executed. The ordinary C emitter still rejects these
sources. Reviewed forwarding recipes may inspect their interface declarations,
then emit a new ordinary Fortran bridge that calls the original provider.

## Generated forwarding bridges

`forward_bridges.py` reads a schema-1 recipe and emits a private-by-default
Fortran module with explicit public forwarding subroutines. Native module names,
kind providers, selected generic specifics, shape documentation and error codes
are supplied by the consuming project. No numerical implementation is copied.

```text
python tools/cabi_generator/forward_bridges.py recipe.json
python tools/cabi_generator/forward_bridges.py recipe.json --check
```

Each entry names a public native target, its optional reviewed generic specific,
a new bridge name, `shapes`, `argument_docs`, a description and optional notes.
The recipe also supplies `source`, `native_module`, output `module`,
`kind_module`, `kind_name`, `status_argument`, positive `invalid_status`, `entries`
and an output `.f90` path. Original source cannot be overwritten. CLI generation
refuses to overwrite unmarked original output files; checks never write.

An entry may set `omit_optional` to a mapping from native optional `intent(in)`
arguments to short review reasons. Those arguments are absent from both the
bridge declaration and native call, retaining native `present`-dependent defaults.
Required arguments, status outputs and unknown names cannot be omitted. Separate
reviewed entries can expose explicit values and the native absence case without
encoding numerical default rules in the generator.

An entry can specialize assumed-rank arguments through `ranks`, or select a
runtime dispatch contract:

```json
"rank_dispatch": {
  "arrays": {"x": "x_shape", "y": "y_shape"},
  "minimum_rank": 1,
  "maximum_rank": 15
}
```

All participating arrays are represented as flat numeric buffers. Distinct
required integer shape vectors precede native arguments. The generated bridge
checks equal ranks, nonnegative extents, exact buffer products and representable
descriptor byte strides, then uses local pointers with the selected ranks.
Column-major views are created within Fortran; no descriptor or C complex layout
is exported. Empty arrays use local nonempty address placeholders with zero-size
views. All state is invocation-local. Original native shape, parameter and
numerical checks remain authoritative. Runtime dispatch supports reviewed numeric
arrays and default-logical outputs/decoded read-only inputs within 0..15. The
optional/fixed, rank-offset and independent-rank policies above extend this base
dispatch without exposing descriptors to C.

Functions with declared scalar or allocated assumed-shape results
can be forwarded as subroutines with a `result_argument` (default `value`). Array
results are computed once and copied to an exact-size caller buffer. Shape
mismatch returns the configured status. Native optional output status becomes
required; an absent native status is synthesized as zero on successful copying.
Other optional inputs preserve Fortran presence when passed between bridge and
provider. Types/ownership outside the supported numeric, logical and character
interface subset are rejected. The original provider and generated bridge must
be compiled together; metadata inspection does not certify numerical behavior.

Function calls with optional array inputs use explicit presence branches, so an
absent descriptor is never forwarded into result-call lowering. Up to four
optional array inputs are supported per function. This preserves absent versus
present-empty inputs and avoids an observed gfortran 17 `-ftrapv` null read while
retaining the checked fixture's diagnostics. Only one branch calls the provider.

The independent fixture compiles original F2018 providers with generated F2008
bridges in checked and optimized builds. C11, C++11 and Python calls cover every
rank 0..15, real/complex buffers, fixed-rank forwarding, scalar/allocated results,
presence semantics, empty arrays, storage mismatch, stride overflow and threads.

### Allocated record results

An entry may use `result_record` instead of `result_argument` to flatten one
reviewed numeric record result into caller-owned capacity buffers:

```json
"result_record": {
  "source": "src/result_types.f90",
  "module": "result_types",
  "type": "result_packet",
  "status": "status",
  "fields": {
    "values": {
      "argument": "values",
      "sizes": ["rows_used", "columns_used"],
      "allow_unallocated": false
    },
    "estimate": {"argument": "estimate", "sizes": [], "allow_unallocated": false}
  }
}
```

The generator verifies the result's local/imported type identity, public type and
components, default-integer status, and every non-status field against its
declared source. Each component must be a numeric scalar or an allocated
deferred-shape numeric array. Inheritance, parameters, private fields,
type-bound procedures, pointers and other ownership are rejected. Every field
must be reviewed; each generated buffer and size output has a distinct new name.
The entry's ordinary `shapes` define capacities, not the returned used sizes.

The native function is evaluated once. A nonzero native status is retained.
On native success, used sizes are reported, all allocations and capacities are
validated, and only then is any field's data copied. Oversized buffers are
zero-filled outside used sections. A missing required allocation or insufficient
capacity returns the configured invalid status with zero data outputs. Used
sizes are available on capacity errors. An explicitly permitted unallocated
array has zero used extents and zero data. Shape relationships between fields
remain the consuming numerical API's contract; they are not inferred.

No derived-type layout or descriptor crosses C. The normal explicit-array C
generator and Python runtime handle the generated numeric forwarding interface.
Independent checked/optimized native, C11, C++11 and Python fixtures cover
real/complex/integer fields, optional allocations, native failures, capacity
errors without partial field copies, empty results, imported type aliases,
presence-sensitive inputs, zero padding and concurrent calls.

A function whose record has no completion component can set `"status": null`
inside `result_record`. It must have the ordinary native default-integer
`intent(out)` status argument configured by `status_argument`; the generated
bridge always supplies that argument, including when it is optional natively.
The native status gates field validation and copying. Every record component
must still be reviewed; no successful completion is inferred from its data.

For a rank-one allocated array of records with numeric scalar components,
add `"array_size": "records_used"` to that status-null policy. The field rules
retain `sizes: []` and `allow_unallocated: false`, describing their scalar native
components. Each corresponding bridge field becomes a rank-one numeric output
buffer in the ordinary `shapes` mapping. `records_used` is one additional integer
output shared by all fields. Native order is retained, all capacities are checked
before any component values are copied, and remaining buffer elements are zero.
Empty allocated results are supported. Array-valued/owned/pointer components and
per-record completion interpretation are not supported by this mode.

An allocatable function result must be allocated on every native return, including
error and empty returns. This is the native function's reviewed Fortran contract;
the bridge cannot safely recover by assigning an unallocated function result.
For scalar records, individual unallocated components retain their existing
explicit allocation policies. Record-array counts are checked in a wide integer
kind before narrowing to the default-integer result count. The compiled
`test_forward_record_arrays` fixtures cover scalar records with external status,
record arrays, nondefault bounds, empty results, failure codes, missing scalar-record
components, independent capacities, concurrency and strict C11/C++11 clients.

## Native array attributes and logical presence

Reviewed numeric assumed-shape arguments may opt into
`"native_array_attributes": {"x": ["contiguous", "target"]}`. The listed
attributes must exist in the native declaration; scalar, unknown or missing
attributes are rejected. They remain native implementation requirements.
C arrays retain the existing contiguous column-major, valid-buffer and lifetime
contracts. This option does not expose native pointers or descriptors.

Mapped default-logical scalar inputs may combine `logical_inputs` with
`optional_scalars`. A zero presence flag ignores its integer value; one decodes
the reviewed false/true enum and passes an allocated native logical. Python
uses `None`, `False` and `True` distinctly. Other values/flags are rejected.

Presence-controlled arrays can define their own dimensions when the Python
policy supplies explicit `dimension_defaults` for absence. A present empty array
remains present, with its actual zero length. Absence is never replaced with a
fabricated empty native argument. The independent presence-dimension fixture
checks metadata, invalid defaults and checked/optimized C/C++/Python behavior.

Long literal integer PARAMETER table values can be omitted from audit ASTs;
the declarations, original source hashes and a visible projection label remain.
Nonliteral expressions and calls are retained. Audit-only parses are released
after each source summary instead of accumulating the entire repository's ASTs.

[QMC utilities](../../docs/qmc_c_api.md) add seven reviewed array adapters using
existing explicit-shape, logical-flag and RNG-codec capabilities. Native
optimizers keep their in-place API; C/Python adapters return a separate optimized
copy. [The bridge shape review](../../docs/qmc_bridge_shapes.md) records the
assumed-shape contracts.

## Rank-seven through rank-ten numeric transport

Numeric `intent(in/out)` arrays and staged nonoptional allocatable outputs now
support ranks seven through ten. Reviewed shape annotations accept dimension
axes through ten and still validate each axis against the argument rank and
configured extent. Ranks above fifteen, high-rank `intent(inout)` arrays and
high-rank function-result transport remain unsupported. Optional-array and
state policies are unchanged.

The independent `tests/test_rank_seven_ten.py` fixture compiles every new rank
for real, default integer and complex values in checked and optimized builds.
It runs C11/C++11 and Python clients, tests nondefault allocation bounds,
missing/wrong output allocations, preserved buffers, negative extents, empty
axes and rejected ranks/intents/annotation axes. SciFort's integration and
numerical contracts remain in its own manifests, bridges and Python facade;
see the [focused integration contract](../../docs/reduction_high_rank_c_api.md).


## Numeric transport through Fortran's rank limit

Numeric `intent(in/out)` arrays and staged nonoptional allocatable results now
support ranks one through fifteen. Shape annotations accept axes through fifteen
and validate them against the declared rank. Higher ranks, high-rank `intent(inout)`,
function-result transport and optional-array policies retain their restrictions.

Rank-fifteen complex tensors keep the existing interleaved column-major C byte
layout, but use flat assumed-size real component buffers in generated Fortran.
An additional component axis would exceed Fortran's maximum rank. Checked element
counts precede any allocation or component-buffer access: twice each nonempty
complex element count must fit the default integer; otherwise invalid status is
returned with outputs unchanged. Each supplied pointer must remain valid and
non-NULL, including empty buffers. The flat path preserves staged-result checks
and publishes outputs only on success. Ranks below fifteen retain their layouts.

`tests/test_rank_eleven_fifteen.py` is project-independent. It compiles real,
integer and complex transports at every new rank in checked and optimized builds,
with C11/C++11/Python clients, nondefault lower bounds, missing/wrong allocations,
empty axes, negative extents and unchanged buffers on error. A separate compiled
rank-fifteen complex fixture covers nonallocatable outputs and oversized counts.
SciFort's consuming policies remain in its manifests, bridges and Python facade.


## Explicit external source inputs

A pipeline may name an `external_sources` JSON configuration in addition to its
ordinary `source_directories`. This is opt-in support for reviewed dependencies
that use preprocessing/includes. Generation never runs a preprocessor or guesses
conditional module dependencies. Each external file records its normalized UTF-8
text SHA-256, explicit module providers/uses, included inputs and compiler flags.
The consuming project reviews those declarations against its exact selected
upstream revision. Unknown or modified inputs are errors, not auto-updated hashes.

The external configuration has `schema_version: 1` and a nonempty `dependencies`
list. Each dependency requires `name`, `url`, full 40-hex `revision`, a relative
checkout `directory`, `license_file`, `license_sha256`, and a `files` mapping.
Every file record requires `sha256`, `modules`, `uses`, `includes` and `flags`.
Names in `includes` reference other declared files in that dependency; included
files have an empty module list. Module/USE names are lowercase identifiers.
Flags are separate compiler arguments; no shell expansion is performed. Paths
must stay inside the declared checkout, which must stay inside the project root.
Source roots still reject implicit preprocessing/INCLUDE inputs without these
explicit records.

`external_sources.py CONFIG --prepare --root PROJECT` is an explicit standard-
library-only Git preparer. It validates source/license content before publishing
new checkouts, checks existing revisions and refuses to reset or overwrite
modified recorded files. Without `--prepare` it only verifies files. Generator
and `--check` modes never clone dependencies. Origin, pin, license and numerical
validation remain the consuming project's responsibility; a verified hash alone
does not establish numerical quality or a compatible license.

The generated build plan records `external_dependencies`, `extra_input_sha256`
for includes/licenses and `source_flags` for selected source files. Consumers
must verify these hashes and include them in build keys. When compiling flagged
sources separately, build their full module dependency closure first; normal
sources depending on them must find the resulting module files. Compiler options
are consumer/compiler-specific configuration, never hardcoded package policy in
the generator. The independent `test_external_sources.py` fixture checks module
ordering, real CPP compilation, changed/missing inputs, local pinned Git cloning
and preservation of user modifications. The consuming project's builder tests
cover option-specific compilation and include invalidation.

## Scalar-input/vector-output callbacks

The reviewed signature `real_to_real_vector` wraps a local non-pure abstract
`subroutine mapping(x, values)` with scalar `real(kind), intent(in)` and rank-one
assumed-shape `real(kind), intent(out)` declarations. Configure `interface`,
`signature`, `context` and a positive C-int `error_status`. Its C signature is
`int mapping(double x, int count, double *values, void *context)`. Context is
borrowed and may be null. Fill all requested entries and return zero; never retain
scratch storage or unwind exceptions across Fortran. Count may be zero. A count
exceeding C int range fails before narrowing or invoking foreign code.

A nonzero C callback status sets the configured call-level failure, skips later
foreign callbacks in that call and supplies NaNs while native execution finishes.
All ordinary output buffers/scalars are staged and preserved on callback failure.
Python exposes `func(float_point) -> real_vector`; it validates exact requested
shape and numeric type, copies into native scratch, and defers the original
`BaseException` until native return. User-context side effects are outside buffer
rollback. No integration-specific statuses, dimensions or stopping rules are
embedded in this transport. The independent `test_vector_output_callbacks.py`
fixture compiles checked/optimized C11, C++11 and Python calls, including empty
vectors, partial C failure, supplied-buffer canaries, invalid results, recovery,
nested calls and independent concurrency.


## Non-pure point-vector callbacks

`real_vector_to_real_impure` wraps a local non-pure abstract function with
`result(...)`, explicit rank-one assumed-shape real `intent(in)` input and scalar
real result. Its prefix is empty, matching the reviewed scalar callback subset.
Configure `interface`, `signature` and `context`. The C signature is
`double callback(int count, const double *values, void *context)`; native/C
adapters are non-pure, so caller context may be updated. The existing
`real_vector_to_real` remains a pure reduction with its original contract.
Input length is unrestricted, including zero. Oversized native lengths return
NaN before narrowing to C int or calling foreign code. Python exposes
`func(owned_readonly_vector) -> real_scalar`, with original deferred exceptions.
No numerical interpretation of NaN or project status mapping is embedded here.

`real_vector_to_real_vector` wraps a local non-pure abstract subroutine with two
explicit rank-one assumed-shape real declarations, input `intent(in)` and output
`intent(out)`. Configure the same three fields plus positive C-int `error_status`.
The C signature is `int callback(int nx, const double *x, int ny, double *y,
void *context)`. Input and output lengths are independent and may be zero; both
are checked before narrowing. C inputs are borrowed/read-only; outputs are
borrowed/writable for the callback only. Return zero after filling all requested
entries. The generic vector-output failure flag/staging preserves caller outputs
on nonzero callback status and skips later foreign code while native execution
finishes. Python exposes `func(owned_readonly_input_vector) -> real_output_vector`,
checks exact requested shape/type and defers the original exception.

Contexts must remain live and are never retained. User-context side effects
cannot be rolled back. Native adapters explicitly permit recursion; consuming
native callback paths must also support it. The independent
`tests/test_multidimensional_callbacks.py` fixture compiles both new forms in one
module, with C11/C++11 contexts, empty/unequal lengths, retained Python copies,
mutation rejection, invalid results, partial failures, canaries, nesting and
independent concurrent contexts. Project-specific quadrature, RNG and dimension
rules remain in consuming manifests/bridges/facades.

Generated shape reports end with exactly one newline, including a final
scalar-only procedure with no dimension table. The shape-contract tests cover
this formatting case alongside array reports and documentation drift checks.

## Multiple scalar inputs and paired scalar outputs

`reals_to_real` supports a local non-pure abstract function with `result(...)`,
two or three scalar `real(kind), intent(in)` inputs and a scalar real result.
Configure `interface`, `signature`, `context` and integer `arity` (2 or 3),
matching the native declaration. C receives the inputs as doubles by value,
in declaration order, followed by the borrowed `void *context`; it returns a
double. Python exposes `func(first, second[, third]) -> real_scalar`. Exceptions
are deferred until native return, preserving the original exception object.
The existing `real_to_real` signature retains its one-input contract.

`integer_and_vector_to_real_pair` supports a local non-pure abstract subroutine
with four arguments: default-integer scalar input, rank-one assumed-shape real
input and two real scalar outputs. Configure `interface`, `signature`, `context`
and positive C-int `error_status`. Its C callback signature is:

```c
int callback(int index, int count, const double *values,
             double *first, double *second, void *context);
```

The integer is passed unchanged; the generator imposes no indexing convention
or numerical meaning. Vector length may be zero. Oversized lengths or integer
inputs outside C-int range fail before narrowing. Inputs are borrowed/read-only;
write both scalar outputs and return zero. Do not retain pointers or unwind
exceptions through Fortran. A nonzero callback status sets the configured
failure, skips subsequent foreign callbacks in that call, and supplies NaNs
while native execution finishes. Ordinary caller output buffers/scalars remain
unchanged on this callback failure. Context side effects cannot be rolled back.

Python exposes `func(integer, owned_readonly_vector) -> real_pair`, validates
exact result shape `(2,)` and numeric type, and defers the original exception.
Native adapters permit recursion; consuming native paths must also support it.
The independent `tests/test_nested_callbacks.py` fixture compiles mixed arities
and paired outputs in one module with checked/optimized Fortran, strict C11 and
C++11 clients, and Python calls. It covers context separation, empty vectors,
integer inputs, partial C failure, output canaries, invalid declarations/results,
exception identity, nesting and independent concurrent calls. Numerical bounds,
axis ordering and integration policies belong in consuming project bridges and
facades. These protocols do not themselves add a new SciFort integration API.

## Scalar plus vector/matrix callbacks

`real_and_array_to_real_array` wraps a local non-pure abstract subroutine with
three arguments: a real scalar input, a rank-one or rank-two assumed-shape real
input and a rank-one or rank-two assumed-shape real output. All four rank pairs
are supported. Configure the reviewed interface, borrowed context, positive
C-int failure status and explicit ranks:

```json
"callbacks": {
  "mapping": {
    "interface": "array_mapping",
    "signature": "real_and_array_to_real_array",
    "input_rank": 1,
    "output_rank": 2,
    "context": "context",
    "error_status": 8
  }
}
```

For these ranks the C signature is:

```c
int mapping(double scalar, int nx, const double *x,
            int ny1, int ny2, double *y, void *context);
```

Each array has one C-int extent per axis, in Fortran axis order; input extents
precede its pointer, followed by output extents and its pointer. Storage is
column-major, with the first axis varying fastest. Input and output shapes are
independent and may contain zero extents. Native adapters check each extent and
total element count against C-int capacity before narrowing or invoking foreign
code. Empty callback arrays need not be dereferenced; the generated outer entry
point's existing pointer-validity requirements are unchanged. Noncontiguous
native actuals use the compiler's normal array association/temporary handling;
no compiler descriptor crosses the C boundary.

Inputs are borrowed/read-only. Fill every requested output element and return
zero. A nonzero callback status sets the configured call-level failure, skips
later foreign callbacks and supplies NaNs while native execution finishes.
Ordinary caller outputs are staged and preserved on callback failure. Never
retain array pointers or unwind exceptions through Fortran. Borrowed context may
be null and must stay live; user side effects cannot be rolled back.

Python exposes `mapping(float_scalar, owned_readonly_array) -> real_array`.
Input copies preserve the native rank/shape and Fortran layout. Returned arrays
must have exactly the requested shape and numeric real dtype; no broadcasting
is performed. Strided and non-native-endian results are converted in Fortran
element order. The original `BaseException` is deferred until native return.
Adapters permit recursion; consuming native paths must also support it.

The independent `test_scalar_array_callbacks.py` fixture compiles all four
signatures in one module with checked/optimized Fortran, C11, C++11 and Python.
It checks non-square matrices, reversed native array views, empty shapes,
retained input copies, strided/endian conversion, invalid declarations/results,
partial C failure, output canaries, exception identity, nesting and independent
concurrent contexts. A genuinely empty native matrix with an individually
oversized extent checks rejection before any foreign callback without a large
allocation. No ODE state meaning, Jacobian dimensions, numerical
algorithm or SciFort status policy is embedded in this transport.

## Callback constructors and owned results

A reviewed callback subroutine may also declare `opaque_handles` for **new
`intent(out)` owners only**. Existing handles with `intent(in)` or `intent(inout)`
remain rejected on callback procedures: callback-triggered destruction could
otherwise invalidate an object still in use by native code. Non-callback handle
methods retain their existing contracts and locking.

Each new owner must be independent and have a release symbol selected in the
same manifest, accepting `(handle, status)` in that order. Native destructors
must be infallible for valid objects, accept a null slot and null the owning slot
when released. The generator validates the declaration, not the destructor's
semantic correctness. There is no global object registry or inferred ownership.

Generated adapters initialize private handle slots to null before native entry.
For status-returning callback failure, they release every returned private
owner through its configured generated destructor, preserve existing caller
handle slots and ordinary output buffers, and return the callback failure.
When no callback fails, native status/output semantics are retained, including
any nonnull native failure result: the caller must release every published owner.

Scalar-returning C callbacks cannot report a separate transport status. Python
therefore also disposes every returned owner before re-raising a deferred
callback exception, covering native constructors that finish and allocate
results after receiving NaN. The original exception object is preserved.
Cleanup failure is a destructor-contract violation; Python 3.11+ attaches a note
to the original exception. Python 3.10 retains the original exception without
the newer note facility. No result pointer survives successful cleanup.

The independent `test_callback_handles.py` fixture combines scalar callbacks,
vector-fill callbacks and the new scalar/array protocol with two independently
owned results. Checked/optimized C11/C++11/Python calls check successful owners,
partial C failure, preservation of existing caller slots, invalid/null callbacks,
exact Python exception identity, finalization and repeated zero-live-allocation
checks. Its private allocation counter is test instrumentation, not generated
or production runtime state. Solver creation, result fields, dense-output
evaluation and Python solver facades remain consuming-project work; these
features do not themselves expose SciFort's ODE solvers yet.

Local validation on Windows used GNU Fortran/GCC/G++ 17.0.0 experimental
20261129, Python 3.13.3, NumPy 2.2.6 and fparser 0.2.5. All 203 generator
tests passed, with checked/optimized compiled fixtures. The final array fixture,
including the oversized empty-extent case, also passed its two focused tests.
These checks used:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_scalar_array_callbacks.py -v
```

The new compiled fixtures use `-O0 -g -fcheck=all -fbacktrace` and `-O3`, each
with `-std=f2018 -fimplicit-none -Werror=implicit-interface`. Their strict C11
and C++11 clients use `-Wall -Wextra -Werror`. Python source also passed syntax
parsing for the declared Python 3.10 minimum; a Python 3.10 interpreter and
other platforms were not exercised. No native numerical source changed.

The regenerated SciFort runtime also passed all 34 sampled, adaptive, nested,
QMC and cubature integration regressions in each checked and optimized build:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_nested_integration_c_api test_adaptive_quadrature_c_api test_quadrature_c_api test_multidimensional_integration_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_nested_integration_c_api test_adaptive_quadrature_c_api test_quadrature_c_api test_multidimensional_integration_c_api -v
```

Their existing per-source QUADPACK options and focused dependency closures are
unchanged. Read-only verification checked all 1279 generated artifacts with zero
cache misses or parses. Python ASCII/syntax, documentation links and Git
whitespace checks passed. These results do not claim a full production DLL build
or `fpm test`.

### Per-procedure argument descriptions

Reviewed `subroutines` and `array_functions` entries may provide an optional
`argument_docs` object. Its descriptions override manifest-wide `argument_docs`
only for that entry; other arguments retain their manifest-wide defaults.
For example, a trajectory query can describe `times` as stored output times
while a dense query in the same manifest describes `times` as evaluation points.

```json
"argument_docs": {
  "times": "evaluation points within the retained solution interval"
}
```

Override keys must name arguments or configured dimensions of that entry.
Overrides must be a nonempty object of nonblank, single-line printable ASCII
strings. An entry may supply a description missing from the global defaults;
every emitted argument and dimension still needs a description. The policy is
not currently supported by scalar `functions` entries.

Generated Fortran declaration comments and shape-report meaning columns use
the same merged descriptions. Explicit-shape declarations continue to omit a
redundant leading `shape (...)` annotation. This policy changes documentation;
it does not change C declarations, argument order, shape validation or numerical
execution. Independent tests check scope isolation, fallback, malformed inputs,
Markdown escaping and unchanged executable adapters and C headers.

### Real and complex scalar/array callbacks

The scalar/array protocol also supports these reviewed signatures. The first
argument is always a real scalar; ranks one and two are supported independently
for both array arguments, giving 16 type/rank combinations.

| Signature | Native input array | Native output array |
| --- | --- | --- |
| `real_and_array_to_real_array` | real | real |
| `real_and_array_to_complex_array` | real | complex |
| `real_and_complex_array_to_real_array` | complex | real |
| `real_and_complex_array_to_complex_array` | complex | complex |

The configuration fields and C function-pointer parameter types are the same
as in the scalar/vector/matrix protocol above. Extents count native elements,
including for complex arrays. A complex pointer addresses consecutive pairs of
binary64 doubles: real part, imaginary part, then the next element in Fortran
column-major order. For a complex matrix this is storage shaped `(2,rows,cols)`;
the leading two is a storage convention, not an extra callback extent. Real
arrays keep one double per element. C99 complex types and C++ complex layouts
are not used.

Generated adapters explicitly pack/unpack the real and imaginary components;
they do not reinterpret native Fortran complex storage. Each logical extent
must fit C int. The total number of buffer doubles must also fit C int, so a
complex array has at most `floor(INT_MAX/2)` logical elements. Rejection occurs
before narrowing dimensions, allocating packing buffers or invoking foreign
code. Packing allocation failure reports the configured `error_status`, just
like callback failure. Empty extents, independent input/output shapes and
noncontiguous native array sections remain supported.

Python callbacks receive an owned read-only real or complex array, preserving
rank and Fortran element order. Complex outputs accept real or complex numeric
arrays of exactly the requested shape. Real outputs reject complex values
instead of discarding their imaginary components. Strided and non-native-endian
outputs are converted explicitly. Component assignment preserves signed zeros,
infinities and NaNs without evaluating identities such as `real + i*imag`.

Failure staging, exception identity and new-owner cleanup follow the existing
callback contracts. The independent `test_complex_array_callbacks.py` fixtures
exercise all 16 combinations, reversed native matrix sections, empty/oversized
extents, C output canaries, retained Python inputs, strided/endian returns,
invalid results, nesting and independent concurrent calls. A complex callback
constructor deliberately allocates two owners after callback failure; C and
Python checks verify cleanup and preservation of existing caller owners.

Focused CMD validation:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_complex_array_callbacks.py -v
```

The new fixtures use checked and optimized GNU Fortran, strict C11/C++11 and
Python clients. They test generic transport and ownership. Solver bridges,
configuration and numerical integration tests remain consuming-project work.

Local Windows validation passed all three focused complex-callback tests and
all 12 existing real ODE interface regressions. Compilers were GNU
Fortran/GCC/G++ 17.0.0 experimental 20261129; Python was 3.13.3 with NumPy 2.2.6
and fparser 0.2.5. Checked fixtures use `-O0 -g -fcheck=all -fbacktrace`, with
`-ftrapv` also used by the matrix fixture; optimized fixtures use `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C11/C++11 clients
use `-Wall -Wextra -Werror`. Python source passed syntax parsing for Python 3.10;
no Python 3.10 interpreter or other operating systems were exercised.

The production runtime regression command was:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_ode_c_api -v
```

The artifact refresh generated 1283 outputs. Comparison across 506 generated
Fortran/header and bridge files preserved executable Fortran tokens and header
bytes. Existing generated Fortran source and C declarations are unchanged.
Read-only verification checked all 1283 artifacts with zero cache misses/parses.
The broader generator run completed 211 tests successfully; the final focused
complex-callback run also covered malformed-signature validation and owned
callback results. SciFort now supplies a separate
[complex ODE integration](../../docs/complex_ode_c_api.md) for this protocol.

### Callbacks returning owned records

`real_and_array_to_owned_handle` and
`real_and_complex_array_to_owned_handle` wrap a reviewed non-pure native
`subroutine(scalar,array,owner)` interface. The scalar is real, the input array
has rank one or two, and `owner` is `type(c_ptr), intent(out)`. The record's
fields and numerical interpretation belong to the consuming project.

```json
"callbacks": {
  "factory": {
    "interface": "record_factory",
    "signature": "real_and_complex_array_to_owned_handle",
    "input_rank": 1,
    "context": "factory_context",
    "error_status": 8,
    "result_handle": {
      "type": "record",
      "release_symbol": "example_record_release"
    }
  }
}
```

For rank one, the C function-pointer type is:

```c
int factory(double scalar, int n, const double *x, void **owner, void *context);
```

Rank two adds a second C-int input extent before `x`. Extents count logical
elements; complex inputs are consecutive real/imaginary binary64 pairs in
Fortran element order. The same per-axis/count checks and packing-allocation
failure rules as the scalar/array protocols apply. Input pointers are borrowed
and read-only. Context is borrowed for the synchronous call and may be null.

The owner slot is null on entry. Return zero with a new, independent nonnull
owner to transfer ownership to the native consumer. The consumer must release
or publish every received owner, including when a later callback fails. It may
copy record fields then release the temporary, or republish the owner in its
own result. Never return borrowed handles, duplicate ownership or pointers to
callback buffers. Variable-sized records require neither fixed-capacity output
arrays nor a second invocation of the user callback to query sizes.

The release symbol must be selected in the same manifest, with one matching
inout opaque handle followed by a required native integer status. Its valid
object destructor must be infallible, accept null and clear the owning slot.
These declaration checks do not establish the destructor's semantic correctness.

Nonzero callback status and zero-with-null results set the configured failure
status and suppress later callbacks in the same native call. Any candidate
owner returned on failure is released through the configured destructor before
the native consumer receives null. Ordinary output staging and independently
returned outer-owner cleanup retain their existing guarantees. Native consumers
must handle a null callback result safely; the generator does not inspect or
validate the record contents.

Python callbacks receive an owned read-only input copy and return an open
`OwnedHandle` of the configured type from the same library instance. Successful
publication atomically detaches its pointer under the owner's lock. The Python
object then reports `closed=True`; the native consumer owns the transferred
allocation. Wrong-library, wrong-type, closed and non-handle results are rejected
without transferring existing caller resources. Original Python exceptions are
deferred until native return and cleanup. Independent callback frames support
nested and concurrent calls without an object registry.

`test_owned_output_callbacks.py` uses independent variable-length packets, all
four real/complex vector/matrix input forms, native consumption and republication,
partial C failure, null results, output canaries, exact exception identity,
wrong library/type checks, nested calls and concurrent transfers. Its C11 atomic
allocation counter is test-only instrumentation; no mutable production state
is generated.

Focused CMD validation:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_owned_output_callbacks.py -v
```

### Multiple-array callbacks

`arrays_to_arrays` describes a synchronous non-pure abstract subroutine with
2..8 assumed-shape array arguments. Each reviewed argument record specifies
`category` (`real`, `complex`, or input-only `integer`), `rank` (1..3) and `intent` (`in` or `out`), in
native dummy-argument order. Both inputs and outputs are required; `inout`,
optional arrays, scalars and derived types are excluded from this protocol.
The native argument category, rank and intent must match every record exactly.

```json
{
  "interface": "mapping_interface",
  "signature": "arrays_to_arrays",
  "context": "mapping_context",
  "error_status": 8,
  "arguments": [
    {"category": "real", "rank": 1, "intent": "in"},
    {"category": "complex", "rank": 2, "intent": "in"},
    {"category": "complex", "rank": 3, "intent": "out"},
    {"category": "real", "rank": 1, "intent": "out"}
  ]
}
```

An optional native_status_argument field names a trailing native default-integer
scalar intent(out) argument after the reviewed arrays. It is not listed among
the array argument records and adds no C callback parameter. The adapter sets
that native status to zero after successful transport; foreign failure, packing
failure or a previously failed callback sets the configured error_status.
Other integer kinds, nontrailing status, optional/array statuses and status
inputs are rejected. Native algorithms can therefore stop and clean up through
their ordinary callback-status checks. Outer callback-failure staging and
original Python exception propagation remain unchanged.

The independent test_callback_native_status.py fixture checks native-observed
success/failure values, real/complex matrices, empty buffers, partial C failures,
strict C11/C++11 callers, exception identity, concurrent calls and reentry in
checked and optimized builds.

Every array contributes one C `int` per logical axis followed by its buffer
pointer; a borrowed `void *context` follows the last array. The callback returns
an integer status. Real/complex inputs use `const double *`, integer inputs
`const int *`, and outputs `double *`; complex
elements use consecutive real/imaginary double pairs in column-major order.
Native descriptors and native complex layouts never cross the interface. Axis
and component counts are checked before narrowing to C int or packing storage.
Zero extents and noncontiguous native views are supported. Never dereference an
empty callback buffer; the Python callback transport accepts null pointers for
zero logical elements. Public adapter arguments retain their documented nonnull
buffer contract. The consuming native
procedure determines the requested shapes; the schema does not infer relations
between different arguments or implement solver-specific mathematical policies.

Fill every output element and return zero. Nonzero status sets the configured
call failure, fills native callback outputs with NaNs, suppresses later foreign
callbacks and retains ordinary outer output/ownership staging. Callback context
effects cannot be rolled back. Pointers are borrowed for the synchronous call
and must not be retained; buffers must not alias.

Python calls the user function with independent read-only copies of all input
arrays, in their native relative order. Return one array when the signature has
one output, otherwise a tuple/list with exactly one array per output, in native
relative order. Every result must have its exact requested shape and a compatible
numeric category. All results are validated and converted before any output is
published. Original Python exceptions are deferred through native cleanup and
then reraised. No broadcasting, hidden state or consuming-project names are
embedded in this protocol.

The independent `test_multi_array_callbacks.py` fixture exercises vector,
matrix and rank-three real/complex input/output arrays, mixed categories,
single/multiple outputs, noncontiguous native views, empty extents, overflow
guards, partial C failures, atomic Python publication, retained input copies,
exception identity, reentry and concurrent contexts. It compiles checked and
optimized Fortran plus strict C11/C++11 clients.

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_multi_array_callbacks.py -v
```

## Owned results with numeric side outputs

An `owned_result` may opt into `side_outputs` for ordinary native numeric
`intent(out)` scalars or literal explicit-shape arrays:

```json
"side_outputs": {"residual": "required", "sensitivity": "omit"}
```

`required` promotes an optional native output to a required bridge output and
always passes it to the native function. `omit` leaves an optional native output
absent; required native outputs cannot be omitted. Every retained output must be
reviewed. Allocatable/pointer outputs, runtime extents, logical values and
`intent(inout)` buffers are excluded from this protocol. Numeric buffers are
passed directly and may be overwritten even when native completion fails;
read them only after status zero. The owned destination and any transactional
inputs retain their existing completion/commit rules. Separate configured
entries can expose a result with and without an expensive or restricted output.
`test_forward_owned_side_outputs.py` checks native status precedence, completion
failure, omission, fixed capacities and checked/optimized C11/C++11/Python calls.

## Multidimensional borrowed native value inputs

For a reviewed required native `type`/`class` assumed-shape `intent(in)` array
with rank 2..15, add `shape_argument` to its `owned_array_arguments` rule:

```json
"items": {"type": "value", "access": "snapshot", "shape_argument": "items_shape"}
```

The bridge still receives a rank-one list of opaque handles, plus the new
required integer shape vector. Its length must equal the native rank; all extents
must be nonnegative and their product must equal the handle count. Product checks
avoid integer overflow, including shapes with zero extents. Handles are ordered
column-major (first index varies fastest), and are copied into invocation-local
native values before the unchanged provider executes. Repetition and ordinary
borrowed ownership/alias rules are unchanged. Configure the bridge shape vector
in `shapes` and `argument_docs`; it is not passed as a new native dummy.
Rank-one policies retain their existing signatures and omit `shape_argument`.
`test_forward_object_grids.py` compiles rank-two and rank-fifteen providers,
checks column-major order, zero extents, overflow/mismatched shapes and strict
C11/C++11/Python clients in both build profiles.

## Runtime-rank native function results

`rank_dispatch` can forward a native function when it has exactly one required
assumed-rank input and either `owned_result` or `result_capacity` is explicitly
reviewed. Its flat C input and separate integer shape vector retain one stable
symbol across the configured rank range. The generator reconstructs native
rank-specific views inside Fortran and assigns the native result through the
existing completion/capacity protocol. Optional scalar inputs are preserved.
Independent/coupled rank groups, offsets and optional runtime arrays remain
excluded for functions; the established subroutine protocols are unchanged.
Allocated numeric side outputs use `output_capacity`, with joint metadata and
capacity checks before result copies. `test_forward_rank_functions.py` compiles
both owned and allocated-result functions at every rank 1..15, checks malformed
and overflowing shapes, failure rollback, and strict C11/C++11/Python callers.

## Owned array results with numeric side outputs

`owned_array_output` can combine with `output_capacity` for reviewed allocated
numeric side arrays. Native status is checked first; all slot and numeric
capacities are checked together, and every native value is staged before any
owned slot or transactional input is replaced. Numeric output buffers remain
unreadable on error. Required-count metadata can report insufficient capacities.
Optional allocated numeric side outputs may instead be explicitly absent via
`omit_optional` with a reviewed reason. This omission does not apply to required
outputs or arbitrary ordinary output buffers. Separate entries can expose an
orientation-only path and a path with derivatives without forcing extra native
calculations on the former. `test_forward_owned_joint_outputs.py` checks mixed
capacity failures, missing native allocations, empty arrays, native error,
rollback and checked/optimized strict C11/C++11/Python clients.

## Required ASCII scalar-string inputs

A forwarding entry's `text_inputs` mapping reviews required native
`character(len=*), intent(in)` scalar strings:

```json
"text_inputs": {
  "name": {"encoding": "ascii", "minimum_length": 1,
           "maximum_length": 2147483647, "allocation_status": 8}
}
```

The native forwarding dummy becomes a rank-one C-character buffer. Configure its
extent in `shapes`, and configure the C policy's matching `text_inputs` rule with
`kind: "fb_text_c_char"` in place of `allocation_status`. The public C argument
is `const char *` with an explicit integer byte extent; no hidden character
length or descriptor crosses C. Exclude the NUL terminator. Byte values must be
printable ASCII (32..126); lengths and bytes are checked in both the C adapter
and forwarding bridge. The bridge allocates and decodes an invocation-local
native string, preserving spaces, then calls the unchanged provider.
Python accepts str/bytes/bytearray and encodes them without adding a terminator.
Optional/native fixed-length strings and Unicode are not part of this protocol;
existing enum policies remain available. No consumer-specific names are in the
implementation. `test_text_inputs.py` checks spaces, quotes, empty permitted
strings, bad lengths/encodings, native failures, rollback and strict checked/
optimized C11/C++11/Python clients.

## Owned results with allocated index or numeric arrays

`owned_result` may also combine with explicitly reviewed `output_capacity`
arrays. Native status and owned-result completion take precedence; every numeric
capacity must pass before the owned value or transactional inputs are replaced.
Numeric side buffers remain unreadable on error. Optional allocated side arrays
may instead be absent through `omit_optional` with a reviewed reason. Required
outputs cannot be omitted. This supports values both with and without index
arrays without allocating unnecessary results. `test_owned_result_capacities.py`
checks native/completion failure precedence, missing allocation, insufficient
capacity, omission and strict C11/C++11/Python calls in both profiles.

The same reviewed omission rule applies to optional allocated numeric output
arrays in ordinary `output_capacity` or `result_capacity` procedures. Each omitted
array needs an explicit `omit_optional` reason; required outputs and status cannot
be omitted. This preserves native `present`-dependent computation paths when
only selected side results are requested. The integer forwarding fixture checks
that an omitted optional allocation is actually absent in compiled C/Python calls
and that omitting a required allocation is rejected.
