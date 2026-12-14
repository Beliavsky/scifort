# Sparse graph C and Python interfaces

All 34 public procedures of `scifort_sparse_csgraph` now have generated
C/Python adapters. Three opaque record types retain square adjacency,
rectangular structure and rectangular weighted adjacency independently.

| Group | Entries | Scope |
| --- | ---: | --- |
| `graph_ownership` | 6 | Create and release the three native graph owners |
| `graph_core` | 14 | Construction, validity, components, traversal, trees, reordering, Laplacians and flow |
| `graph_paths` | 8 | Dijkstra, Bellman-Ford, Floyd-Warshall, Johnson, dispatch, Yen and predecessor utilities |
| `graph_bipartite` | 12 | Structural/weighted constructors, matching, rank and both full-matching names |
| `graph_fields` | 16 | Validated copied-field constructors and component getters |
| Total | 56 | Generated C/Python entry points |

The generator produces the forwarding bridges, C adapters, headers, shape
documentation and Python transport classes from reviewed configuration. It
also stages native subroutine record outputs, so sparse Laplacian and flow
results use the same success-only ownership rules as function results.
General sparse linear solvers remain a separate interface batch.

## Python example

Given an existing `Scifort` instance named `api`:

```python
import numpy as np

with api.sparse.graph.from_edges(3, [0, 1, 0], [1, 2, 2], [2., 1., 10.]) as graph:
    distance, parent = graph.dijkstra(0)
    np.testing.assert_allclose(distance, [0., 2., 3.])
    path = api.sparse.graph.path_from_predecessors(0, 2, parent)
    assert path.tolist() == [0, 1, 2]
    laplacian, diagonal = graph.laplacian(sparse=True)
    with laplacian:
        matrix = laplacian.to_scipy()

with api.sparse.graph.weighted_from_dense([[4., 1., 6.], [2., 5., 3.]]) as costs:
    rows, columns, total = costs.min_weight_full_bipartite_matching()
    assert total == 3.
```

`Graphs` is also usable directly with the five generated groups. Raw groups
remain available as `api.graph_core`, `api.graph_paths`, and so on. See the
[native graph guide](sparse_csgraph.md) for mathematical behavior, algorithms,
limits and intentional compatibility differences.

Python vertices, column indices, CSR offsets, component labels and matched
endpoints are zero-based. Missing predecessors or unmatched partners use `-1`.
C and native Fortran retain one-based indices and zero sentinels. The
`path_from_predecessors` convenience translates these conventions; it is a
SciFort extension. Selected-source path queries accept a scalar or vector of
indices; scalar selections return vectors, and empty selections return empty
row sets. Yen returns only the paths found, which may be fewer than requested.
Equal-cost path, traversal, matching and permutation ties need not match SciPy.

## Graph representations

Square and weighted rectangular graphs store binary64 weights; structural
bipartite graphs store only their pattern. Dense constructors interpret zero
as absence. Edge constructors and copied CSR fields preserve explicitly stored
zeros and parallel arcs. The square native dense expansion retains the last
stored arc at repeated coordinates. A SciPy CSR conversion preserves the stored
arcs; SciPy dense expansion may aggregate duplicates differently.

All getters return copies. `copy()` makes an independent owning record;
implicit copying and pickling are rejected. Close owners through a context
manager or `close()`. NumPy arrays and SciPy CSR objects returned from a graph
remain valid after its owner closes. Complex and masked weight arrays are
rejected rather than silently converted to real adjacency.

`from_scipy(a, kind="csr")` imports square adjacency. The `bipartite` and
`weighted` kinds import rectangular patterns or weighted data. Square graph
methods `bipartite()` and `weighted_bipartite()` retain all stored arcs in an
independent rectangular record. Structural owners provide
`maximum_bipartite_matching` and `structural_rank`; weighted owners provide both
native full-matching names, including maximum-weight selection.

Known result shapes are allocated directly for components, ordinary shortest
paths, Laplacians and matching. Unknown path counts use the native capacity
protocol, which can evaluate Yen twice but avoids allocating the requested
upper bound when only a few paths exist. Square dense expansion defaults to a
ten-million-element allocation limit, adjustable with `max_elements`.

## Integral flow and transactional outputs

Flow inputs are finite, nonnegative integral capacities represented exactly in
binary64, within the native per-arc range. The returned `flow_value` is signed
int64 and never passes through a floating-point transport. Tests include the
odd total `2**54-3`, obtained from two independent source-to-sink branches.
The owning flow graph stores the native antisymmetric net-flow matrix; each
stored entry must satisfy the native exact-representation bound.

Sparse Laplacian and flow calls use fresh trial records. Native errors,
completion-predicate failures and insufficient numeric output capacities leave
the old destination record intact. On success, the stable owning handle refers
to the new record. Array buffers and scalar side results should only be consumed
on success; required capacity metadata is meaningful for capacity failures.
Records passed to one call must be distinct where the headers require this.

The square graph constructors and validator reject a vertex count equal to the
largest default integer before forming `n+1` CSR offsets. This also protects
copied-field construction from integer overflow on malformed records.

## C and validation

Include `scifort_generated_graph_ownership.h` and the applicable group headers
under `include/`. Symbols use the `scifort_graph_` prefix. Opaque CSR, bipartite
and weighted handles have separate type/release identities. Never copy their
addresses as ownership or dereference their contents. Release each owner once;
destruction clears the owning slot. Nonempty array buffers must have the
documented column-major layout; all required pointers, including zero-capacity
array pointers and scalar output pointers, must be valid.

Native statuses are 0 for success, 1 for invalid/numerically unsupported input,
2 for a detected negative cycle, and 3 when no full matching exists. Transport
uses 8 for reviewed allocation failures and 9 for invalid handles, flags,
extents or insufficient capacities. A validity query successfully returns false
with status zero. Character choices use integer enums in C:

| Option | Mapping |
| --- | --- |
| Connection | `weak=0`, `strong=1` |
| Shortest-path method | `auto=0`, `FW=1`, `D=2`, `BF=3`, `J=4` |
| Matching partner direction | `row=0`, `column=1` |

The [integration tests](../bindings/python/tests/test_sparse_graph_c_api.py)
compare NumPy/SciPy references and independent flow/path certificates, exercise
the six native graph programs, and compile strict C11/C++11 clients. They cover
empty graphs/selections, negative cycles, explicit zero costs, large exact flow
totals, capacity probes, failed-owner preservation, lifetime and concurrent
independent calls. The assignment reference program performs 22,389 checks,
including 1,378 exhaustive cases.

The 55 native procedures, including private helpers, now describe their purpose
and constrained-array relationships and explicitly support recursive re-entry.
After normalizing recursion declarations and one redundant contained
`implicit none`, parsed numerical code is unchanged from the separately tested
offset-guard fix. Generated shape contracts are in
[core](graph_core_shapes.md), [paths](graph_paths_shapes.md),
[matching](graph_bipartite_shapes.md), [fields](graph_fields_shapes.md) and
[ownership](graph_ownership_shapes.md) pages.

From CMD, with the desired GNU toolchain selected:

```bat
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_sparse_graph_c_api -v
```

Local verification passed the published-package eleven-test command with GNU
Fortran 16.2.0 (MinGW-UCRT r3). Checked flags were `-O0 -g -fcheck=all
-fbacktrace -ftrapv -std=f2018 -fimplicit-none -Werror=implicit-interface`.
The ten-test focused suite also passed with GNU Fortran 17.0.0 20261129
(experimental) in checked mode and GNU Fortran 16.2.0 at `-O3`. The later guide
example and maximum-integer Yen request passed focused GNU 17 checks as well.
The affected development-library closure has 23 sources; the native assignment
reference additionally compiles `src/optimize/assignment.f90`.

The final generation check verified 3,323 artifacts with zero cache misses or
parser calls. Separate forwarding checks cover the ownership registry and all
four consumer bridges. All 724 pre-existing generated Python classes and every
pre-existing build-source hash are unchanged. Interface coverage now records
5,437 array adapters and 6,629 generated Python entries.
