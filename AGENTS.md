# Building and checking CellRings

A materials researcher may be deciding whether a change in ring counts
reflects a different atomic structure. A lost cell shift can produce the
same apparent change. Protect that comparison by keeping track of which
copy of each atom a path visits, even if the downstream tool has no
concept of a cell.

## Choose the result the caller needs

- **A histogram.** Use `net.histogram(m)` directly. Return counts per
  original cell, the bond rule, ring definition and maximum length `m`.
  The [689-frame comparison](evidence/README.md) shows why changing `m`
  requires a fresh check before you discard cell shifts.
- **A graph for an existing counter.** [Export a repeat](#integrate-a-graph-counter).
  Keep the caller’s shortest-path convention. Divide raw counts by the
  number of copies and compare every bin with the direct result.
- **An explanation for a suspicious ring.** Find the first return to the
  same label in another cell with `net.first_winding(m)`. Give the path
  and its displacement. Check the reported ring itself before attributing
  an observed difference to that return.

First confirm that the input retains cell shifts and both counters use
the same bonds and ring definition. If the shifts were stripped from a
periodic network, ask for the original bonds with shifts. Assuming zero
would silently change the question. A minimum repeat for an existing
graph says nothing about how large a sample a physical simulation needs.

[Choose a task](APPLICATIONS.md) and start in the repository root of a full checkout.

## Python

Use Python 3.10+ with development headers, CMake 3.18+ and a C++17 compiler. Run these commands in a POSIX shell from a fresh checkout.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install '.[test]'
python examples/frame2490.py --wire
python examples/frame2490.py
python -m pytest -q tests
```

Expect one apparent six-ring and zero periodic six-rings on the wire. On silicon expect 2,005 bonds and fifteen-ring counts of 79, 50, 0 and 0 per cell for labels only, double *x*, parity and periodic. All tests should pass. Leave Python optimization off so the assertions run.

Installation may fetch build tools, NumPy and pytest. It compiles the extension and installs into the active environment. Rerun the install after editing the header, binding or Python package. Tests use caches and temporary files. Both examples print results and run offline. Only `--download` fetches the full 69.2 MiB [source file](examples/data/README.md) into memory. Use `--xyz PATH` for a local copy of that full file. A wrong digest stops the run.

## Interpretation

- Pass `Network(bonds, sites=n)` one integer row `(i,j,dx,dy,dz)` per undirected bond. Site IDs start at zero. The target is in the source cell plus the shift. Reverse traversal negates it. Two columns imply zero shifts. Supply `sites` to retain trailing isolates. For empty input use `np.empty((0,5), dtype=np.int64)` with NumPy imported as `np`.
- Keep the default periodic space for distinct images. It allows a bond to a different image of the same site. Reject self-edges in the selected space, duplicate bonds including reversals, degree above 15, shifts outside −32…32 per axis, more than 4 million sites or 16 million bonds.
- Count a simple cycle only if every shorter arc is a shortest path in the full graph. Ties are allowed. Use unit edge costs and count once up to rotation, reversal and translation. `space="quotient"` measures distances on labels but still requires zero total shift. It needs simple label bonds. [Erasing shifts](docs/winding.md) also drops the closure test.
- `net.histogram(m)` returns `m+1` unsigned 64-bit counts indexed by length, including `m` (3–20, default 12). `net.analyze(m, cycles=True)` adds search statistics and rows of signed one-based input edge IDs padded to `m` with zeros. Negative means reverse traversal. `net.paths(m)` groups rows by length with shape `(count, length, 4)` and steps `(site,x,y,z)` starting in cell zero.
- `net.first_winding(m)` (1–20, default 20) finds the shortest nonzero return to a label. Read `.length`, `.counts` by shift up to reversal and `.witness` as signed edge IDs. No hit through the cap gives `None` for length in Python, 0 in C++. Length 1 or 2 warns of a loop or parallel bonds after folding.

## Integrate a graph counter

Replace the wire with a square grid. One site has a bond to its next image along each of two axes. There is one square per cell. Run this in the installed environment, even outside the checkout.

```sh
python - <<'PY'
from itertools import combinations
from cellrings import Network

def count_squares(sites, edges):
    neighbours = [set() for _ in range(sites)]
    for u, v in edges:
        neighbours[u].add(v)
        neighbours[v].add(u)
    twice = 0
    for u, v in combinations(range(sites), 2):
        if v in neighbours[u]:
            continue
        for x, y in combinations(neighbours[u] & neighbours[v], 2):
            if y not in neighbours[x]:
                twice += 1
    return twice // 2

net = Network([(0, 0, 1, 0, 0), (0, 0, 0, 1, 0)])
plan = net.supercell(4)
raw = count_squares(plan.sites, plan.edges())
assert raw == 13 == plan.index
assert raw == plan.index * int(net.histogram(4)[4])
assert plan.with_kind("diagonal").index == 25
assert plan.with_kind("cube").index == 125
print(raw, raw // plan.index)
PY
```

Expect `13 1`. Each square without a diagonal has two opposite pairs. The independent counter counts both and divides by two. For a failure check, call `net.supercell(4, index_limit=12)`. Expect `RuntimeError` and no plan.

For another project, pass the vertex count and the two-column integer array to its counter. Preserve isolates, use all bonds and match the inclusive cap. Compare each raw bin with `plan.index` times the corresponding periodic bin. Verify divisibility before normalizing. Project site IDs with `label % net.sites` only after counting. Replan when the graph or limit changes. `with_kind` reuses the forbidden shifts for the same input and cap.

## How the pieces fit

1. [Python](src/cellrings/__init__.py) copies and validates the rows. [pybind11](src/binding.cpp) passes them to the C++ network and releases the GIL during search. The public [C++17 header](include/cellrings.hpp) stays in `include/` for standalone consumers. It builds directed arcs in pairs and encodes each site and image in one key. The shift and length caps protect this encoding.
2. The C++ search fixes a least vertex and one orientation. It prunes candidate walks in the graph’s 2-core but keeps the full graph available for shortcuts. Breadth-first distances from a root must rise, optionally tie once, then fall around a ring. Check opposite vertices for strictly shorter paths. Cache eviction must preserve counts.
3. [First winding](docs/winding.md#counting-without-unrolling-boxes) searches from endpoints of shifted bonds. Conflicting arrivals at a midpoint or across a middle edge reveal a nonzero return. The [planner](src/cellrings/supercell.py) needs **all** such shifts through the cap. It joins two half walks, then tries translation lattices in increasing order of copy count. Reject a lattice if it identifies any forbidden shift with zero. [Why this preserves counts](docs/supercell.md#how-to-decide).
4. [Frame 2490](examples/frame2490.py) is both the runnable example and the comparison experiment. It checks the [unchanged frame](examples/data/README.md), builds cubic nearest-image contacts strictly below 2.85 Å, compares the four histograms through 15 and checks displacements at 21. Its use of internal `_translations` at 21 is specific to the witness. Keep application code on the public API.
5. [Integer heights](examples/small_cell.py) bound the shift across each bond. These bounds add along a walk, and the heights cancel on return. Verify the proposed heights with `verify`. A missing certificate is [inconclusive](tests/test_heights.py). The [Lean generator](formal/frame2490.py) builds its own graph and heights.

**Handle failures explicitly.** Python rejects malformed inputs with `TypeError` or `ValueError`. The native search also raises on exhausted limits. Defaults include 500 million visits, 1,048,576 entries per local search and one million stored cycles. The 64 MiB cache budget excludes the active rows, graph, frontier and outputs. The planner has [separate budgets](docs/supercell.md#limits-and-checks). A plan can fit while its export exceeds the network caps. Report the input size, cap, budgets and exception. Treat an interrupted count or minimum as unresolved.

## C++17

Use a single-configuration generator such as Ninja or Unix Makefiles. Keep [CMake](CMakeLists.txt) and the [Python build manifest](pyproject.toml) at the root. These commands write the build, installation and separate consumer under `build/`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCELLRINGS_TEST=ON
cmake --build build
(cd build && ctest --output-on-failure)
cmake --install build --prefix "$PWD/build/prefix"
cmake -S examples -B build/consumer -DCMAKE_PREFIX_PATH="$PWD/build/prefix"
cmake --build build/consumer
(cd build/consumer && ctest --output-on-failure)
```

Expect two library tests and one consumer test to pass. In the [downstream CMake project](examples/CMakeLists.txt), use `find_package(cellrings CONFIG REQUIRED)` and link `cellrings::cellrings`. Include `<cellrings.hpp>`, construct `cellrings::Network(sites, edges)` with five-field rows and pass a `cellrings::Options` object with `maximum` set to the desired length into `histogram`. C++ returns a fixed 21-bin array. Planning is Python-only.

- [`intervals`](examples/cutoffs.cpp) takes one finite activation rank per bond. A ring starts when its last bond appears and ends at the first strictly shorter route. Use the callback’s half-open interval `[birth, death)` with `forever` for no end. The returned totals cover all emitted rings across levels.
- [`uncertain`](tests/uncertain.cpp) takes one required flag per bond. An optional bond enters or leaves with all its translates. The result bounds each bin by rings present in every realization and rings possible in at least one. Possible rings may be mutually exclusive.
- `each`, `intervals` and `uncertain` lend the callback a zero-padded cycle buffer. Copy the first `n` signed edge IDs before returning. If search or callback throws, discard **all** rows from that call, including earlier ones.

## Verify a change

Keep checks independent of the implementation. [Periodic tests](tests/test_periodic.py) check all pairs on small cycles. [Winding tests](tests/test_winding.py) enumerate simple label cycles. [Repeat tests](tests/test_supercell.py) follow full walks. [C++ tests](tests/check.cpp) compare finite graphs and threshold sweeps with permutations and all-pairs distances.

For the silicon result, [compare signed contacts](tests/test_contacts.py) with the exact-decimal graph, then [join two seven-step paths across an edge](tests/test_frame_rings.py) without the native counter. Expect 29, 35 and 15 nonzero returns along the three axes. The [frame regression](tests/test_frame2490.py) also checks every bin and a damaged file.

### Figures and viewer

```sh
python docs/figures/render.py --check
python docs/atom732.py --check
```

These rebuild in memory and check both SVGs and the offline HTML. Omitting `--check` overwrites the corresponding files. Review changed geometry before updating any input digest. Edit the [viewer template](docs/atom732.py) and regenerate to update the inline script and stylesheet hashes. Only reference links leave the offline page.

### Proof

Use [Lean 4.19.0](formal/lean-toolchain) and Lake with the standard library. A toolchain manager may fetch Lean on first use. Run the following from the repository root.

```sh
(
  set -e
  cd formal
  lake build
  python frame2490.py > .lake/Frame2490.lean
  lake env lean -s 32768 .lake/Frame2490.lean
)
```

Lake writes under `formal/.lake/`. The build checks the library. The last two commands generate and check the silicon instance. Compare the generated file’s digest and the three expected axioms with the [proof record](formal/README.md). [Frame.lean](formal/CellRings/Frame.lean) proves minimum address counts on that encoded graph. Coordinate extraction and histogram values have separate tests.

## Distribution and credit

The Python source distribution includes the package and build inputs. Use the full checkout for examples, proof and tests. Check the wheel for `cellrings/LICENSE.pybind11` and preserve [all notices](NOTICE.md). [Cite Nick Oak](CITATION.cff) for CellRings and credit Rosset, Drabold and Deringer separately for the [silicon data](examples/data/README.md). Keep [software terms](LICENSE) separate from CC BY 4.0 text, figures and data. Use the [commercial licensing contact](NOTICE.md#software) for uses outside the software permissions.
