# Building and checking CellRings

Start at the repository root. The checkout includes the silicon frame, figures, viewer, proof generator and tests. Python distributions contain the package and its build inputs. Use the checkout to reproduce the example.

## Python

Use Python 3.10 or later with development headers, CMake 3.18 or later and a C++17 compiler. In a fresh virtual environment run

```sh
python -m pip install '.[test]'
python -m pytest -q tests
python examples/frame2490.py
python examples/frame2490.py --wire
```

The [frame test](tests/test_frame2490.py) checks every histogram bin through 15, the wrong returns at 15 and 21, and rejection of a damaged source file. The [contact test](tests/test_contacts.py) compares all signed bond shifts with the exact-decimal graph used by the Lean generator. The wire has one apparent six-ring and zero periodic six-rings. All checks above run locally after installation. See the [data record](examples/data/README.md) for optional comparison with the full deposit.

The [independent frame test](tests/test_frame_rings.py) uses the exact graph and Python’s standard library. It joins pairs of seven-bond paths across each possible opposite edge, checks every minor arc, then sums the image shifts. Expect 79 apparent fifteen-membered rings. Every one has a nonzero net shift. Run it separately with `python -m pytest -q tests/test_frame_rings.py`.

The [periodic tests](tests/test_periodic.py) trace images and check distances between all pairs on small cycles. The [winding tests](tests/test_winding.py) enumerate simple label cycles and the [repeat tests](tests/test_supercell.py) follow walks up to the full length. Keep these checks independent of the search being tested.

## C++17

The following builds the header tests, installs the CMake package into the build tree and compiles a [separate consumer](examples/cutoffs.cpp) against that installation. The commands assume a single-configuration generator such as Ninja or Unix Makefiles.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCELLRINGS_TEST=ON
cmake --build build
(cd build && ctest --output-on-failure)
cmake --install build --prefix "$PWD/build/prefix"
cmake -S examples -B build/consumer -DCMAKE_PREFIX_PATH="$PWD/build/prefix"
cmake --build build/consumer
(cd build/consumer && ctest --output-on-failure)
```

Expect two library tests and one consumer test to pass. In another CMake project use `find_package(cellrings CONFIG REQUIRED)` and link `cellrings::cellrings`. The [consumer project](examples/CMakeLists.txt) shows the complete setup.

## Figures and viewer

With the Python environment above, run both checks without Python optimization.

```sh
python docs/figures/render.py --check
python docs/atom732.py --check
```

The first command rebuilds the two SVGs in memory from the coordinates, including the 79 paths grouped as 29, 35 and 15. The second checks the input digests, reconstructs cell crossings and compares the generated HTML with the offline viewer. Omitting `--check` writes the corresponding files. Review changes to the source data and geometry before changing any pinned digest.

The viewer’s content security policy permits the specific inline script and stylesheet by hash. Edit the template in `docs/atom732.py` and regenerate the HTML to update these hashes. The offline controls need no network access. Reference links open external sites when clicked.

## Interpretation

Use one row per undirected bond. A translation names the target image relative to the source. Reverse traversal negates it. Keep distinct images in path comparisons. Preserve strict cutoff semantics and resource limits.

The C++ callbacks for `each`, `intervals` and `uncertain` borrow a cycle buffer. The first `n` entries are signed, one-based edge IDs and the rest are zero. Copy each cycle inside the callback if you need it later. A search can emit rows before reaching a limit. If it throws for any reason, discard every row from that call.

The [Lean instructions](formal/README.md) include the separate generated instance check. The library build alone covers only the general lemmas. Treat the 21-bond result as an address bound and a witness. The public ring counter stops at 20.

Keep the [frame and source record](examples/data/README.md) together. Preserve the [software, exposition and data terms](NOTICE.md) separately when redistributing material.
