# CellRings

**Count shortest-path rings in periodic materials.** Supply the bonds and the cell shift on each bond. Get a histogram per cell or an ordinary graph for an existing counter. In one silicon sample, changing how two copies of the cell connect took the false fifteen-bond ring count from **50 to zero**.

## What's inside

- The [C++17 counter](include/cellrings.hpp) and [Python interface](src/cellrings/__init__.py) track each atom’s cell. The [Python planner](src/cellrings/supercell.py) searches for the fewest copies that work for your chosen repeat shape. Both counting and planning cover 3–20 bonds.
- The [silicon experiment](examples/frame2490.py) compares four counts on [one frame](examples/data/README.md). The [offline viewer](docs/atom732.html) traces all 79 apparent fifteen-bond rings.
- The [Lean 4 proof](formal/README.md) establishes how many distinct cell addresses this bond graph needs. [Separate checks](tests/test_frame_rings.py) count the fifteen-bond rings.

[Which check fits my problem?](APPLICATIONS.md) · [Integration guide](AGENTS.md)

## Why this exists

Start at atom 732. Follow fifteen bonds and you reach another atom numbered 732, **27.46 Å from where you started**. In this sample of amorphous silicon, all 79 apparent fifteen-bond rings end in the wrong cell. Doubling the cell along *x* leaves 50 false rings per cell. **Changing how the same two copies connect removes all 79.**

![Two walks from atom 732 via atom 166. The six-bond walk crosses a cell face twice and closes. The fifteen-bond walk reaches a different image of 732 along x.](docs/figures/paths.svg)

## Which two copies work?

Picture the cells as a three-dimensional chessboard. Label a cell 0 when `x + y + z` is even and 1 when it is odd. Crossing any one face switches the label. The short walk from 732 switches twice. The long walk switches once, between atoms 754 and 191.

Save [the viewer](docs/atom732.html) and open it locally. Try **Double x**, then **Parity**. Pick any path and follow the changes in its cell address.

## Reproduce the silicon example

The [input](examples/data/README.md) is one unchanged frame of amorphous silicon from [Louise A. M. Rosset, David A. Drabold and Volker L. Deringer](https://doi.org/10.5281/zenodo.14203730), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The example joins atoms strictly closer than 2.85 Å. That gives 2,005 bonds among 1,000 sites numbered from zero.

From the repository root, use a fresh Python 3.10+ environment with development headers, CMake 3.18+ and a C++17 compiler. Installation builds the extension and installs NumPy. The example then runs offline.

```sh
python -m pip install .
python examples/frame2490.py
```

Look for `First false rings at 15 bonds    x 29    y 35    z 15`. The [79 paths end one cell away along three axes](docs/figures/windings.svg). Doubling along *x* catches the first 29.

## Check your own graph

Use one integer row `(source, target, dx, dy, dz)` per undirected bond. The shift locates the target’s cell relative to the source. Traversing the bond backwards negates the shift. Two-column input sets every shift to zero.

Here’s how to [keep a counter that takes integer pairs](APPLICATIONS.md#keep-an-existing-graph-counter). Run this from the repository root. For your own input, skip the frame import and build `net = Network(bonds, sites=n)` from your rows and site count.

```python
from cellrings import Network
from examples.frame2490 import EXCERPT, contacts, frame

positions, side = frame(EXCERPT.read_bytes())
net = Network(contacts(positions, side), sites=len(positions))
print(net.histogram(15)[15])             # 0 genuine fifteen-bond rings

plan = net.supercell(15)
print(plan.index, plan.sites)            # 2 copies, 2000 vertices
pairs = plan.edges()                     # 4010 undirected pairs
print(plan.with_kind("diagonal").index)  # 8 copies if axes repeat independently
```

Pass all `plan.sites` vertices and `pairs` to your counter. Check its raw counts against `plan.index * net.histogram(15)` in every bin. Divide by `plan.index` for counts per original cell. If you only need the [histogram](APPLICATIONS.md#check-a-ring-histogram), the direct count skips this export.

## Results on frame 2490

The script checks the frame digest and the two walks, then uses CellRings for all four counts. These are exact counts per original cell for this graph and cutoff.

```text
Bonds           3   4   5   6   7   8   9  10  11  12  13  14  15
Labels only     4  42 471 699 486 160  45   9   0   0   0   0  79
Double x        4  42 471 699 486 160  45   9   0   0   0   0  50
Parity          4  42 471 699 486 160  45   9   0   0   0   0   0
Periodic        4  42 471 699 486 160  45   9   0   0   0   0   0
```

All four agree on 1,916 rings through fourteen bonds. At fifteen the graph doubled along *x* has 100 false rings, 50 from each starting copy. The parity graph agrees with the direct periodic count in every bin. The [independent check](tests/test_frame_rings.py) reconstructs the 79 paths from exact decimal contacts and finds a nonzero shift on every path.

## Why this preserves rings

A [shortest-path ring](https://doi.org/10.1103/PhysRevB.44.4925) is a simple cycle where no two vertices have a shorter route through the network than around the cycle. Every bond costs one step. Count a ring once up to rotation, reversal and translation.

A safe repeat separates every pair of different images of the same site connected by a walk within the limit. That protects the shortcut test too. On a fifteen-bond ring, a shortcut takes at most six steps. Returning along the shorter arc takes at most seven. A shortcut to the wrong image would give a false return within thirteen steps. Here the first such return takes fifteen.

The [counting argument](docs/supercell.md#how-to-decide) explains why each genuine ring appears once per copy. The [Lean proof](formal/README.md) checks the minimum number of cell addresses when equality of addresses depends only on their relative shift. On the encoded silicon graph, one address suffices through 14 bonds and two are necessary and sufficient from 15 through 20. The coordinate conversion, histogram and planner implementation are outside the theorem.

## Where one bit fails

[Check again when extending a scan](APPLICATIONS.md#set-the-length-cutoff). At **21 bonds** a walk from atom 9 ends at another image of 9 in cell `(1, −1, 0)`. Both ends have even parity. The example checks the walk and rules out shortcuts in the parity graph.

The home cell and its three positive axial neighbours now need four distinct addresses. All six pairwise differences occur as return shifts. The [proof](formal/CellRings/Frame.lean) shows that two bits suffice. Store the parities of `x + z` and `y + z`. The public histogram and repeat planner stop at 20.

The direct search accepts degree up to 15 and shifts from −32 to 32 on each axis. [Search limits](docs/supercell.md#limits-and-checks) can leave the minimum unresolved. Bond selection and the simulation size needed for a material property require separate evidence.

## C++ and reproducibility

[Run the checks and integrate CellRings](AGENTS.md). Try a square grid, compare the exported graph with the periodic count, [sweep bond thresholds](examples/cutoffs.cpp), [check uncertain bonds](tests/uncertain.cpp) in C++ or replay the proof. The [frame record](examples/data/README.md) gives the raw data source, checksums and extraction steps.

## Credits and licensing

Nick Oak · OpenAI Codex assisted with engineering, experiments, verification and writing. [Citation](CITATION.cff) · [Credits, prior work and terms](NOTICE.md)

The software is source-available under [PolyForm Noncommercial 1.0.0](LICENSE). Original exposition and figures are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [silicon data](examples/data/README.md) retain their own CC BY 4.0 attribution.

For [commercial software licensing](https://github.com/btw-research/cellrings/issues), post only a non-confidential request to connect.
