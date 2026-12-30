# CellRings · Ring statistics in periodic materials

Start at atom 732. Follow fifteen bonds and you reach another atom numbered 732, **27.46 Å from where you started**.

![Both walks start at 732 and visit 166. The six-bond walk crosses a cell face twice and closes. The fifteen-bond walk reaches the next image of 732 along x.](docs/figures/paths.svg)

Save [the offline viewer](docs/atom732.html) and open it in a browser. Try **Double x**, then **Parity**. You can follow any of the 79 paths bond by bond.

A periodic simulation gives the same atom number to every copy of a site. In this sample of amorphous silicon, **all 79 apparent fifteen-membered rings end in the wrong cell**. One extra bit per atom distinguishes the endpoints of every one of them.

CellRings counts shortest-path rings directly in periodic networks. If your counter accepts only an ordinary graph, CellRings can also search for the smallest repeat that prevents false returns through a chosen length.

## Reproduce the silicon example

We use [frame 2490](examples/data/README.md) from [Louise A. M. Rosset, David A. Drabold and Volker L. Deringer](https://doi.org/10.5281/zenodo.14203730), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected one unchanged frame, joined atoms strictly closer than 2.85 Å and drew the paths above. The cube contains 1,000 sites and 2,005 bonds. Atom numbers start at zero.

From the repository root, use a fresh Python 3.10+ environment with Python headers, CMake 3.18+ and a C++17 compiler. Installation builds the extension and installs NumPy. The [example](examples/frame2490.py) runs offline once installed.

```sh
python -m pip install .
python examples/frame2490.py
```

A [shortest-path ring](https://doi.org/10.1103/PhysRevB.44.4925) is a simple cycle where no two vertices have a shorter route through the network than around the cycle. A bond costs one step. Count a ring once up to rotation, reversal and translation.

The script checks the frame digest and both walks, then compares four counts per original cell.

```text
Bonds           3   4   5   6   7   8   9  10  11  12  13  14  15
Labels only     4  42 471 699 486 160  45   9   0   0   0   0  79
Double x        4  42 471 699 486 160  45   9   0   0   0   0  50
Parity          4  42 471 699 486 160  45   9   0   0   0   0   0
Periodic        4  42 471 699 486 160  45   9   0   0   0   0   0
```

All four agree on 1,916 rings through fourteen bonds. At fifteen, [29 paths cross along x, 35 along y and 15 along z](docs/figures/windings.svg). Doubling along x separates the endpoints of the first 29. The other 50 still look closed. Each appears twice in the doubled graph, once from each starting copy.

## Which two copies work?

Colour the cells like a three-dimensional chessboard. In cell `(x, y, z)`, use copy 0 when `x + y + z` is even and copy 1 when it is odd. Crossing any one face changes the bit. The short walk from 732 changes colour twice. The long walk changes it once, between 754 and 191.

**The rule for choosing a repeat** is to separate every pair of images of the same site connected by a walk within the length limit. This also protects the shortest-path test. A shortcut across a fifteen-membered ring takes at most six bonds. Follow the shortcut and return along the shorter arc of at most seven bonds. A shortcut to the wrong image would give a wrong return in at most thirteen bonds. Here the first such return takes fifteen.

For this graph the checkerboard works through twenty bonds. Divide the finite graph’s counts by two. Each genuine ring has one copy of each colour. The [general argument](docs/supercell.md) covers unfiltered counts for translation sublattices and explains how the search can split a fifteen-step walk into seven and eight steps.

## Where one bit fails

At **21 bonds**, a walk from atom 9 ends at another image of 9 in cell `(1, −1, 0)`. Both ends have even parity. The example checks the bonds and rules out shortcuts in the parity graph.

Now consider the home cell and its three neighbours in the positive coordinate directions. All six pairwise differences occur as displacements of returns through 21. These four cells need distinct addresses. Two bits suffice, the parities of `x + z` and `y + z`.

The public histogram and repeat APIs stop at 20. At 21 the example checks displacements and one false ring. The [Lean proof](formal/README.md) establishes minimum address counts of **1 through 14, 2 from 15 to 20, and 4 at 21** on the encoded bond graph. Coordinate extraction and histogram values are separate computations.

## Check your own graph

Give each undirected bond once as `(source, target, dx, dy, dz)`. The last three integers locate the target’s cell relative to the source. The reverse step negates them. Two-column rows imply zero shift. Here a six-site wire continues into the next cell after site 5.

```python
from cellrings import Network

bonds = [(i, i + 1, 0, 0, 0) for i in range(5)]
bonds.append((5, 0, 1, 0, 0))
wire = Network(bonds)
print(wire.first_winding(7).length)  # 6
print(wire.histogram(7)[6])          # 0

plan = wire.supercell(7)
print(plan.index)                    # 2 copies
assert (plan.graph().histogram(7) == plan.index * wire.histogram(7)).all()
```

Use `plan.sites` and `plan.edges()` with an ordinary graph counter. Compare its raw histogram through the same limit with `plan.index * net.histogram(limit)`. For paths with full addresses use `net.paths(limit)`. [First winding](docs/winding.md) explains what changes when a program measures distances on atom numbers alone.

The result depends on the bonds, the chosen length and the ring definition. The minimum concerns a graph representation. Physical simulation size and the choice of bonding cutoff need separate justification. The direct search supports lengths 3–20, degree up to 15 and shifts from −32 to 32 on each axis. [Search limits](docs/supercell.md#limits-and-checks) can stop planning before it finds a repeat.

## C++ and reproducibility

The [C++17 header](include/cellrings.hpp) provides `cellrings::Network`, including `histogram`, `cycles` and `first_winding`. The repeat planner is [Python](src/cellrings/supercell.py). See the [build and check instructions](AGENTS.md) for CMake installation, a standalone consumer, Python tests and figure reconstruction.

Nick Oak · OpenAI Codex assisted with engineering, experiments, verification and writing. [Citation](CITATION.cff) · [Credits and terms](NOTICE.md)

The software is source-available under [PolyForm Noncommercial 1.0.0](LICENSE). Original exposition and figures are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [silicon data](examples/data/README.md) retain their own CC BY 4.0 attribution.

For [commercial software licensing](https://github.com/btw-research/cellrings/issues), post only a non-confidential request to connect.
