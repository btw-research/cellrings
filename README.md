# CellRings

**CellRings is a Python and C++ library for counting rings of bonded atoms
in periodic simulations of materials.** Give it a list of bonds and the
box boundaries they cross. It returns a count for each ring size, or a
finite graph you can pass to an existing ring counter.

## Why this exists

Two samples of silicon can have the same number of neighbours around
each atom and still differ in how the atoms connect. One way to see the
difference is to count how many loops close after five bonds, six bonds,
and so on.

A periodic simulation stores one box of atoms, called a *cell*, and repeats
it in all directions. **Every copy uses the same atom numbers.** A path
can reach the same number in another cell and look like a closed loop.

**How often does that change the count?** We checked [689 silicon structures](https://zenodo.org/records/14203730)
with 1,000 atoms each. Through 12 bonds, counting with and without cell
addresses gave the same answer for every structure. Through 15 bonds,
ignoring cell addresses changed the counts in **675 of 689**. These [measurements](evidence/README.md)
use one collection and a 2.85 Å bond cutoff. [Check your own graph](docs/winding.md)
whenever you extend the search.

Follow fifteen bonds from atom 732 in [this silicon sample](examples/data/README.md) and
you can reach another 732, a whole box away. A counter that sees only the
numbers records a ring. The path actually ends **27.46 Å from its start**.

![Two walks from atom 732 via atom 166. The six-bond walk crosses a cell face twice and closes. The fifteen-bond walk reaches a different image of 732 along x.](docs/figures/paths.svg)

On this graph, **all 79 apparent fifteen-bond rings disappear** once you
track which cell each atom belongs to. The 1,916 shorter rings survive.

## What's inside

- A [C++17 counter](include/cellrings.hpp) with a [Python interface](src/cellrings/__init__.py)
  counts shortest-path rings. A ring qualifies if no pair of its atoms
  has a shorter route through the surrounding network.
- A [Python planner](src/cellrings/supercell.py) finds the fewest copies
  that prevent false returns for your bond limit and choice of repeat
  shape. Both the planner and counter support 3 to 20 bonds.
- The [silicon example](examples/frame2490.py) and [offline viewer](docs/atom732.html)
  let you inspect the 79 paths. A [Lean 4 proof](formal/README.md) checks
  the minimum number of copies for the encoded graph. [Separate tests](tests/test_frame_rings.py)
  check the ring counts.

[Which check fits my problem?](APPLICATIONS.md) · [Integration guide](AGENTS.md)

## How many copies does a ring counter need?

Suppose your counter accepts only pairs of atom numbers. You can keep
using it if you give enough copies of each atom distinct numbers.

CellRings finds every cell shift that could produce a false return
within your bond limit. It tries repeats in order of increasing size
until every such return lands on a different copy of the starting atom.

On this 1,000-atom graph through fifteen bonds, the
[automatic sizing formula from RingsStatisticsMatter 0.3.0](examples/data/README.md)
calls for 64 copies. **Two suffice, so the graph you hand to your counter
has 2,000 vertices instead of 64,000.** This compares graph sizes. The
example uses the formula alone and runs no timing comparison.

### Which two copies work?

Doubling along *x* catches the 29 paths that end one cell away along *x*. The other 50 cross *y* or
*z* and still look like rings.

Picture a three-dimensional chessboard. Give each cell one bit, 0 when
`x + y + z` is even and 1 when it is odd. Crossing any one face switches
the bit. That separates the endpoints of all 79 paths. The six-bond loop
in the figure switches twice and comes home.

Save [the viewer](docs/atom732.html) and open it locally. Try **Double x**,
then **Parity**. Pick any path and follow its cell address.

## Reproduce the silicon example

The [input](examples/data/README.md) is one unchanged frame of amorphous silicon from [Louise A. M. Rosset, David A. Drabold and Volker L. Deringer](https://doi.org/10.5281/zenodo.14203730), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The example joins atoms strictly closer than 2.85 Å. That gives 2,005 bonds among 1,000 sites numbered from zero.

From the repository root, use a fresh Python 3.10+ environment with development headers, CMake 3.18+ and a C++17 compiler. Installation builds the extension and installs NumPy. The example then runs offline.

```sh
python -m pip install .
python examples/frame2490.py
```

Check these two lines in the output.

```text
First false rings at 15 bonds    x 29    y 35    z 15
Copies    automatic 64    width 8    minimum 2
```

The first line groups [false returns by direction](docs/figures/windings.svg).
The second compares the automatic formula, a bound from the width of
the box, and the smallest repeat found from the actual bonds.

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
print(plan.with_kind("diagonal").index)  # Alternative size only, leaves plan unchanged
```

The exported pairs describe the two-copy graph. If your counter needs
independent repeats along each axis, set `plan = plan.with_kind("diagonal")`
**before** calling `plan.edges()`. On this frame that gives eight copies
and 8,000 vertices.

Pass all `plan.sites` vertices and `pairs` from the same plan to your
counter. Check its raw counts against `plan.index * net.histogram(15)`
in every bin. Divide by `plan.index` for counts per original cell. If you
only need the [histogram](APPLICATIONS.md#check-a-ring-histogram), the
direct count skips this export.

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
