# How few copies of a crystal can a ring counter use?

Take a line of four atoms. Put its next four atoms in the next box. In a computer file, the last atom in the first box points to the first atom again. The box number tells you the line continues. Erase it and the line becomes a square.

An existing program may accept only pairs of integers. Give it a finite graph big enough to prevent the mistake. For the line, two boxes turn the apparent square into an octagon. That works for a report through seven bonds. Ask for an eight-ring report and you'll need the third box.

```python
from cellrings import Network

wire = Network([(0,1,0,0,0), (1,2,0,0,0), (2,3,0,0,0), (3,0,1,0,0)])
assert wire.supercell(7).index == 2
assert wire.supercell(8).index == 3

square_grid = Network([(0,0,1,0,0), (0,0,0,1,0)])
box = square_grid.supercell(4)
assert box.index == 13
assert box.with_kind("diagonal").index == 25
assert box.with_kind("cube").index == 125
assert box.graph().histogram(4)[4] == 13
assert square_grid.histogram(4)[4] == 1
```

Export `box.sites` vertices and `box.edges()`. Each row is one undirected bond. Keep isolates. The original label is the exported vertex number modulo the number of input sites. For **isometric** rings through the requested limit, divide counts by `box.index`. Do this **before** deduplicating projected lists, which can have fewer distinct rows. Signed edge words recover the original row number in the same way. Use the sign for direction and reduce the absolute one-based index after subtracting one.

If you just need a histogram, `net.histogram(m)` already works in the infinite periodic graph. The export is for software with no image labels.

## How to decide

Let $W_m$ contain all **nonzero** integer translations of walks of at most $m$ edges returning to their starting atom label. A walk can revisit a label or even an image. A repeat lattice $H$ identifies two images when their difference belongs to $H$. Our criterion is

$$ W_m \cap H = \varnothing. $$

A simple example is a length-four wire. One traversal changes the box number by one. Two traversals change it by two. For $m=8$, testing only the first winding would permit two copies and invent a ring. The [first winding](winding.md) diagnoses the original labels. Here we need **all** relevant translations.

1. Any short periodic ring projects to a simple cycle. A repeated projected vertex would give a short subwalk ending at a different image identified by $H$.
2. Any short finite cycle lifts to a closed one. Its terminal displacement belongs to $H$, hence vanishes. A shortcut upstairs would project to a shorter walk.
3. A shortcut downstairs also works upstairs. Return along the original minor arc. The combined closed walk has fewer than $m$ edges and displacement in $H$, hence zero. Both paths reach exactly the same image.
4. The action of integer translations on any finite nonempty cycle upstairs is free. The distinct copies downstairs correspond to the cosets of $H$. Indeed a common projected cycle has a unique lift after choosing a starting image and direction. Thus every orbit contributes exactly the index.
5. Conversely choose a shortest violating walk. In the finite graph it has no internal return, since a return splits off two shorter walks and one must still violate. A shortcut would similarly yield a shorter violation. Lengths one and two mean a loop or multiple edges. In all other cases at the first bad length the projected graph has an extra isometric ring and has lost none. The [minor arc argument](winding.md) at equality uses a *strictly* shorter shortcut.

These statements assume a simple undirected periodic lift, translation-invariant edges, unit edge costs, undirected cycles modulo rotation and reversal, and all bonds included. They do not certify a physically realistic simulation box, real force cutoffs or an implementation of a different ring definition.

## Finding the translations

Split a walk into two parts of at most $\lfloor m/2\rfloor$ and $\lceil m/2\rceil$ steps. Reverse the second. The two partial walks now start at the same label and finish at the same label. Subtract their displacements. Conversely every such difference comes from a walk of the required length. Only the shortest distance to each **image** matters. At a fixed terminal label, all images in the smaller ball must get different residues. Their count gives an index lower bound.

Every nonzero walk includes a shifted bond. Mark one endpoint of every such bond. Rotate the walk to the earliest mark it touches. Search from that mark and remove it before searching later marks. This saves searches without losing any displacement.

We try the [Hermite normal forms](https://bsg.byu.edu/docs/papers/enum3.pdf) in increasing order of determinant. The basis vectors `(a,0,0), (b,d,0), (c,e,f)` are columns listed one by one, with positive diagonal, $0\le b,c<a$ and $0\le e<d$. Reduce $z$ first, then $y$, then $x$. The first passing index is minimal among **translation sublattices**, subject to `kind`. A diagonal choice repeats each axis independently. A cube choice repeats all three axes equally, even if the physical unit cell is skew.

## Limits and checks

`Network.supercell` accepts lengths 3–20 and periodic input. It is a Python planning algorithm. The default maximum index is 256, configurable to 4,096. The default work budget is 50 million input rows, inspected neighbor incidences and meeting pairs combined. The search budget is 20 million winding membership probes. Further ceilings are one million input rows, reached images per search and distinct unsigned windings each. The exported graph has the ordinary caps of four million sites and sixteen million rows. Budgets raise `RuntimeError`. Use `with_kind` to compare choices on the same search results. It accepts new index and probe budgets. Failure within a budget says nothing about larger cells.

[Formal statements](../formal/README.md) cover the walk split, the distance test and the minimum number of addresses for frame 2490. The counting argument above and the enumeration of bases are separate. The [Python tests](../tests/test_supercell.py) compare forbidden shifts against full walks on small graphs and use determinants to check membership.
