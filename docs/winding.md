# When does a cell look like a ring?

A strip of four atoms continues into the next box. Your input stores just one box, so atom 3 points back to a copy of atom 0. Throw away the box address and the strip becomes a square.

```python
from cellrings import Network

bonds = [(0,1,0,0,0), (1,2,0,0,0), (2,3,0,0,0), (3,0,1,0,0)]
net = Network(bonds)
w = net.first_winding()
assert w.length == 4 and w.counts == (((1,0,0), 1),)
assert w.plain_through == 3 and w.quotient_through == 5
assert net.histogram(4)[4] == 0
assert Network([e[:2] for e in bonds]).histogram(4)[4] == 1
```

Call this check **before** discarding cell addresses. An edge $(i,j,x,y,z)$ joins $i$ in any box to $j$ in the box offset by $(x,y,z)$. Traversal in reverse subtracts that vector. An address belongs to an image of an atom. A label identifies all its images.

`first_winding(maximum=20)` gives you the first length $g$ at which a closed walk of labels ends in a different box. The cap is an integer from 1 to 20. A missing length means no such walk through the cap. `w.witness` is one such walk as signed, one-based input edge IDs. `w.counts` groups **all** first cycles by net shift with the first nonzero coordinate made positive. We count an unoriented cycle once up to choice of starting point. `w.total` adds the counts. A one-edge loop or two different bonds between the same labels are possible. These give $g=1$ or $2$, outside the simple-label comparison below. In C++ use `Network::first_winding` and test `length == 0` for no hit.

## What the number guarantees

Consider a simple graph after folding. Count a ring if it is isometric, meaning no two of its vertices have a shorter route through the graph than around the ring. The full count treats translated copies of the same ring as one. Compare two shortcuts people take when coding this.

| Convention | Last guaranteed size | First possible mistake |
|---|---|---|
| Erase every address | $g-1$ | At $g$ exactly `w.total` extra rings |
| Require zero net shift but compute all distances on labels | $2\lfloor g/2\rfloor+1$ | At the next size, a genuine ring can be lost |

The second convention is `space="quotient"` in this package. The Python properties limit both guarantees to the requested cap. If no winding was found, both guarantee agreement through that cap. Do not use this rule to compare other definitions of a ring, or to certify a different set of bonds.

**Why it works.** Any two paths with the same endpoint labels and lengths summing to less than $g$ have the same shift. Follow one forward and the other backward. A difference would give a shorter winding.

1. A shortest winding is simple in labels. Splitting at a repeated label would give two shorter closed walks, at least one with nonzero shift. It is also isometric in labels. A shortcut shorter than the shorter of the two arcs splits the cycle into two shorter closed walks with shifts adding to the original.
2. A simple cycle upstairs of length below $2g$ projects to a simple label cycle. Repeating a label at distinct images would force both arcs between them to change the box, at a cost of at least $g$ each. Conversely, a simple label cycle with zero shift lifts to one cycle up to translation.
3. For size $n\le 2\lfloor g/2\rfloor+1$, let the minor arc have length $a\le\lfloor n/2\rfloor$. A proposed shortcut has length $b<a$. Then $a+b<g$, so a shortcut in labels has **exactly the shift needed** to work upstairs. Distances therefore give the same verdict on every neutral cycle in range.
4. At $g$ the only discrepancy in the plain count is precisely the nonzero cycles of step 1. Below $g$ there are none.

**Both bounds are sharp.** In each box put two disjoint paths of length $a=\lfloor g/2\rfloor+1$ between two terminals, sharing only the terminals. Add a path of length $b=g-a$ from the first terminal to the next box's second terminal. The inter-box paths are bridges upstairs. The polygon of length $2a$ survives. Folding the labels produces two windings of length $g$ and a shortcut of length $b<a$ across the polygon. [Executable examples](../tests/test_winding.py) run the construction for every $3\le g\le19$.

## Counting without unrolling boxes

Mark the lesser endpoint of every bond with nonzero shift. Every winding contains a marked label. Run breadth-first searches from the marks in increasing order, removing each mark after its search. This assigns a cycle to the first mark it contains. A shortest winding through that mark survives, including all its minor arcs as shortest paths.

At layers of depth $k$ with $2k<g$, all shortest paths to a label agree on displacement. Store just one displacement, a path count and one predecessor. An odd candidate of size $2k+1$ closes across an edge within layer $k$. Test the displacement and multiply the two prefix counts. An even candidate of size $2k+2$ has its midpoint in the next layer. For each midpoint with conflicting displacements, pair its incoming edges from layer $k$ with unequal arrivals. Again multiply the two counts. Take each unordered pair once. Each shortest winding has one such middle edge or vertex, and each choice counted at the global minimum is simple by step 1.

The search never needs $g$ in advance. In each remaining graph, stop before expanding the first conflicting layer. A horizontal edge may give a shorter answer. Keep the smallest length seen, replace longer totals, and prune lengths strictly larger than this bound. A search at a mark off the shortest cycles can detect a closed walk with a repeated tail. This is harmless. Its nonzero shift makes it an upper bound, and only global minima survive.

Memory is linear in the label graph plus the output. Work per mark is bounded by the arcs of the searched ball and the squared degrees of conflicting terminal vertices. A graph where most bonds cross the boundary can require many searches. CellRings limits degree to 15, absolute shift coordinates to 32 and the horizon to 20. It checks overflow and a configurable work budget (default 500 million visits to searched arcs and terminal pairs). The initial scan for marks is outside this budget.

The broader subject of nonzero walks on group-labelled graphs has a long history. See [Iwata and Yamaguchi](https://arxiv.org/abs/1906.04062) for a different, weighted path problem. Here the implementation exploits unit lengths and reversal symmetry to give multiplicities and a ring-count guarantee.
