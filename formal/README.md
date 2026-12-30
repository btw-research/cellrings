# Minimum repeat sizes on silicon frame 2490

[Frame.lean](CellRings/Frame.lean) gives lower and upper bounds for the **integer graph supplied to Lean**. The [generator](frame2490.py) constructs the graph from the [credited silicon frame](../examples/data/README.md). The six witness walks and the bounds on every edge suffice to establish the minima without assuming that a search found every short walk.

| Maximum walk length | Minimum addresses | Why |
|---|---:|---|
| Through 14 | 1 | Every return to the starting label has zero displacement. |
| 15 through 20 | 2 | A walk from 732 back to 732 shifts by one cell along $x$. The parity of $x+y+z$ separates every nonzero return. |
| 21 | 4 | Returns along the axes and their pairwise differences force distinct addresses at $0,e_x,e_y,e_z$. The two bits $(x+z,y+z)\bmod 2$ suffice. |

## Reproduce the instance

From this directory use Lean 4.19.0 with Lake and Python 3.10 or later. Both use only their standard libraries. The first command builds the six imported modules. The last command checks the specific silicon instance.

```sh
lake build
python frame2490.py > .lake/Frame2490.lean
lake env lean -s 32768 .lake/Frame2490.lean
```

The expected SHA-256 of the emitted UTF-8 file with LF endings is `c6d76e3778df2cfccb9f21667b7edda4afd5c825c84a3b911c8d929fa47d259d`. The final command should succeed and list only `propext`, `Classical.choice` and `Quot.sound` for `CellRings.Frame.Instance.result`.

## What the theorem says

[Addresses](CellRings/Addresses.lean) defines an address as a map from integer translations to a finite set. Whether two addresses agree must depend only on the difference of their translations. A map is safe through length $m$ if a walk of at most $m$ bonds returning to its original label and address always has zero displacement. The theorem proves that a safe map exists with the stated number of addresses, and every safe map needs at least that many.

[Winding](CellRings/Winding.lean) defines walks with integer shifts. [Supercell](CellRings/Supercell.lean) splits a walk into two shorter walks and proves that safe identification preserves shortest distances on minor arcs. [Height](CellRings/Height.lean) and [Span](CellRings/Span.lean) bound displacement by adding inequalities along a walk.

Each site carries thirteen integer heights. For an edge $u\to v$ with shift $s$ and projection $f$, the bond constructor checks $|p(v)-p(u)+A f(s)|\le D$ at scale $A=65{,}536$. On a $k$-bond return the heights cancel, leaving $A|f(w)|\le kD$ for the displacement $w$.

- At 14 bonds, the three axial bounds have $D=4{,}582$ and $14D<A$. All three coordinates vanish.
- At 20, the six face diagonals have $D=6{,}414$ and $20D<2A$. No two coordinates can both be nonzero. The remaining one has magnitude at most one, so an even sum forces it to vanish too.
- At 21, all coordinates still lie in $\{-1,0,1\}$ by the axial bounds. When their parities agree, the only nonzero possibility has three odd coordinates. Some body diagonal would then have magnitude three. The four body diagonals have $D=7{,}917$ and $21D<3A$.

Python checks the frame digest, converts the decimal coordinates to integers, builds the strict 2.85 Å contact list and proposes heights. Lean checks the 26,065 inequalities on 2,005 bonds and the six witness walks, including direction and shift. The file digest, conversion, completeness of the bond list, implementation of the ring counter and histogram values remain outside the theorem. [Compare both graph builders](../tests/test_contacts.py) and read the [counting argument](../docs/supercell.md) separately.
