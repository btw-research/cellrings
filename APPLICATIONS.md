# Where to use CellRings

## Check a ring histogram

**Could periodic boundaries be creating extra rings?** Give the [direct counter](README.md#check-your-own-graph) one row per bond with the target atom’s cell shift. Compare `net.histogram(m)` with your counts per cell through length `m`. Keep the same bonds and [shortest-path definition](README.md#why-this-preserves-rings).

Before discarding the shifts, run [`net.first_winding(m)`](docs/winding.md). On a simple graph of atom labels, the first nonzero return marks the first length where erasing shifts adds rings. In [one silicon frame](README.md#results-on-frame-2490), the discrepancy starts at 15. A [separate enumeration](tests/test_frame_rings.py) finds that all 79 apparent rings of this length end at another copy of the starting atom.

If you have only atom pairs, recover the shifts first. The histogram cannot tell you whether your chemical cutoff was appropriate.

## Keep an existing graph counter

**My program accepts pairs of integers. How many copies do I need?** Give CellRings the bonds **with their cell shifts**. Two-column input silently sets every shift to zero. Export the pairs only after planning the repeat.

Choose the maximum length and the repeat shapes your program supports. Use [`net.supercell(m)`](docs/supercell.md) for any translation repeat, `kind="diagonal"` for independent axis repeats or `kind="cube"` for equal repeats on all three axes.

On the [one-site square grid](tests/test_supercell.py), counting through four bonds takes 13, 25 or 125 copies respectively. Send [`plan.sites` and `plan.edges()`](AGENTS.md#integrate-a-graph-counter) to your program. Divide its unfiltered shortest-path ring counts by `plan.index` before removing any duplicates in the original labels.

A [search limit](docs/supercell.md#limits-and-checks) leaves the minimum unresolved. The guarantee assumes every bond costs one step and your program uses the same ring definition.

## Set the length cutoff

**Can I reuse yesterday’s repeat after extending a scan?** Rerun the planner on the same bonds at the new maximum. On a [four-site wire](docs/supercell.md), two copies work through seven bonds. At eight the repeated wire looks like an octagon. It now takes three copies.

On the [encoded silicon graph](formal/README.md), two addresses suffice for lengths 15 through 20. [At 21](README.md#where-one-bit-fails) the minimum rises to four. The example checks displacements and a false ring at 21. The public histogram and planner stop at 20.

These bounds concern how to represent a graph. Choosing the physical size of a simulation needs a separate convergence study.

[Build, integrate and verify](AGENTS.md) · [Credit and reuse](NOTICE.md)
