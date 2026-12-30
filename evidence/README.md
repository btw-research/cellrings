# When did ignoring cell addresses change a ring count?

We compared two counts for each of the 689 structures in the
[1,000-atom silicon file](../examples/data/README.md). We kept the bonds
fixed and changed how the counter treated the boundaries of the box.

| Longest ring considered | Structures with their first difference at this length | Structures with any difference so far |
|---|---:|---:|
| 12 bonds or fewer | 0 | 0 |
| 13 bonds | 3 | 3 |
| 14 bonds | 309 | 312 |
| 15 bonds | 363 | 675 |

## Check the counts

[silicon.csv](silicon.csv) gives one row per structure. `xyz_index` is
the zero-based position in `1000-atoms.xyz`. `frame` is the index in
the full collection. For each ring length from 3 to 15, compare the
`labels` and `periodic` columns. Count the row once at the first
length where they differ. Fourteen rows agree through 15 bonds.

For example, [frame 2490](../README.md#results-on-frame-2490) is row
`xyz_index = 110`. Both methods find 1,916 rings through 14 bonds.
At 15 bonds the labels alone give 79 rings and the periodic count gives
zero. This frame contributes one to the last row of the table.

## What we compared

- **Labels only.** We deliberately turned off the automatic cell repeats
  in [RingsStatisticsMatter 0.3.0](https://github.com/MorrowChem/RingsStatisticsMatter/blob/v0.3.0/rings_statistics_matter/rings.py#L27-L76)
  with `supercell=False` and `maxlvl=16`. Its default settings include
  a safeguard against this problem.
- **Periodic.** We counted with CellRings while retaining cell shifts.
  The counts also matched those obtained by giving the other counter
  a [safe repeat](../docs/supercell.md) for each structure.

Both comparisons used a 2.85 Å bond cutoff. The [included example](../README.md#reproduce-the-silicon-example)
reproduces the comparison on one frame using CellRings alone.

These are our calculations on related structures from one [dataset by
Rosset, Drabold and Deringer](https://zenodo.org/records/14203730).
The authors supplied the coordinates. The deliberate removal of cell
addresses was our control. The frequency depends on the network, bond
cutoff and maximum length. [Check your own input](../docs/winding.md)
before discarding cell shifts.
