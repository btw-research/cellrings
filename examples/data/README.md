# Silicon frame 2490

[2490.xyz](2490.xyz) is one unmodified structure from Louise A. M. Rosset, David A. Drabold and Volker L. Deringer, [*Research data for “Signatures of paracrystallinity in amorphous silicon from machine-learning-driven molecular dynamics”*](https://doi.org/10.5281/zenodo.14203730), Zenodo v1.0.0 (2025). The data are licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). [Associated paper](https://doi.org/10.1038/s41467-025-57406-4).

The only change is selection. We took lines 110,221 through 111,222 inclusive, counting from one, of `aSi-data-1.0.0/data/xyz/1000-atoms.xyz` in the [Zenodo archive](https://zenodo.org/records/14203730/files/aSi-data-1.0.0.zip). Both header lines and all 1,000 atom records are byte-for-byte copies. The source header has an extra double quote after the periodicity flags. The example reads the label and lattice directly.

Frame 2490 is the authors’ index in the full collection of 3,069 structures. It is entry 110, counting from zero, in the file of 1,000-atom structures. Atom numbers in the example also start at zero. The label is `1000_atoms/10^11/run_nvt_Si1000_2.130_1/npt-anneal_293K_10ps`.

| File | Bytes | SHA-256 |
|---|---:|---|
| [1000-atoms.xyz](https://github.com/lamrosset/aSi-data/blob/dcbc6ab107702742a41460a06e18014f3f376bb0/data/xyz/1000-atoms.xyz) | 72,544,861 | `ae52f05f2231d829be136e2dd44234502cb23fd940efaa496063656e3af95691` |
| [2490.xyz](2490.xyz) | 105,292 | `9209b869d5bd71a1e4e45585af465235402e276db6ec10a4e775d21a5c84f814` |

After installing CellRings, run `python examples/frame2490.py` from the project root. It checks the excerpt’s digest, builds the graph at a strict 2.85 Å cutoff and tests both walks in the figure. Add `--download` to compare the excerpt with the pinned GitHub file in memory, or supply `--xyz PATH` for a local copy of the full file. The Zenodo and GitHub copies have the same SHA-256.

The [experiment](../frame2490.py) uses CellRings for every count through fifteen bonds. The automatic repeat size comes from the [RingsStatisticsMatter 0.3.0 rule](https://github.com/MorrowChem/RingsStatisticsMatter/blob/v0.3.0/rings_statistics_matter/rings.py#L27-L76) with `maxlvl=16`. This calculation uses the formula alone. No external ring counter runs.

The [Lean input generator](../../formal/frame2490.py) computes the bonds separately using exact decimal values. The [test](../../tests/test_contacts.py) compares the full bond list, including all three image shifts, against the NumPy calculation.

## Where the bit fails

The extra calculation through 21 bonds concerns displacements. It uses the [internal walk search](../../src/cellrings/supercell.py) with a fixed work limit. The public ring counter still stops at 20.

At 21, the path beginning at atom 9 reaches the same label one cube along *x* and one cube back along *y*. The two changes cancel modulo two. The script checks that the resulting cycle has no shorter route between any pair of its vertices in the parity graph.

Four copies suffice at this limit. The script checks every forbidden displacement against the two bits `(x + z, y + z) mod 2`. Four are also necessary among translation quotients. The origin and its three positive axial neighbours must each have a different address because all six pairwise differences occur as displacements of returns through 21 bonds.
