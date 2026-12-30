# CellRings credits and terms

Nick Oak is the author of [CellRings](https://github.com/btw-research/cellrings). OpenAI Codex assisted with engineering, experiments, verification and writing.

## Software

Nick Oak’s original software is source-available under the [PolyForm Noncommercial License 1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0). The complete terms are in `LICENSE`. This covers C++ and Python code, build files, tests, examples, Lean sources and proof generator, viewer code, figure generators and code snippets in documents.

The license permits noncommercial purposes. It also permits use by any charitable organization, educational institution, public research organization, public safety or health organization, environmental protection organization or government institution regardless of the source of funding or obligations resulting from the funding.

The patent grant covers claims the licensor can license, or becomes able to license, that use of the software would infringe. The patent defense, distribution, notices and other license conditions apply. When distributing software, pass on the license text or its URL and any required notices.

For commercial software use outside those permissions, make a public, non-confidential request to connect through [CellRings issues](https://github.com/btw-research/cellrings/issues). Keep confidential details out of the issue.

## Text and figures

Nick Oak’s original exposition and figures, including those in the offline viewer, are licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). This permits sharing and adaptation, including commercial reuse. Credit Nick Oak and CellRings, link to the source and license, and indicate changes. Retain the data attribution below for figures based on the silicon frame. Embedded code follows the software terms.

## Silicon data

Louise A. M. Rosset, David A. Drabold and Volker L. Deringer, [Research data for “Signatures of paracrystallinity in amorphous silicon from machine-learning-driven molecular dynamics”](https://doi.org/10.5281/zenodo.14203730), Zenodo v1.0.0 (2025). [Study](https://doi.org/10.1038/s41467-025-57406-4) · [Source file](https://github.com/lamrosset/aSi-data/blob/dcbc6ab107702742a41460a06e18014f3f376bb0/data/xyz/1000-atoms.xyz).

The repository includes one unmodified excerpt at `examples/data/2490.xyz`, licensed by its authors under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected frame 2490, computed contacts, counts, shifts and witness walks, and projected paths for the figures and viewer. The proof generator derives a graph and integer heights from these coordinates. Credit the data authors, retain the source and license links and indicate changes. Extraction details and checksums are in `examples/data/README.md` in the repository.

The [689-frame comparison](evidence/README.md) reports our counts calculated
from the same source file. It includes no additional atomic coordinates.

## Prior work and dependencies

- D. S. Franzblau, [Computation of ring statistics for network models of solids](https://doi.org/10.1103/PhysRevB.44.4925), describes the shortest-path ring definition. [xtalforge](https://jigonzalez930209.github.io/xtalforge/algorithms/rings) also implements periodic traversal with image labels.
- The example calculates the automatic repeat size from the [RingsStatisticsMatter 0.3.0 rule](https://github.com/MorrowChem/RingsStatisticsMatter/blob/v0.3.0/rings_statistics_matter/rings.py#L27-L76). CellRings performs every ring count in the example.
- The repeat search uses [Hermite normal forms](https://bsg.byu.edu/docs/papers/enum3.pdf). [Iwata and Yamaguchi](https://arxiv.org/abs/1906.04062) discuss related shortest paths in group-labelled graphs.
- Python, NumPy, pytest, CMake, pybind11, scikit-build-core and Lean with its standard library are obtained separately. Their own terms govern them, including any upstream material incorporated by compilation.
- Wheels built through the Python build backend include the pybind11 copyright and license in `cellrings/LICENSE.pybind11`. Keep this notice with binary distributions.

Third-party rights and any licenses already granted for earlier copies remain in force.
