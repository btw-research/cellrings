"""Reproduce the silicon example, including the first failure of the parity bit.

From the repository root after installing CellRings, run
    python examples/frame2490.py
This uses the bundled frame. To check it against the full deposit use
--download or --xyz PATH. See examples/data/README.md for attribution.

CellRings counts four graphs through 15. The automatic repeat size is
calculated from the RingsStatisticsMatter 0.3.0 rule, without calling it.
At 21 the script checks displacements and a witness in the parity graph.
"""

import argparse
import hashlib
import io
import math
import re
from itertools import combinations, islice, pairwise
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from cellrings import Network
from cellrings.supercell import _translations

if __package__:
    from . import small_cell
else:
    import small_cell

# See data/README.md for the frame index, source file and extraction.
URL = (
    "https://raw.githubusercontent.com/lamrosset/aSi-data/"
    "dcbc6ab107702742a41460a06e18014f3f376bb0/data/xyz/1000-atoms.xyz"
)
SHA256 = "ae52f05f2231d829be136e2dd44234502cb23fd940efaa496063656e3af95691"
SIZE = 72_544_861
EXCERPT = Path(__file__).resolve().parent / "data" / "2490.xyz"
EXCERPT_SHA256 = "9209b869d5bd71a1e4e45585af465235402e276db6ec10a4e775d21a5c84f814"
PERIODIC_3_TO_15 = [4, 42, 471, 699, 486, 160, 45, 9, 0, 0, 0, 0, 0]
CUTOFF = 2.85  # angstrom
SIX = (732, 166, 259, 187, 139, 216, 732)
FIFTEEN = (732, 166, 978, 871, 994, 204, 75, 754, 191, 589, 468, 21, 524, 362, 216, 732)
TWENTY_ONE = (
    9,
    30,
    773,
    818,
    766,
    517,
    297,
    863,
    150,
    819,
    233,
    35,
    768,
    701,
    973,
    805,
    411,
    501,
    391,
    336,
    415,
    9,
)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def from_deposit(stream):
    data = stream.read(SIZE + 1)
    check(
        hashlib.sha256(data).hexdigest() == SHA256, "Wrong SHA-256 for 1000-atoms.xyz"
    )
    # Frame 2490 is entry 110 (zero-based) in this series of 1,000-site structures.
    return b"".join(islice(io.BytesIO(data), 110 * 1002, 111 * 1002))


def frame(data):
    check(
        hashlib.sha256(data).hexdigest() == EXCERPT_SHA256, "Wrong SHA-256 for 2490.xyz"
    )
    rows = io.BytesIO(data)
    check(int(next(rows)) == 1000, "Unexpected number of sites")
    header = next(rows).decode()
    check(
        "label=1000_atoms/10^11/run_nvt_Si1000_2.130_1/npt-anneal_293K_10ps " in header,
        "Wrong structure",
    )
    cell = np.fromstring(re.search('Lattice="(.*?)"', header)[1], sep=" ").reshape(3, 3)
    side = float(cell[0, 0])
    check(
        np.array_equal(cell, side * np.eye(3)) and side > 2 * CUTOFF, "Expected a cube"
    )
    return np.array([row.split()[1:4] for row in rows], float), side


def contacts(pos, side):
    # The strict cutoff is below half the side. At most one image per pair.
    i, j = np.triu_indices(len(pos), k=1)
    delta = pos[j] - pos[i]
    shifts = -np.rint(delta / side).astype(np.int64)
    distances = np.linalg.norm(delta + shifts * side, axis=1)
    return np.column_stack((i, j, shifts))[distances < CUTOFF]


def face_certificate(pos, side, bonds):
    # A two-bond displacement is a difference of outgoing vectors at the middle
    # atom. Summing all cyclic pairs counts each bond twice. Test x±y, x±z, y±z.
    forms = np.array(
        [[1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1], [0, 1, 1], [0, 1, -1]]
    )
    i, j = bonds[:, :2].T
    values = ((pos[j] - pos[i]) / side + bonds[:, 2:]) @ forms.T
    hi = np.full((len(pos), 6), -np.inf)
    lo = -hi
    for sites, outgoing in ((i, values), (j, -values)):
        np.maximum.at(hi, sites, outgoing)
        np.minimum.at(lo, sites, outgoing)
    half_range = (hi - lo).max() / 2
    check(23 * half_range < 3, "Two-step bound inconclusive")

    # Centre each outgoing interval. Floats suggest the heights, but only
    # integer bond shifts and heights enter the certificate verification.
    centre = (hi + lo) / 2
    projected = (pos / side) @ forms.T
    h = np.floor(23 * (projected + centre / 2)).astype(np.int64)
    residuals = h[j] - h[i] + 23 * (bonds[:, 2:] @ forms.T)
    radius = int(np.abs(residuals).max())
    check(radius <= 3 and 15 * radius < 2 * 23, "Bad face certificate")
    print(f"Independent two-step bound    {15 * half_range:.12f} < 2")
    print(
        f"Face directions    {residuals.size} integer checks    15 × {radius} < 2 × 23"
    )


def witness(bonds, path, expected, parity=False):
    """Check every bond and every pair distance in the indicated finite graph."""
    adj = [{} for _ in range(int(bonds[:, :2].max()) + 1)]
    for i, j, x, y, z in bonds.tolist():
        adj[i][j] = (x, y, z)
        adj[j][i] = (-x, -y, -z)
    total = np.zeros(3, dtype=int)
    cycle = []
    for i, j in pairwise(path):
        cycle.append((i, int(total.sum()) % 2 if parity else 0))
        total += adj[i][j]
    check(tuple(total) == expected and path[0] == path[-1], "Wrong endpoint")
    check(not parity or total.sum() % 2 == 0, "Path changes parity")
    n = len(cycle)
    check(len(set(cycle)) == n, "Repeated vertex")
    for start, vertex in enumerate(cycle):
        seen = layer = {vertex}
        for depth in range(1, n // 2 + 1):
            layer = {
                (v, (bit + sum(s)) % 2 if parity else 0)
                for u, bit in layer
                for v, s in adj[u].items()
            } - seen
            check(cycle[(start + depth) % n] in layer, "Shortcut in the finite graph")
            seen = seen | layer
    print(f"{n:2} bonds    atom {path[0]} ends at atom {path[-1]} in cell {expected}")


def boundary(net):
    # This is a displacement study only. The public ring API stops at 20.
    plan = net.supercell(20)
    check(
        plan.index == 2 and all((x + y + z) % 2 for x, y, z in plan.windings),
        "Parity fails at 20",
    )
    windings, _, _ = _translations(net, 21, work_limit=2_000_000)
    # Four distinct residues are necessary. Every pairwise difference is forbidden.
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for p, q in combinations(points, 2):
        diff = tuple(x - y for x, y in zip(p, q))
        check(max(diff, tuple(-x for x in diff)) in windings, "Missing difference")
    # The two bits below separate all forbidden shifts from zero.
    check(all((x + z) % 2 or (y + z) % 2 for x, y, z in windings), "Four copies fail")
    witness(net.bonds, TWENTY_ONE, (1, -1, 0), parity=True)
    print("Minimum copies by maximum ring size")
    print("  through 14       1")
    print("  15 to 20         2    (x + y + z) mod 2")
    print("  21               4    (x + z, y + z) mod 2")
    print("At 21 we check displacements and one false ring. No 21-bond histogram.")
    print("Forbidden shifts through 21, up to reversal")
    print(*windings)


def silicon(data):
    pos, side = frame(data)
    bonds = contacts(pos, side)
    n = len(pos)
    check(len(bonds) == 2005, "Unexpected contact count")
    print(
        f"Frame 2490    {n} Si atoms    {len(bonds)} bonds < {CUTOFF} Å    side {side:.8f} Å"
    )
    witness(bonds, SIX, (0, 0, 0))
    witness(bonds, FIFTEEN, (1, 0, 0))

    net = Network(bonds, sites=n)
    first = net.first_winding(15)
    counts = dict(first.counts)
    check(
        first.length == 15 and counts == {(1, 0, 0): 29, (0, 1, 0): 35, (0, 0, 1): 15},
        "Unexpected windings",
    )
    x_count, y_count, z_count = counts[1, 0, 0], counts[0, 1, 0], counts[0, 0, 1]
    print(
        f"First false rings at {first.length} bonds    x {x_count}    y {y_count}    z {z_count}"
    )
    auto = math.ceil(2 * 16 * CUTOFF / side) ** 3
    width = (1 + math.floor(15 * CUTOFF / side)) ** 3
    plan = net.supercell(15)
    check(
        plan.index == 2 and plan.basis == ((2, 0, 0), (1, 1, 0), (1, 0, 1)),
        "Unexpected minimum",
    )
    check(set(plan.windings) == set(counts), "Unexpected displacements at 15")
    print(f"Copies    automatic {auto}    width {width}    minimum {plan.index}")

    # Two ordinary copies along x distinguish only x-windings.
    i, j, x = bonds[:, :3].T
    doubled = np.vstack(
        [np.column_stack((i + n * k, j + n * ((k + x) % 2))) for k in (0, 1)]
    )
    plain = Network(bonds[:, :2]).histogram(15)
    along_x = Network(doubled).histogram(15)
    parity = plan.graph().histogram(15)
    direct = net.histogram(15)
    check(direct[3:].tolist() == PERIODIC_3_TO_15, "Unexpected periodic histogram")
    check(np.array_equal(parity, 2 * direct), "Parity disagrees with periodic count")
    check(np.array_equal(plain[:15], direct[:15]) and plain[15] == 79, "One-copy count")
    check(
        np.array_equal(along_x[:15], parity[:15]) and along_x[15] == 100,
        "x-double count",
    )
    print("\nShortest-path rings per original cell")
    for name, row in [
        ("Bonds", range(16)),
        ("Labels only", plain),
        ("Double x", along_x // 2),
        ("Parity", parity // 2),
        ("Periodic", direct),
    ]:
        print(f"{name:12}", "".join(f"{int(v):4}" for v in row[3:]))
    h, passes = small_cell.certificate(n, bonds, 15, parity=True)
    check(small_cell.verify(n, bonds, 15, h, parity=True), "Bad parity certificate")
    print(f"\nParity through 15    body diagonals verified after {passes} passes")
    face_certificate(pos, side, bonds)
    print()
    boundary(net)


def wire():
    # Six equally spaced sites in an infinite wire. Only the last edge changes cells.
    bonds = [(i, (i + 1) % 6, int(i == 5), 0, 0) for i in range(6)]
    net = Network(bonds)
    plan = net.supercell(7)
    plain = Network(net.bonds[:, :2]).histogram(7)
    check(plain[6] == 1 and plan.index == 2, "Expected one false six-ring")
    check(
        not net.histogram(7).any() and not plan.graph().histogram(7).any(),
        "Wire has rings",
    )
    print("Six sites on an infinite wire. Site 5 bonds to site 0 in the next cell.")
    print("Six-rings per cell    labels only 1    parity 0    periodic 0")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    source = parser.add_mutually_exclusive_group()
    source.add_argument(
        "--download",
        action="store_true",
        help="verify against the pinned XYZ deposit (69.2 MiB) in memory",
    )
    source.add_argument(
        "--xyz", type=Path, help="read a local copy of the full 1000-atoms.xyz"
    )
    source.add_argument(
        "--wire", action="store_true", help="run the six-site example offline"
    )
    args = parser.parse_args()
    try:
        if args.wire:
            wire()
            return
        data = EXCERPT.read_bytes()
        if args.download or args.xyz:
            source = urlopen(URL, timeout=120) if args.download else args.xyz.open("rb")
            with source:
                check(
                    data == from_deposit(source), "Bundled frame differs from deposit"
                )
        silicon(data)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog} failed. {error}\n")


if __name__ == "__main__":
    main()
