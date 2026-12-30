"""Emit the optional Lean instance for frame 2490, without external packages.

Run in formal/ after lake build.
    python frame2490.py > .lake/Frame2490.lean
    lake env lean -s 32768 .lake/Frame2490.lean

The input is the attributed excerpt in examples/data. Its conversion to a
finite list is external to Lean. Use exact decimal arithmetic throughout.
"""

import argparse
import hashlib
import re
from fractions import Fraction
from itertools import combinations
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "examples" / "data" / "2490.xyz"
SHA = "9209b869d5bd71a1e4e45585af465235402e276db6ec10a4e775d21a5c84f814"
UNIT = 10**15
CUTOFF = 285 * UNIT // 100
SCALE = 65536


def integer(value):
    number = Fraction(value) * UNIT
    if number.denominator != 1:
        raise ValueError("Inexact conversion")
    return int(number)


def graph(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Expected the unmodified frame 2490")
    count, header, *lines = data.decode().splitlines()
    lattice = list(map(integer, re.search(r'Lattice="([^"]+)"', header)[1].split()))
    side = lattice[0]
    if lattice != [side, 0, 0, 0, side, 0, 0, 0, side] or side <= 2 * CUTOFF:
        raise ValueError("Expected a large cubic cell")
    positions = [tuple(map(integer, row.split()[1:4])) for row in lines]
    if len(positions) != int(count) or int(count) != 1000:
        raise ValueError("Expected 1000 atoms")
    rows = {}
    for i, j in combinations(range(len(positions)), 2):
        dx = [b - a for a, b in zip(positions[i], positions[j])]
        s = tuple(-((d + side // 2) // side) for d in dx)
        if sum((d + side * t) ** 2 for d, t in zip(dx, s)) < CUTOFF**2:
            rows[i, j] = s
    if len(rows) != 2005:
        raise ValueError("Expected 2005 bonds")
    return side, positions, rows


def forms(x, y, z):
    return (
        x,
        y,
        z,
        x + y + z,
        x + y - z,
        x - y + z,
        x - y - z,
        x + y,
        x - y,
        x + z,
        x - z,
        y + z,
        y - z,
    )


def heights(side, positions, rows):
    """64 simultaneous integer updates in each of the thirteen directions."""
    projected = [forms(*v) for v in positions]
    shifts = {edge: forms(*s) for edge, s in rows.items()}
    potentials = []
    for k in range(13):
        h = [v[k] * SCALE // side for v in projected]
        edges = [(i, j, w[k] * SCALE) for (i, j), w in shifts.items()]
        for _ in range(64):
            hi = [-(10**9)] * len(h)
            lo = [10**9] * len(h)
            for i, j, a in edges:
                d = h[j] - h[i] + a
                hi[i], lo[i] = max(hi[i], d), min(lo[i], d)
                hi[j], lo[j] = max(hi[j], -d), min(lo[j], -d)
            h = [p + (upper + lower) // 4 for p, upper, lower in zip(h, hi, lo)]
        potentials.append(h)
    return list(zip(*potentials))


# The first path and the first difference are the two failure witnesses
# in examples/frame2490.py. The other paths only supply lower bounds
# and need not be shortest. Reverse edges use the negative shift.
# fmt: off
PATHS = {
    "ex": [732, 166, 978, 871, 994, 204, 75, 754, 191, 589, 468, 21, 524, 362, 216, 732],
    "ey": [0, 112, 930, 403, 621, 547, 898, 61, 462, 56, 804, 323, 488, 755, 754, 75, 603, 0],
    "ez": [0, 217, 165, 964, 359, 181, 725, 301, 991, 99, 667, 276, 172, 83, 337, 112, 0],
    "(ex + -ey)": [
        9, 30, 773, 818, 766, 517, 297, 863, 150, 819, 233, 35, 768, 701,
        973, 805, 411, 501, 391, 336, 415, 9,
    ],
    "(ex + -ez)": [
        59, 745, 798, 397, 796, 318, 439, 79, 389, 782, 509, 137, 107, 789,
        917, 810, 801, 277, 989, 885, 355, 59,
    ],
    "(ey + -ez)": [
        35, 233, 230, 186, 842, 205, 429, 868, 23, 209, 823, 383, 920, 582,
        831, 369, 877, 916, 652, 148, 951, 35,
    ],
}
# fmt: on


def emit(path):
    side, positions, rows = graph(path)
    # Put the witness edges first to shorten membership proofs.
    used = {(min(i, j), max(i, j)) for p in PATHS.values() for i, j in zip(p, p[1:])}
    if not used <= rows.keys():
        raise ValueError("Missing witness edge")
    edges = sorted(used) + sorted(rows.keys() - used)
    rank = {pair: i for i, pair in enumerate(edges)}
    print("import CellRings.Frame")
    print("namespace CellRings.Frame.Instance")
    print("open CellRings.Winding CellRings.Addresses")
    print("set_option maxRecDepth 8192")
    print("set_option maxHeartbeats 2000000")
    for i, h in enumerate(heights(side, positions, rows)):
        values = ", ".join(map(str, (i, *h)))
        print(f"def v{i} : Site := ⟨{values}⟩")
    for k, (i, j) in enumerate(edges):
        s = ", ".join(map(str, rows[i, j]))
        print(f"def b{k} : Bond := ⟨v{i}, v{j}, ⟨{s}⟩, by decide +kernel⟩")

    def block(start, end):
        return "[" + ",".join(f"b{k}" for k in range(start, end)) + "]"

    cut = len(used)
    print(f"def first : List Bond := {block(0, cut)}")
    chunks = [block(k, min(k + 50, len(rows))) for k in range(cut, len(rows), 50)]
    print("def rest : List Bond := [" + ",\n".join(chunks) + "].flatten")
    print("def rows := first ++ rest")
    for k in range(cut):
        print(f"theorem m{k} : b{k} ∈ rows := List.mem_append_left rest")
        print(f"  (List.getElem_mem (l:=first) (n:={k}) (by decide +kernel))")
    for n, (w, p) in enumerate(PATHS.items()):
        m = 15 if n == 0 else 21
        print(f"theorem witness{n} : Hit rows {m} {w} := by")
        term = f"(Walk.nil v{p[-1]})"
        for i, j in reversed(list(zip(p, p[1:]))):
            k = rank[min(i, j), max(i, j)]
            direction = "fwd" if i < j else "rev"
            term = f"(Walk.cons (Edge.{direction} b{k} m{k})\n    {term})"
        print(f"  have path := {term}")
        print(f"  exact ⟨v{p[0]}, {len(p) - 1}, path, by decide⟩")
    print("theorem result :")
    print("    (∀ m, m ≤ 14 → Minimum (Edge rows) m 1) ∧")
    print("    (∀ m, 15 ≤ m → m ≤ 20 → Minimum (Edge rows) m 2) ∧")
    print("    Minimum (Edge rows) 21 4 :=")
    print("  minima witness0 witness1 witness2 witness3 witness4 witness5")
    print("#print axioms CellRings.Frame.Instance.result")
    print("end CellRings.Frame.Instance")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xyz", type=Path, default=SOURCE)
    emit(parser.parse_args().xyz)
