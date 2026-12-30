"""Regenerate the CellRings diagrams from the pinned Rosset et al. deposit."""

import argparse
import hashlib
import itertools
import math
import re
from collections import defaultdict, deque
from html import escape
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
SOURCE = "ae52f05f2231d829be136e2dd44234502cb23fd940efaa496063656e3af95691"
EXCERPT = "9209b869d5bd71a1e4e45585af465235402e276db6ec10a4e775d21a5c84f814"
RING = (732, 166, 259, 187, 139, 216, 732)
WALK = (732, 166, 978, 871, 994, 204, 75, 754, 191, 589, 468, 21, 524, 362, 216, 732)
INK = "#20191b"
ACCENT = "#78193e"
RULE = "#a69b87"
PALE = "#f5eddb"
GREY = "#5d554d"
BOND = "#d5cfc5"
WHITE = "#ffffff"


def frame(path):
    """Read the XYZ counterpart of frame 2490. See examples/data/README.md."""
    with path.open("rb") as source:
        digest = hashlib.sha256()
        for data in iter(lambda: source.read(1 << 20), b""):
            digest.update(data)
    if digest.hexdigest() not in (SOURCE, EXCERPT):
        raise ValueError("Expected the pinned 1000-atoms.xyz or its 2490.xyz excerpt")
    with path.open() as source:
        for _ in range(110 * 1002 if digest.hexdigest() == SOURCE else 0):
            next(source)
        count = int(next(source))
        header = next(source)
        lattice = np.fromstring(re.search('Lattice="([^"]+)"', header)[1], sep=" ")
        side = lattice[0]
        assert count == 1000 and np.array_equal(lattice.reshape(3, 3), side * np.eye(3))
        xyz = np.loadtxt(source, max_rows=count, usecols=(1, 2, 3)) % side
    # The cutoff is less than half the side, so a pair has at most one image.
    adj = [set() for _ in xyz]
    for i, point in enumerate(xyz):
        dr = xyz[:i] - point
        dr -= side * np.rint(dr / side)
        for j in np.flatnonzero(np.sum(dr * dr, axis=1) < 2.85**2):
            adj[i].add(int(j))
            adj[j].add(i)
    assert sum(map(len, adj)) == 2 * 2005
    return xyz, side, adj


def trace(labels, xyz, side, adj, expected=None):
    """Verify each bond, each cell change and every minor-arc distance."""
    atom = xyz[list(labels)]
    steps = -np.rint(np.diff(atom, axis=0) / side).astype(int)
    if expected is not None:
        assert {k: tuple(d) for k, d in enumerate(steps, 1) if d.any()} == expected
    assert labels[0] == labels[-1] and len(set(labels)) == len(labels) - 1
    size = len(labels) - 1
    for i, root in enumerate(labels[:-1]):
        # Even the label graph admits no shortcut, so neither does the lift.
        ball = {root}
        for k in range(1, size // 2 + 1):
            new = ball.union(*(adj[u] for u in ball))
            assert {labels[(i + k) % size], labels[(i - k) % size]} <= new - ball
            ball = new
    images = np.vstack((np.zeros(3, dtype=int), steps.cumsum(axis=0)))
    return atom + side * images, images.sum(axis=1) % 2


class Diagram:
    """Write a 960-unit SVG canvas."""

    def __init__(self, height, title, description):
        self.height = height
        self.lines = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="960" height="{height}" '
            f'viewBox="0 0 960 {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title>',
            f'<desc id="desc">{escape(description)}</desc>',
            f'<rect width="960" height="{height}" fill="white"/>',
            '<g font-family="Arial, Helvetica, Liberation Sans, sans-serif" '
            'stroke-linejoin="round" stroke-linecap="round">',
        ]

    def text(
        self,
        x,
        y,
        value,
        size=20,
        color=INK,
        align="middle",
        bold=False,
        halo=0,
        ground=WHITE,
    ):
        assert size >= 18
        style = f'font-size="{size}" text-anchor="{align}"'
        if bold:
            style += ' font-weight="700"'
        element = f'<text x="{x:.1f}" y="{y:.1f}" {style}'
        if halo:
            self.lines.append(
                f'{element} stroke="{ground}" stroke-width="{halo}" fill="{ground}" aria-hidden="true">{escape(str(value))}</text>'
            )
        self.lines.append(f'{element} fill="{color}">{escape(str(value))}</text>')

    def heading(self, x, letter, title):
        self.text(x, 27, letter, 23, ACCENT, "start", True)
        self.text(x + 32, 27, title, 23, INK, "start", True)

    def box(self, x, y, w, h, fill):
        self.lines.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{fill}"/>'
        )

    def line(self, points, color=GREY, width=2, dash=None):
        points = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        dashed = ""
        if dash:
            # Centre the first dash on the initial point.
            offset = float(dash.split()[0]) / 2
            dashed = f' stroke-dasharray="{dash}" stroke-dashoffset="{offset}"'
        self.lines.append(
            f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="{width}"{dashed}/>'
        )

    def dot(self, xy, r, fill, stroke="none", width=0):
        x, y = xy
        self.lines.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{width}"/>'
        )

    def divide(self, x):
        self.line([(x, 6), (x, self.height - 6)], BOND, 1.4)

    def save(self, name, check):
        svg = ROOT / f"{name}.svg"
        data = "\n".join([*self.lines, "</g>", "</svg>", ""])
        if check:
            if svg.read_text(encoding="utf-8") != data:
                raise ValueError(f"Stale diagram {name}")
            return
        svg.write_text(data, encoding="utf-8")


def projection(fig, xyz, side, path, angle, center, scale, bounds, depth, name):
    """Orthographic slab of the periodic network, with the selected walk in front."""
    t = math.radians(angle)
    c, s = math.cos(t), math.sin(t)
    view = np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
    q = path @ view.T
    origin = (q.max(axis=0) + q.min(axis=0)) / 2
    units = np.array([scale, -scale])
    x0, y0, x1, y1 = bounds
    fig.lines.extend(
        [
            f'<clipPath id="{name}"><rect x="{x0}" y="{y0}" width="{x1 - x0}" height="{y1 - y0}"/></clipPath>',
            f'<g clip-path="url(#{name})">',
        ]
    )
    # In each view, project the face seen edge-on. Shading indicates
    # only the cell coordinate normal to this face.
    x_face, z_face = center + units * ([side, 0] - origin[:2])
    if name == "ring":
        assert angle == 90 and y0 < z_face < y1
        fig.box(x0, z_face, x1 - x0, y1 - z_face, PALE)
        boundary = [(x0, z_face), (x1, z_face)]
    else:
        assert x0 < x_face < x1
        fig.box(x_face, y0, x1 - x_face, y1 - y0, PALE)
        boundary = [(x_face, y0), (x_face, y1)]

    # Draw the section one bond beyond the crop, so that atoms near its
    # edges keep their visible incident bonds. Clip after projection.
    images = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
    atoms = (xyz[None, :, :] + side * images[:, None, :]).reshape(-1, 3)
    scene = atoms @ view.T - origin
    screen = center + units * scene[:, :2]
    pad = 2.85 * scale
    keep = (np.abs(scene[:, 2]) < depth) & np.all(
        (screen >= [x0 - pad, y0 - pad]) & (screen <= [x1 + pad, y1 + pad]), axis=1
    )
    scene = scene[keep]
    scene = scene[scene[:, 2].argsort(kind="stable")]
    screen = center + units * scene[:, :2]
    for i, point in enumerate(scene):
        for j in np.flatnonzero(np.sum((scene[:i] - point) ** 2, axis=1) < 2.85**2):
            fig.line([screen[i], screen[j]], BOND, 1.35)
    for xy, point in zip(screen, scene):
        radius = round((0.14 + 0.025 * point[2] / depth) * scale, 1)
        fig.dot(xy, radius, "#c6beb0" if point[2] > 0 else BOND, WHITE, 0.9)
    fig.line(boundary, GREY, 1.9, "7 6")
    fig.lines.append("</g>")
    xy = center + units * (q[:, :2] - origin[:2])
    assert np.all((xy > [x0, y0]) & (xy < [x1, y1]))
    visible = np.all((screen >= [x0, y0]) & (screen <= [x1, y1]), axis=1)
    step = np.linalg.norm(np.diff(xy, axis=0), axis=1).min()
    print(f"{name}: {visible.sum()} projected sites, minimum step {step:.1f}")
    return xy, (x_face, z_face)


def highlight(fig, xy, radius):
    """Open terminals mark the repeated atom, solid dots mark other sites."""
    fig.line(xy, WHITE, radius * 0.9)
    fig.line(xy, INK, radius * 0.46)
    for point in xy[1:-1]:
        fig.dot(point, radius, INK, WHITE, 1.6)
    terminals = xy[:1] if np.array_equal(xy[0], xy[-1]) else xy[[0, -1]]
    for point in terminals:
        fig.dot(point, radius + 5, WHITE)
        fig.dot(point, radius + 1.5, WHITE, ACCENT, 4.2)


def measure(fig, a, b, y, side):
    """Use a single bar with terminal ticks at the two projected images."""
    mid = (a + b) / 2
    for x, sign in [(a, 1), (b, -1)]:
        fig.line([(x, y - 8), (x, y + 8)], GREY, 1.8)
        fig.line([(x, y), (mid - sign * 47, y)], GREY, 1.8)
    fig.text(mid, y + 7, f"{side:.2f} Å", 20)


def paths(data, ring, walk, check):
    fig = Diagram(
        370,
        "Two paths from atom 732 in amorphous silicon",
        "Both paths start at label 732 and end at label 732. Six bonds close a ring. "
        "Fifteen bonds end 27.46 angstroms from the start, at the next copy of the atom. "
        "Dashes mark cell boundaries. The projections use different scales.",
    )
    fig.heading(8, "A", "Six bonds")
    fig.heading(319, "B", "Fifteen bonds")
    fig.divide(299)
    xyz, side, _ = data
    # Keep the panels addressable for the responsive, single-file example.
    fig.lines.append('<g id="six-bonds">')
    short, (_, z0) = projection(
        fig, xyz, side, ring, 90, [146, 175], 34, (8, 44, 283, 306), 4, "ring"
    )
    assert np.array_equal(short[0], short[-1])
    assert np.flatnonzero(short[:, 1] > z0).tolist() == [3]
    highlight(fig, short, 9.5)
    for k, dx, dy in [(0, 0, -22), (1, 36, 7), (3, 35, 11), (5, -36, 7)]:
        x, y = short[k]
        fig.text(
            x + dx,
            y + dy,
            RING[k],
            21,
            ACCENT if k == 0 else INK,
            bold=k == 0,
            halo=8,
            ground=PALE if k == 3 else WHITE,
        )
    fig.text(18, z0 - 11, "z = 0", 19, GREY, "start", halo=8)
    fig.text(18, z0 + 31, "z = −1", 19, GREY, "start", halo=9, ground=PALE)
    fig.lines.append("</g>")
    fig.lines.append('<g id="fifteen-bonds">')
    long, (x1, _) = projection(
        fig, xyz, side, walk, 33, [635, 153], 20.5, (315, 44, 952, 262), 4, "walk"
    )
    assert np.all(long[:8, 0] < x1) and np.all(long[8:, 0] > x1)
    highlight(fig, long, 8)
    for k, dx, dy in [
        (0, 0, -21),
        (1, 0, 33),
        (7, -6, 34),
        (8, 10, -22),
        (14, 0, 34),
        (15, 0, -21),
    ]:
        x, y = long[k]
        terminal = k in (0, 15)
        fig.text(
            x + dx,
            y + dy,
            WALK[k],
            21,
            ACCENT if terminal else INK,
            bold=terminal,
            halo=8,
            ground=PALE if x > x1 else WHITE,
        )
    fig.text(x1 - 15, 71, "x = 0", 19, GREY, "end", halo=8)
    fig.text(x1 + 15, 71, "x = 1", 19, GREY, "start", halo=8, ground=PALE)
    a, b = long[0, 0], long[-1, 0]
    assert math.isclose(b - a, side * 20.5)
    measure(fig, a, b, 291, side)
    fig.lines.append("</g>")
    fig.text(146, 347, "Same atom", 22)
    fig.text(635, 347, "Same label, one cell away", 22)
    fig.save("paths", check)


def shortest(adj, shift, start):
    """All shortest words of length at most seven from one end of a bond."""
    q = deque([((start,), (0, 0, 0))])
    distance = {start: 0}
    while q:
        path, image = q.popleft()
        yield path, image
        if len(path) == 8:
            continue
        u = path[-1]
        for v in adj[u]:
            if distance.setdefault(v, len(path)) == len(path):
                a, b, c = shift[u, v]
                x, y, z = image
                q.append((path + (v,), (x + a, y + b, z + c)))


def gallery_walks(xyz, side, adj):
    """Reconstruct all first violations independently of the ring counter."""
    shift = {
        (u, v): tuple((-np.rint((xyz[v] - xyz[u]) / side)).astype(int).tolist())
        for u, neighbors in enumerate(adj)
        for v in neighbors
    }
    groups = [set() for _ in range(3)]
    # A first winding is isometric in labels and crosses a shifted edge.
    # Remove that edge. Split the remaining path into two shortest paths.
    # Through 15 both fit in seven steps. Retain ties and deduplicate words.
    for (u, v), offset in shift.items():
        if v < u or not any(offset):
            continue
        left = defaultdict(list)
        for p, a in shortest(adj, shift, u):
            left[p[-1]].append((p, a))
        for q, b in shortest(adj, shift, v):
            for p, a in left[q[-1]]:
                if all(x + y == z for x, y, z in zip(offset, b, a)):
                    continue
                word = (u,) + q + p[-2::-1]
                assert len(word) == 16 and word[-1] == u and len(set(word)) == 15
                delta = np.array(offset) + b - a
                assert np.abs(delta).sum() == 1
                axis = int(np.argmax(np.abs(delta)))
                if delta[axis] < 0:
                    word = word[::-1]
                # Start near the midpoint of the cell along the winding axis.
                i = min(
                    range(15),
                    key=lambda i: (abs(xyz[word[i], axis] - side / 2), word[i]),
                )
                groups[axis].add(word[i:-1] + word[: i + 1])
    assert list(map(len, groups)) == [29, 35, 15] and WALK in groups[0]
    print(f"Distinct first windings by axis {tuple(map(len, groups))}")
    return [sorted(words, key=lambda w: (w != WALK, w)) for words in groups]


def gallery(data, check):
    fig = Diagram(
        960,
        "Seventy-nine apparent rings in amorphous silicon",
        "Each trace is one distinct fifteen-bond path in frame 2490. All connect "
        "a site to its own image one cell away. Each row reads left to right. "
        "The first trace follows atom 732 as in the manuscript.",
    )
    fig.text(8, 34, "79 apparent rings in amorphous silicon", 32, INK, "start", True)
    fig.text(952, 32, "CellRings", 22, ACCENT, "end", True)
    fig.text(
        8,
        69,
        "Each 15-bond path ends at its starting label, one cell away.",
        23,
        INK,
        "start",
    )
    fig.text(952, 69, "Frame 2490  ·  2.85 Å cutoff", 19, GREY, "end")
    _, side, _ = data
    rows = [6, 7, 3]
    top = 96
    dx = 160
    start = 22
    t = math.radians(33)
    for axis, words in enumerate(gallery_walks(*data)):
        label = "xyz"[axis]
        fig.line([(8, top), (952, top)], RULE, 1.5)
        fig.text(
            8, top + 28, f"{len(words)} paths along {label}", 22, INK, "start", True
        )
        delta = tuple(int(i == axis) for i in range(3))
        fig.text(952, top + 28, f"Cell shift {delta}", 19, GREY, "end")
        for i, word in enumerate(words):
            col, row = i % 5, i // 5
            left = start + 189 * col
            center = top + 57 + 40 * row
            path, bits = trace(word, *data)
            assert np.allclose(path[-1] - path[0], side * np.asarray(delta))
            assert bits[-1] != bits[0]
            x, y, z = np.roll(path, -axis, axis=1).T
            height = y * math.cos(t) + z * math.sin(t)
            points = np.column_stack(
                (
                    left + (x - x[0]) * dx / side,
                    center + ((height.min() + height.max()) / 2 - height) * dx / side,
                )
            )
            assert np.allclose(points[-1] - points[0], [dx, 0])
            assert np.max(abs(points[:, 1] - center)) < 16
            assert np.all(np.diff(points[:, 0]) > 0)
            fig.lines.append(
                f"<g><title>Path {label}{i + 1}. {' → '.join(map(str, word))}</title>"
            )
            # Single out the path drawn at full size in the opening figure.
            color = ACCENT if word == WALK else INK
            fig.line(points, color, 2.6 if word == WALK else 1.75)
            # Keep a short projected bond visible between its two markers.
            # Only their radii can change. All centres remain at true scale.
            radii = np.full(16, 2.65)
            radii[[0, -1]] = 4.45
            for j, step in enumerate(np.linalg.norm(np.diff(points, axis=0), axis=1)):
                pair = radii[j : j + 2]
                pair *= min(1, (step - 0.7) / pair.sum())
            assert radii.min() > 1.6
            for j, (xy, r) in enumerate(zip(points, radii)):
                if j in (0, 15):
                    fig.dot(xy, round(r - 1, 2), WHITE, ACCENT, 2)
                else:
                    fig.dot(xy, round(r, 2), color)
            fig.lines.append("</g>")
        if axis == 0:
            a = start + 4 * 189
            b = a + dx
            y = top + 57 + 5 * 40
            measure(fig, a, b, y - 3, side)
        top += 40 * rows[axis] + 44
    fig.line([(8, top), (952, top)], RULE, 1.5)
    fig.text(
        8,
        top + 32,
        "One bit, (x + y + z) mod 2, distinguishes the ends of every path shown.",
        21,
        INK,
        "start",
    )
    fig.text(
        8,
        top + 63,
        "Projected from data by Rosset, Drabold & Deringer (2025)",
        18,
        GREY,
        "start",
    )
    fig.text(
        952,
        top + 63,
        "10.5281/zenodo.14203730  ·  CC BY 4.0",
        18,
        GREY,
        "end",
    )
    fig.save("windings", check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "xyz",
        type=Path,
        nargs="?",
        default=ROOT.parents[1] / "examples/data/2490.xyz",
        help="Path to 2490.xyz or the full 1000-atoms.xyz",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Regenerate SVGs in memory and check against the files",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O so all assertions are checked")
    data = frame(args.xyz)
    ring, a = trace(RING, *data, {3: (0, 0, -1), 4: (0, 0, 1)})
    walk, b = trace(WALK, *data, {8: (1, 0, 0)})
    paths(data, ring, walk, args.check)
    gallery(data, args.check)
