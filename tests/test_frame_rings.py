"""Reconstruct all isometric 15-cycles from the exact graph, without CellRings."""

from collections import Counter, defaultdict
from itertools import pairwise, product

from formal import frame2490

ZERO = (0, 0, 0)


def distances(adj, root):
    """Check the unique image reached by every walk of at most seven bonds."""
    dist = [8] * len(adj)
    dist[root] = 0
    image = {root: ZERO}
    queue = [root]
    for u in queue:
        if dist[u] == 7:
            continue
        x, y, z = image[u]
        for v, (dx, dy, dz) in adj[u].items():
            end = (x + dx, y + dy, z + dz)
            if v not in image:
                dist[v] = dist[u] + 1
                image[v] = end
                queue.append(v)
            # Check even edges to a previously reached label. Inductively,
            # every prefix of length <= 6 has its recorded displacement, so
            # extending it by any one edge checks all walks through seven.
            assert image[v] == end, (root, u, v)
    return dist


def count_fifteen(sites, bonds):
    adj = [{} for _ in range(sites)]
    for (u, v), shift in bonds.items():
        adj[u][v] = shift
        adj[v][u] = tuple(-x for x in shift)

    # A minor arc uses at most seven bonds. The image check makes every
    # shorter label path a shortcut to the same image, and rules out
    # repeated labels on a simple periodic 15-ring.
    dist = [distances(adj, root) for root in range(sites)]
    arcs = [(i, (i + d) % 15, d) for d in range(7, 0, -1) for i in range(15)]
    counts = Counter()
    for root in range(sites):
        # Keep all shortest paths, including ties, from the least label.
        paths = {root: [(root,)]}
        for depth in range(1, 8):
            layer = defaultdict(list)
            for u, prefixes in paths.items():
                for v in adj[u]:
                    if v > root and dist[root][v] == depth:
                        layer[v].extend(p + (v,) for p in prefixes)
            paths = layer

        # The edge opposite the least label is unique. Orient it once,
        # join its two seven-step paths and test every pair of vertices.
        for u in paths:
            for v in adj[u]:
                if v <= u or v not in paths:
                    continue
                for left, right in product(paths[u], paths[v]):
                    ring = left + right[:0:-1]
                    if any(dist[ring[i]][ring[j]] != d for i, j, d in arcs):
                        continue
                    shifts = [adj[a][b] for a, b in pairwise(ring + (root,))]
                    total = tuple(map(sum, zip(*shifts)))
                    counts[max(total, tuple(-x for x in total))] += 1
    return counts


def test_neutral_ring_and_shortcut():
    bonds = {(i, i + 1): ZERO for i in range(14)}
    bonds[0, 1] = bonds[0, 14] = (1, 0, 0)
    assert count_fifteen(15, bonds) == {ZERO: 1}
    bonds[1, 7] = ZERO
    assert not count_fifteen(15, bonds)


def test_frame_fifteen():
    _, positions, bonds = frame2490.graph(frame2490.SOURCE)
    counts = count_fifteen(len(positions), bonds)
    assert counts[ZERO] == 0
    assert counts == {(1, 0, 0): 29, (0, 1, 0): 35, (0, 0, 1): 15}
