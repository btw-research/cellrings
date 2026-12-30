"""Independent lifted-walk oracle, with no antipodal shortcut reduction."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations

import numpy as np
import pytest

from cellrings import Network


def walk(edges, n, maximum):
    adj = defaultdict(list)
    for a, b, x, y, z in edges:
        adj[a].append((b, x, y, z))
        adj[b].append((a, -x, -y, -z))

    def neighbors(v):
        i, j, k, l = v
        for u, x, y, z in adj[i]:
            yield (u, x + j, y + k, z + l)

    dist = {}

    def row(v):
        if v in dist:
            return dist[v]
        seen = {v: 0}
        todo = [v]
        for x in todo:
            if seen[x] >= maximum // 2:
                break
            for y in neighbors(x):
                if y not in seen:
                    seen[y] = seen[x] + 1
                    todo.append(y)
        dist[v] = seen
        return seen

    def valid(path):
        length = len(path)
        for i, j in combinations(range(length), 2):
            if row(path[i]).get(path[j]) != min(j - i, length - j + i):
                return False
        return True

    def explore(path):
        start = path[0]
        for target in neighbors(path[-1]):
            if (
                target == start
                and len(path) >= 3
                and path[1] < path[-1]
                and valid(path)
            ):
                yield path
            if target > start and target not in path and len(path) < maximum:
                yield from explore(path + (target,))

    return Counter(q for i in range(n) for q in explore(((i, 0, 0, 0),)))


def paths(net, cap=8, cache=65536):
    return Counter(
        tuple(map(tuple, row.tolist()))
        for group in net.paths(cap, cache_bytes=cache).values()
        for row in group
    )


def test_oracle():
    rng = np.random.default_rng(883)
    examples = [
        (1, [(0, 0, 1, 0, 0), (0, 0, 0, 1, 0)]),
        (2, [(0, 1, 0, 0, 0), (0, 1, 1, 0, 0), (0, 1, 0, 1, 0), (0, 1, 0, 0, 1)]),
    ]
    for n in range(1, 8):
        for _ in range(5):
            edges = []
            degrees = [0] * n
            for _ in range(n * 4):
                a, b = map(int, rng.integers(n, size=2))
                x, y, z = map(int, rng.integers(-1, 2, size=3))
                if a == b and not (x or y or z):
                    continue
                if degrees[a] + 1 + (a == b) > 4 or degrees[b] >= 4:
                    continue
                if (a, b, x, y, z) in edges or (b, a, -x, -y, -z) in edges:
                    continue
                edges.append((a, b, x, y, z))
                degrees[a] += 1
                degrees[b] += 1
            if edges:
                examples.append((n, edges))
    for n, edges in examples:
        expected = walk(edges, n, 8)
        net = Network(edges, sites=n)
        assert paths(net) == expected
        assert paths(net, cache=0) == expected
        flip = Network([(j, i, -x, -y, -z) for i, j, x, y, z in reversed(edges)])
        assert paths(flip) == expected


def test_periodic_and_quotient_differ():
    # A square net with a one-site unit cell has four-bond faces.
    # An additional three-site line tests a nonzero winding skip.
    net = Network([[0, 0, 1, 0, 0], [0, 0, 0, 1, 0]])
    assert net.analyze(6).cycles is None
    assert net.analyze(6).stats.visits > 0
    assert net.histogram(6).tolist() == [0, 0, 0, 0, 1, 0, 0]
    with pytest.raises(ValueError):
        Network(net.bonds, space="quotient")
    torus = Network(
        [[0, 1, 0, 0, 0], [1, 2, 0, 0, 0], [2, 0, 1, 0, 0]], space="quotient"
    )
    assert torus.histogram(5).sum() == 0


def test_cutoff_and_policy():
    ring = Network([[0, 1], [1, 2], [2, 3], [3, 0]])
    assert not ring.histogram(3).any()
    assert ring.histogram(4)[4] == 1
    assert ring.paths(4)[4].shape == (1, 4, 4)
    assert ring.bonds.shape == (4, 5)
    assert ring.space == "periodic" and ring.sites == 4
    for field, value in [
        ("maximum", 2),
        ("maximum", 21),
        ("ring_limit", 0),
        ("ball_limit", 1),
        ("visit_limit", 0),
    ]:
        with pytest.raises(ValueError):
            ring.analyze(cycles=True, **{field: value})
    for bad in (
        [[1, 1]],
        [[0, 1], [1, 0]],
        [[0, 1, 1, 1]],
        [[0, -1]],
        [[0, 1, 33, 0, 0]],
        [[0, 1, 1, 0, 0], [1, 0, -1, 0, 0]],
    ):
        with pytest.raises(ValueError):
            Network(bad)
    for bad in ([[0.0, 1.0]], [[True, False]], np.array([[2**63, 0]], np.uint64)):
        with pytest.raises(TypeError):
            Network(bad)
    with pytest.raises(ValueError):
        Network([[0, 1]], space="unknown")
    with pytest.raises(ValueError):
        Network([[0, 1]], sites=1)
    assert not Network(np.empty((0, 2), int)).histogram().any()
    with ThreadPoolExecutor(3) as pool:
        assert all(x[4] == 1 for x in pool.map(ring.histogram, [8] * 25))
