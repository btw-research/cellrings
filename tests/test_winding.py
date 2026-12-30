"""Direct simple-cycle oracle, including image loops and parallel images."""

from collections import Counter
from itertools import combinations, pairwise
from random import Random

import numpy as np
import pytest

from cellrings import Network


def shift(s, t):
    return tuple(a + b for a, b in zip(s, t))


def neg(s):
    return tuple(-v for v in s)


def brute(n, edges, cut):
    adj = [[] for _ in range(n)]
    for e, (u, v, *t) in enumerate(edges, 1):
        adj[u].append((v, tuple(t), e))
        adj[v].append((u, neg(t), -e))
    counts = Counter()

    def visit(path, s, word):
        if len(word) == cut:
            return
        for v, t, e in adj[path[-1]]:
            total = shift(s, t)
            if v == path[0]:
                ring = word + (e,)
                if ring < tuple(-v for v in reversed(ring)) and any(total):
                    counts[(len(ring), max(total, neg(total)))] += 1
            elif v > path[0] and v not in path:
                visit(path + (v,), total, word + (e,))

    for u in range(n):
        visit((u,), (0, 0, 0), ())
    first = min((l for l, _ in counts), default=None)
    return first, tuple(sorted((v, c) for (l, v), c in counts.items() if l == first))


def witness(a, edges):
    assert len(a.witness) == (a.length or 0)
    if not a.witness:
        assert a.total == 0
        return
    starts = []
    ends = []
    s = (0, 0, 0)
    for e in a.witness:
        assert e and abs(e) <= len(edges)
        i, j, *t = edges[abs(e) - 1]
        if e < 0:
            i, j, t = j, i, neg(t)
        starts.append(i)
        ends.append(j)
        s = shift(s, t)
    assert len(set(starts)) == len(starts)
    assert ends == starts[1:] + starts[:1]
    assert max(s, neg(s)) in dict(a.counts)


def check(n, edges, cut, simple):
    net = Network(np.array(edges, dtype=int).reshape(-1, 5), sites=n)
    h = net.first_winding(cut)
    assert (h.length, h.counts) == brute(n, edges, cut)
    witness(h, edges)
    if not simple:
        return
    b = net.bonds
    plain = Network(b[:, :2], sites=n).histogram(9)
    folded = Network(b, sites=n, space="quotient")
    assert folded.first_winding(cut) == h
    images = net.histogram(9)
    through = h.plain_through + 1
    assert np.array_equal(plain[:through], images[:through])
    if h.length:
        assert int(plain[h.length]) - int(images[h.length]) == h.total
    upto = h.quotient_through + 1
    assert np.array_equal(folded.histogram(9)[:upto], images[:upto])


def test_small_graphs():
    rng = Random(497903)
    for trial in range(700):
        n = rng.randrange(1, 9)
        simple = trial % 3 != 0

        def vec():
            return tuple(rng.randrange(-1, 2) for _ in range(3))

        p = [vec() for _ in range(n)]
        edges = []
        for u, v in combinations(range(n), 2):
            if rng.random() < 0.35:
                t = shift(p[u], neg(p[v]))
                if rng.random() < 0.38:
                    t = shift(t, vec())
                edges.append((u, v, *t))
                if not simple and rng.random() < 0.3:
                    edges.append((v, u, *neg(shift(t, (1, -1, 0)))))
        if not simple and rng.random() < 0.2:
            edges.append((0, 0, -32, 32, 1))
        rng.shuffle(edges)
        check(n, edges, rng.choice((2, 3, 4, 5, 7, 9)), simple)


def test_special_images():
    check(1, [(0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, -32)], 5, False)
    parallel = [(0, 1, *d) for d in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, -1, 0)]]
    check(2, parallel, 5, False)
    assert Network(parallel).first_winding().quotient_through is None
    # An even winding may coexist with a zero-shift ring of the same length.
    check(
        6,
        [(i, (i + 1) % 4, int(i == 0), 0, 0) for i in range(4)]
        + [(1, 4, 0, 0, 0), (4, 5, 0, 0, 0), (5, 2, 0, 0, 0)],
        8,
        True,
    )


def test_twenty():
    ring = [(i, (i + 1) % 20, 32, -32, 0) for i in range(20)]
    net = Network(ring)
    assert net.first_winding(19).length is None
    assert net.first_winding().counts == (((640, -640, 0), 1),)
    witness(net.first_winding(), ring)
    with pytest.raises((RuntimeError, ValueError)):
        net.first_winding(20, visit_limit=10)
    for bad in (True, -2, 0, 21):
        with pytest.raises(ValueError):
            net.first_winding(bad)


def test_shortest_only_and_many_ties():
    # Two geodesics reach each corner of a square through identical shifts.
    edges = []
    for i in range(4):
        for j in (4 + i, 8 + i):
            edges.extend([(i, j, int(i == 0), 0, 0), (j, (i + 1) % 4, 0, 0, 0)])
    a = Network(edges).first_winding()
    assert a.length == 8 and a.total == 16 and a.quotient_through == 9
    witness(a, edges)


@pytest.mark.parametrize("g", range(3, 20))
def test_sharp_quotient_guarantee(g):
    # Each cell has a polygon joining terminals 0 and 1, plus a path
    # from terminal 0 to the next cell's 1. The latter is a bridge
    # in the lift and a strict shortcut in the quotient.
    a = g // 2 + 1
    b = g - a
    edges = []
    site = 2
    for k, t in ((a, 0), (a, 0), (b, 1)):
        path = [0, *range(site, site + k - 1), 1]
        site += k - 1
        edges.extend(
            (x, y, t if i == 0 else 0, 0, 0)
            for i, (x, y) in enumerate(pairwise(path))
        )
    net = Network(edges)
    folded = Network(edges, space="quotient")
    plain = Network([e[:2] for e in edges])
    w = net.first_winding()
    assert (w.length, w.total, w.quotient_through) == (g, 2, 2 * a - 1)
    images = net.histogram(2 * a)
    quotient = folded.histogram(2 * a)
    assert plain.histogram(2 * a)[g] == 2
    assert images[g] == 0
    assert np.array_equal(images[:-1], quotient[:-1])
    assert (images[-1], quotient[-1]) == (1, 0)
    assert w == folded.first_winding()
