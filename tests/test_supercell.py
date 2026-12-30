"""Independent full-length traversal and small quotient checks."""

import random
from itertools import product

import numpy as np
import pytest

from cellrings import Network, Supercell
from cellrings.supercell import _bases


def whole(net, limit):
    adjacent = [[] for _ in range(net.sites)]
    for i, j, x, y, z in net.bonds.tolist():
        adjacent[i].append((j, x, y, z))
        adjacent[j].append((i, -x, -y, -z))
    found = set()
    for root in range(net.sites):
        active = {(root, 0, 0, 0)}
        for _ in range(limit):
            active = {
                (j, x + r, y + s, z + t)
                for i, x, y, z in active
                for j, r, s, t in adjacent[i]
            }
            found.update(
                (x, y, z)
                for k, x, y, z in active
                if k == root and (x, y, z) > (0, 0, 0)
            )
    return found


def det(p, q, r):
    a, b, c = p
    x, y, z = q
    u, v, w = r
    return a * (y * w - z * v) + b * (z * u - x * w) + c * (x * v - y * u)


def safe(basis, avoid):
    a, b, c = basis
    h = det(a, b, c)
    return all(
        any(n % h for n in (det(w, b, c), det(a, w, c), det(a, b, w))) for w in avoid
    )


def verify(net, m, check_min=True):
    plan = net.supercell(m)
    assert isinstance(plan, Supercell)
    expect = whole(net, m)
    assert set(plan.windings) == expect
    assert (not expect) == (net.first_winding(m).length is None)
    assert plan.lower_bound <= plan.index == det(*plan.basis)
    assert safe(plan.basis, expect)
    if check_min:
        for k in range(1, plan.index):
            assert not any(safe(basis, expect) for basis in _bases(k, "any"))
    pairs = [tuple(sorted(r)) for r in plan.edges().tolist()]
    assert len(set(pairs)) == len(pairs) == len(net.bonds) * plan.index
    assert all(i != j for i, j in pairs)
    assert plan.graph().sites == net.sites * plan.index
    np.testing.assert_array_equal(
        plan.graph().histogram(m), net.histogram(m) * plan.index
    )
    return plan


def test_single_site_square():
    net = Network([[0, 0, 1, 0, 0], [0, 0, 0, 1, 0]])
    result = verify(net, 4)
    assert result.index == result.lower_bound == 13
    assert result.with_kind("diagonal").index == 25
    assert result.with_kind("cube").index == 125
    assert result.graph().histogram(4)[4] == 13


def test_three_axes():
    net = Network([[0, 0, 1, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]])
    p = verify(net, 4)
    assert p.with_kind("diagonal").index == p.with_kind("cube").index == 125
    assert p.graph().histogram(4)[4] == 3 * p.index
    assert p.index >= 25


def test_odd_and_parallel():
    chain = Network([[0, 0, 0, 0, -1]], sites=3)
    for m in (3, 4, 5, 6, 7):
        p = verify(chain, m)
        assert p.index == m + 1 == p.with_kind("diagonal").index
        assert p.graph().histogram(m).sum() == 0
        assert p.graph().histogram(m + 1)[m + 1] == 1
    pair = Network([[0, 1, 0, 0, 0], [0, 1, 0, 1, 0]])
    assert verify(pair, 5).index == 3


def test_no_repeats():
    net = Network([[2, 0, 2, 3, -4], [1, 0, 0, 0, 0], [1, 2, -2, -3, 4]], sites=7)
    q = verify(net, 7)
    assert q.windings == ()
    assert q.index == q.with_kind("cube").index == 1
    assert q.graph().histogram(7)[3] == 1
    for n in (0, 2):
        assert verify(Network(np.empty((0, 2), dtype="int64"), sites=n), 5).index == 1


def test_relabel_rebase():
    # Changing which image is called cell zero at every vertex
    # can change the marked labels, never the list of forbidden vectors.
    bonds = [
        (0, 1, 0, 0, 0),
        (0, 2, 0, 0, 0),
        (1, 2, -1, -2, 3),
        (2, 3, 0, 0, 1),
        (3, 1, -1, 0, 0),
    ]
    p = verify(Network(bonds), 7)
    rename = [3, 0, 1, 2]
    offset = [(4, 0, 0), (-3, 0, -7), (4, 4, -1), (7, 1, -6)]
    moved = [
        (
            rename[j],
            rename[i],
            *(v - w - t for v, w, t in zip(offset[j], offset[i], shift)),
        )
        for i, j, *shift in bonds
    ]
    q = verify(Network(moved), 7)
    assert (p.windings, p.basis) == (q.windings, q.basis)


def test_random_against_full_walks():
    g = random.Random(17790)
    for _ in range(60):
        count = g.randrange(2, 7)
        candidates = [
            (i, j, x, y, 0)
            for i, j in product(range(count), repeat=2)
            if i < j
            for x, y in ((0, 0), (1, 0), (0, -1))
        ]
        bonds = g.sample(candidates, g.randint(1, min(len(candidates), count + 2)))
        verify(Network(bonds, sites=count), g.randrange(3, 7))


def test_failure_is_explicit():
    net = Network([[0, 0, 1, 0, 0]])
    with pytest.raises(RuntimeError, match="index"):
        net.supercell(4, index_limit=4)
    with pytest.raises(RuntimeError, match="work limit"):
        net.supercell(4, work_limit=1)
    with pytest.raises(RuntimeError, match="search limit"):
        net.supercell(4, search_limit=1)
    for use in (
        lambda: net.supercell(2),
        lambda: net.supercell(True),
        lambda: net.supercell(21),
        lambda: net.supercell(index_limit=0),
        lambda: net.supercell(kind="auto"),
        lambda: Network([[0, 1]], space="quotient").supercell(),
    ):
        with pytest.raises(ValueError):
            use()
