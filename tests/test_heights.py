"""Test the portable certificate independently of the consumer."""

import random
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np
import pytest

from cellrings import Network

spec = spec_from_file_location(
    "small_cell", Path(__file__).resolve().parents[1] / "examples/small_cell.py"
)
mod = module_from_spec(spec)
spec.loader.exec_module(mod)


def chain(n, step):
    return np.array(
        [(i, (i + 1) % n, step if i == n - 1 else 0, 0, 0) for i in range(n)],
        dtype=np.int64,
    )


def test_endpoints():
    for m in (3, 4, 11, 15):
        rows = chain(m + 1, 1)
        h, passes = mod.certificate(m + 1, rows, m)
        assert 0 < passes <= m + 1
        assert mod.verify(m + 1, rows, m, h)
        assert mod.verify(m + 1, rows, m, h + 104)
        assert not mod.verify(m + 1, rows, m, h.astype(float))
        assert mod.certificate(m, chain(m, 1), m)[0] is None
        h[0, 1] += 3
        assert not mod.verify(m + 1, rows, m, h)
        # A walk of m+1 bonds with shift two defeats these potentials.
        # The finite graph still has the correct counts through m.
        double = chain(m + 1, 2)
        assert Network(double).first_winding(m).length is None
        assert mod.certificate(m + 1, double, m)[0] is None
        assert mod._two_ok(m + 1, double, m)
        assert not mod._two_ok(m, chain(m, 2), m)
        # In the parity double cover the first winding is now at 2*m.
        if 2 * m - 1 <= 20:
            assert (
                mod.certificate(m, chain(m, 1), 2 * m - 1, parity=True)[0] is not None
            )
        assert mod._two_ok(m, chain(m, 1), 2 * m - 1)
        assert not mod._two_ok(m, chain(m, 1), 2 * m)


def test_range_guards():
    b = chain(4, 1)
    for wrong in (b.astype(float), b[:, :3], b - 2000000, b + 21):
        with pytest.raises(ValueError):
            mod.certificate(4, wrong, 3)
    for limit in [True, -1, 21]:
        with pytest.raises(ValueError):
            mod.certificate(4, b, limit)
    h, _ = mod.certificate(4, b, 3)
    assert not mod.verify(4, b, 3, h[:-1])
    assert not mod.verify(4, b, 3, np.full_like(h, 2**64 - 1, dtype=np.uint64))
    assert not mod._two_ok(4, b, 3, work=0)


def test_against_exact_translations():
    rng = random.Random(113)
    for case in range(96):
        n = rng.randrange(2, 7)
        candidates = [
            (i, j, x, y, z)
            for i in range(n)
            for j in range(i + 1, n)
            for x, y, z in [(0, 0, 0), (0, -1, 0), (-1, 0, 1)]
        ]
        b = np.array(
            rng.sample(candidates, min(len(candidates), rng.randint(1, n + 2)))
        )
        m = rng.randint(3, 7)
        try:
            p = Network(b, sites=n).supercell(m)
        except RuntimeError:
            raise AssertionError(case)
        for parity in [False, True]:
            h, _ = mod.certificate(n, b, m, parity=parity)
            safe = (
                (not any(sum(s) % 2 == 0 for s in p.windings))
                if parity
                else not p.windings
            )
            if h is not None:
                assert safe and mod.verify(n, b, m, h, parity=parity)
            if parity:
                assert mod._two_ok(n, b, m) == safe
