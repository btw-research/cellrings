"""Isometric rings in a finite graph or its periodic covering graph."""

from operator import index
from typing import NamedTuple

import numpy as np

from . import _core
from .supercell import Supercell

__all__ = [
    "Network",
    "Result",
    "Stats",
    "Supercell",
    "Winding",
]


class Winding(NamedTuple):
    """First label cycle that ends at a different image, through maximum.

    Each (shift, count) pair groups the two directions of a translation.
    Witness is a sequence of signed one-based input edge identifiers.
    A missing length means no winding through the requested maximum.
    """

    length: int | None
    counts: tuple[tuple[tuple[int, int, int], int], ...]
    witness: tuple[int, ...]
    visits: int
    roots: int
    maximum: int

    @property
    def total(self):
        """Number of spurious shortest label cycles in the plain graph."""
        return sum(c for _, c in self.counts)

    @property
    def plain_through(self):
        """Last guaranteed matching length if the shifts are discarded."""
        return self.maximum if self.length is None else self.length - 1

    @property
    def quotient_through(self):
        """Agreement when keeping the zero-shift test and using label distances.

        Only applies with simple label bonds. A first winding at one or
        two edges means this convention cannot represent the input.
        """
        if self.length is None:
            return self.maximum
        if self.length <= 2:
            return None
        return min(self.maximum, 2 * (self.length // 2) + 1)


class Stats(NamedTuple):
    visits: int
    balls: int
    entries: int
    peak_cache_bytes: int


class Result(NamedTuple):
    histogram: np.ndarray
    cycles: np.ndarray | None
    stats: Stats


def _number(value, low, high):
    if isinstance(value, (bool, np.bool_)) or not low <= index(value) <= high:
        raise ValueError(f"expected an integer in [{low}, {high}]")
    return index(value)


class Network:
    """A reusable graph of undirected bonds. Include each bond once.

    Integer rows contain (source, target) or (source, target, dx, dy, dz).
    Columns 3–5 name the target's cell relative to the source.
    Vertex IDs start at zero. A spatial translation can connect two
    different images of the same site. The maximum degree is fifteen.
    """

    def __init__(self, bonds, *, sites=None, space="periodic"):
        if space not in ("periodic", "quotient"):
            raise ValueError("choose space='periodic' or space='quotient'")
        a = np.asarray(bonds)
        if a.ndim != 2 or a.shape[1] not in (2, 5) or len(a) > 16000000:
            raise ValueError("expected up to 16000000 rows of two or five integers")
        if a.dtype.kind not in "iu" or (
            a.dtype.kind == "u" and a.dtype.itemsize == 8 and np.any(a > 2**63 - 1)
        ):
            raise TypeError("bond columns must be integers in the int64 range")
        a = np.array(a, dtype=np.int64, copy=True, order="C")
        if a.shape[1] == 2:
            a = np.pad(a, ((0, 0), (0, 3)))
        if sites is None:
            sites = 1 + int(a[:, :2].max(initial=-1))
        self._sites = _number(sites, 0, 4000000)
        self._native = _core.Network(self._sites, a, space == "periodic")
        self._bonds = a
        self._space = space

    @property
    def sites(self):
        return self._sites

    @property
    def bonds(self):
        return self._bonds.copy()

    @property
    def space(self):
        return self._space

    def supercell(
        self,
        maximum=12,
        *,
        kind="any",
        index_limit=256,
        work_limit=50_000_000,
        search_limit=20_000_000,
    ):
        """Smallest safe repeat graph for software without image shifts.

        'any' allows a skew basis, 'diagonal' repeats each axis independently,
        'cube' repeats them equally. Index counts copies of the input cell.
        Raises RuntimeError on exhaustion. See docs/supercell.md for limits.
        """
        from .supercell import plan

        return plan(self, maximum, kind, index_limit, work_limit, search_limit)

    def first_winding(self, maximum=20, *, visit_limit=500000000):
        """Find and count all shortest nonzero cell translations up to 20 bonds.

        A cycle of length one or two detects an image loop or parallel images.
        This diagnostic uses the original shifts even in quotient mode.
        The limit counts searched arcs and terminal pairs after preprocessing.
        See docs/winding.md for the guarantees on isometric rings.
        """
        maximum = _number(maximum, 1, 20)
        length, classes, word, visits, roots = self._native.first_winding(
            maximum, _number(visit_limit, 0, 2**64 - 1)
        )
        return Winding(
            length or None,
            tuple((tuple(s), c) for s, c in classes),
            tuple(word),
            visits,
            roots,
            maximum,
        )

    def analyze(
        self,
        maximum=12,
        *,
        cycles=False,
        visit_limit=500000000,
        ball_limit=1048576,
        cache_bytes=64 * 1024 * 1024,
        ring_limit=1000000,
    ):
        """Count rings of 3..maximum bonds, indexed by length, inclusive.

        cycles=True also returns signed 1-based edge indices with zero
        padding. The cache budget excludes the current root and lookup
        row, graph, BFS frontier and caller-owned outputs. Limits raise
        errors rather than returning partial results.
        """
        hist, rows, *metrics = self._native.run(
            _number(maximum, 3, 20),
            _number(visit_limit, 0, 2**63 - 1),
            _number(ball_limit, 1, 4000000),
            _number(cache_bytes, 0, 2**31 - 1),
            bool(cycles),
            _number(ring_limit, 0, 2**31 - 1),
        )
        return Result(hist, rows if cycles else None, Stats(*metrics))

    def histogram(self, maximum=12, **limits):
        """Counts by length including an entry at maximum."""
        return self.analyze(maximum, **limits).histogram

    def paths(self, maximum=12, **limits):
        """Return a dictionary keyed by length. Each array has shape
        (number, length, 4). A step contains the atom and its three
        image indices. The first atom is in the central cell.
        """
        data = self.analyze(maximum, cycles=True, **limits)
        size = np.count_nonzero(data.cycles, axis=1)
        out = {}
        for length in np.flatnonzero(data.histogram):
            words = data.cycles[size == length, :length]
            edges = self._bonds[np.abs(words) - 1]
            part = np.zeros((*words.shape, 4), dtype=np.int32)
            part[:, :, 0] = np.where(words > 0, edges[:, :, 0], edges[:, :, 1])
            signs = np.sign(words)[:, :, None]
            delta = np.cumsum(edges[:, :, 2:] * signs, axis=1)
            if delta[:, -1].any():
                raise ArithmeticError("unclosed circuit")
            part[:, 1:, 1:] = delta[:, :-1, :]
            out[int(length)] = part
        return out
