"""Smallest safe finite repeat graph for image-blind shortest-path rings."""

from collections import defaultdict
from dataclasses import dataclass, field
from itertools import product
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from . import Network

Shift = tuple[int, int, int]
Basis = tuple[Shift, Shift, Shift]
ZERO = (0, 0, 0)


def _translations(net, maximum, work_limit):
    """Nonzero displacements up to reversal. Two paths meet at one site."""
    if len(net._bonds) > min(1_000_000, work_limit):
        raise RuntimeError("input exceeds supercell work limit")
    adj = defaultdict(list)
    marks = set()
    for row in net._bonds:
        i, j, x, y, z = map(int, row)
        adj[i].append((j, x, y, z))
        adj[j].append((i, -x, -y, -z))
        if x or y or z:
            marks.add(min(i, j))

    half = maximum // 2
    avoid = set()
    lower = 1
    removed = set()
    work = len(net._bonds)
    # Every nonzero closed walk uses a marked site. Rotate it to start at
    # the first such site and it will survive all earlier deletions.
    for root in sorted(marks):
        seen = defaultdict(set)
        seen[root].add(ZERO)
        front = [(root, 0, 0, 0)]
        reached = 1
        for depth in range(1, maximum - half + 1):
            layer = []
            for site, x, y, z in front:
                work += len(adj[site])
                if work > work_limit:
                    raise RuntimeError("supercell walk work limit exceeded")
                for nxt, r, s, t in adj[site]:
                    if nxt in removed:
                        continue
                    dest = (x + r, y + s, z + t)
                    if dest not in seen[nxt]:
                        reached += 1
                        if reached > 1_000_000:
                            raise RuntimeError("supercell ball too large")
                        seen[nxt].add(dest)
                        layer.append((nxt, *dest))
            front = layer
            if depth == half:
                inner = {k: tuple(offsets) for k, offsets in seen.items()}
        for site, offsets in inner.items():
            lower = max(lower, len(offsets))
            outer = seen[site]
            work += len(offsets) * len(outer)
            if work > work_limit:
                raise RuntimeError("supercell pair work limit exceeded")
            for x, y, z in offsets:
                for r, s, t in outer:
                    w = x - r, y - s, z - t
                    if w != ZERO:
                        avoid.add(w if w > ZERO else (-w[0], -w[1], -w[2]))
                        if len(avoid) > 1_000_000:
                            raise RuntimeError("too many distinct windings")
        removed.add(root)
    return tuple(sorted(avoid, key=lambda w: (sum(map(abs, w)), w))), lower, work


def _bases(index, kind):
    # Columns in the original lattice coordinates, in Hermite normal form.
    for a in range(1, index + 1):
        if index % a:
            continue
        for d in range(1, index // a + 1):
            if index % (a * d):
                continue
            f = index // (a * d)
            if kind == "cube" and not a == d == f:
                continue
            if kind != "any":
                yield (a, 0, 0), (0, d, 0), (0, 0, f)
                continue
            for b, c, e in product(range(a), range(a), range(d)):
                yield (a, 0, 0), (b, d, 0), (c, e, f)


def _contains(basis, shift):
    (a, _, _), (b, d, _), (c, e, f) = basis
    x, y, z = shift
    if z % f:
        return False
    k = z // f
    if (y - e * k) % d:
        return False
    return (x - c * k - b * ((y - e * k) // d)) % a == 0


def _choose(net, maximum, windings, lower, work, kind, index_limit, search_limit):
    from . import _number

    index_limit = _number(index_limit, 1, 4096)
    search_limit = _number(search_limit, 1, 2**63 - 1)
    if kind not in ("any", "diagonal", "cube"):
        raise ValueError("kind must be 'any', 'diagonal' or 'cube'")
    examined = 0
    probes = 0
    for size in range(lower, index_limit + 1):
        for basis in _bases(size, kind):
            examined += 1
            for w in windings:
                probes += 1
                if probes > search_limit:
                    raise RuntimeError("supercell search limit exceeded")
                if _contains(basis, w):
                    break
            else:
                return Supercell(
                    maximum,
                    kind,
                    basis,
                    size,
                    windings,
                    lower,
                    work,
                    examined,
                    probes,
                    net,
                )
    raise RuntimeError(f"no safe {kind} supercell through index {index_limit}")


@dataclass(frozen=True)
class Supercell:
    """Result of Network.supercell. Basis vectors are columns, listed one by one.

    Each periodic ring through maximum occurs exactly index times in graph().
    The count is per input cell after division by index. This is a graph
    export only. No assertion is made about physical distances or cell shape.
    """

    maximum: int
    kind: str
    basis: Basis
    index: int
    windings: tuple[Shift, ...] = field(repr=False)
    lower_bound: int
    work: int
    examined: int
    probes: int
    _net: "Network" = field(repr=False)

    def with_kind(self, kind, *, index_limit=256, search_limit=20_000_000):
        """Reuse the same forbidden shifts for another set of allowed cells."""
        return _choose(
            self._net,
            self.maximum,
            self.windings,
            self.lower_bound,
            self.work,
            kind,
            index_limit,
            search_limit,
        )

    @property
    def sites(self):
        return self.index * self._net.sites

    def edges(self):
        """Undirected integer pairs. Original site = label % input site count.

        Copy numbers run with x fastest, then y, then z, in the rectangular
        residue box of the three diagonal entries. Isolated sites have no row.
        """
        if self.sites > 4_000_000 or self.index * len(self._net._bonds) > 16_000_000:
            raise RuntimeError("finite export exceeds Network size limits")
        (a, _, _), (b, d, _), (c, e, f) = self.basis
        n = self._net.sites
        bonds = self._net._bonds
        out = np.empty((self.index, len(bonds), 2), np.int64)
        i, j, r, s, t = bonds.T
        for copy, (z, y, x) in enumerate(product(range(f), range(d), range(a))):
            k, w = np.divmod(z + t, f)
            h, v = np.divmod(y + s - e * k, d)
            u = (x + r - c * k - b * h) % a
            out[copy, :, 0] = copy * n + i
            out[copy, :, 1] = ((w * d + v) * a + u) * n + j
        return out.reshape(-1, 2)

    def graph(self):
        """The finite simple graph, with isolated sites retained."""
        from . import Network

        return Network(self.edges(), sites=self.sites)


def plan(net, maximum, kind, index_limit, work_limit, search_limit):
    from . import _number

    if net.space != "periodic":
        raise ValueError("supercells require a periodic network")
    maximum = _number(maximum, 3, 20)
    avoid, lower, work = _translations(net, maximum, _number(work_limit, 1, 2**63 - 1))
    return _choose(net, maximum, avoid, lower, work, kind, index_limit, search_limit)
