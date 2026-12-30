"""Check short returns by integer edge bounds or by tracing image shifts."""

from operator import index

import numpy as np


def _integer(x, low, high):
    if isinstance(x, (bool, np.bool_)) or not low <= index(x) <= high:
        raise ValueError("out-of-range integer")
    return index(x)


def _input(n, bonds, limit, parity):
    n = _integer(n, 0, 1_000_000)
    m = _integer(limit, 1, 20)
    if not isinstance(parity, bool):
        raise TypeError("parity must be a boolean")
    a = np.asarray(bonds)
    if a.ndim != 2 or a.shape[1] != 5 or len(a) > 4_000_000 or a.dtype.kind not in "iu":
        raise ValueError("expected five integer columns per bond")
    if (
        a.min(initial=0) < -1_000_000
        or a.max(initial=0) > 1_000_000
        or (len(a) and (a[:, :2].min() < 0 or a[:, :2].max() >= n))
    ):
        raise ValueError("site or translation out of range")
    a = a.astype(np.int64, copy=False)
    s = a[:, 2:]
    if parity:
        s = s @ np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1]], dtype=np.int64)
    return n, a[:, 0], a[:, 1], (m + 1) * s, 2 if parity else 1


def verify(n, bonds, limit, heights, *, parity=False):
    """Check a supplied certificate. Input edges include image shifts.

    For parity=True the conclusion holds only on the double cover chosen by
    the parity of the sum of the three box coordinates.
    """
    n, i, j, shift, radius = _input(n, bonds, limit, parity)
    h = np.asarray(heights)
    if h.shape != (n, shift.shape[1]) or h.dtype.kind not in "iu":
        return False
    if h.min(initial=0) < -(1 << 40) or h.max(initial=0) > (1 << 40):
        return False
    h = h.astype(np.int64, copy=False)
    return bool(np.all(np.abs(h[j] - h[i] + shift) <= radius))


def certificate(n, bonds, limit, *, parity=False, passes=64):
    """Return (heights or None, passes performed). None is inconclusive."""
    passes = _integer(passes, 1, 4096)
    n, i, j, shift, radius = _input(n, bonds, limit, parity)
    h = np.zeros((n, shift.shape[1]), dtype=np.int64)
    # Flat scatter avoids the per-row cost of unbuffered 2D indexing.
    # Bound the extra index storage on large inputs.
    if len(i) <= 100_000:
        d = shift.shape[1]
        i = (i[:, None] * d + np.arange(d)).ravel()
        j = (j[:, None] * d + np.arange(d)).ravel()
        shift = shift.ravel()
        target = h.ravel()
    else:
        target = h
    for k in range(1, passes + 1):
        before = target.copy()
        np.minimum.at(target, j, before[i] + radius - shift)
        np.minimum.at(target, i, before[j] + radius + shift)
        if np.array_equal(before, target):
            break
    if verify(n, bonds, limit, h, parity=parity):
        return h, k
    return None, k


def _two_ok(n, rows, m, work=2_000_000):
    return _cover_ok(n, rows, m, True, work)


def _cover_ok(n, rows, m, parity, work=2_000_000):
    # Apart from the even/odd tag, retain the actual image reached first.
    # On an odd last layer only compare against an already shorter path.
    if n > 100_000 or len(rows) > 500_000:
        return False
    adj = [[] for _ in range(n)]
    starts = set()
    for i, j, x, y, z in rows.tolist():
        adj[i].append((j, x, y, z))
        adj[j].append((i, -x, -y, -z))
        if x or y or z:
            starts.add(min(i, j))
    for start in starts:
        seen = {(start, 0): (0, 0, 0)}
        front = [(start, 0, 0, 0)]
        for step in range(1, (m + 1) // 2 + 1):
            following = []
            for i, x, y, z in front:
                work -= len(adj[i])
                if work < 0:
                    return False
                for j, r, s, t in adj[i]:
                    a, b, c = x + r, y + s, z + t
                    label = j, (a + b + c) % 2 if parity else 0
                    if label in seen:
                        if seen[label] != (a, b, c):
                            return False
                    elif 2 * step <= m:
                        seen[label] = (a, b, c)
                        following.append((j, a, b, c))
            front = following
    return True
