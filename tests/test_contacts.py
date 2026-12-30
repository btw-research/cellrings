"""Check the floating-point graph against the exact input to the Lean generator."""

from examples import frame2490 as example
from formal import frame2490 as formal


def test_exact_contacts():
    side, positions, rows = formal.graph(example.EXCERPT)
    xyz, length = example.frame(example.EXCERPT.read_bytes())
    assert side / formal.UNIT == length
    assert len(positions) == len(xyz) == 1000
    expected = [[i, j, *shift] for (i, j), shift in rows.items()]
    assert example.contacts(xyz, length).tolist() == expected
