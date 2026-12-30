"""Reproduce the silicon example offline from an unrelated working directory."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "examples" / "frame2490.py"


def run(folder, *args):
    return subprocess.run(
        [sys.executable, "-X", "utf8", str(SCRIPT), *args],
        cwd=folder,
        encoding="utf-8",
        capture_output=True,
        timeout=60,
    )


def test_silicon(tmp_path):
    result = run(tmp_path)
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    expected = [4, 42, 471, 699, 486, 160, 45, 9, 0, 0, 0, 0]
    for label, last in [
        ("Labels only", 79),
        ("Double x", 50),
        ("Parity", 0),
        ("Periodic", 0),
    ]:
        row = next(line for line in lines if line.startswith(f"{label:12} "))
        assert list(map(int, row[len(label) :].split())) == expected + [last]
    summary = " ".join(result.stdout.split())
    assert "automatic 64 width 8 minimum 2" in summary
    assert "6 bonds atom 732 ends at atom 732 in cell (0, 0, 0)" in summary
    assert "15 bonds atom 732 ends at atom 732 in cell (1, 0, 0)" in summary
    assert "First false rings at 15 bonds x 29 y 35 z 15" in summary
    assert "12030 integer checks 15 × 3 < 2 × 23" in summary
    assert "atom 9 ends at atom 9 in cell (1, -1, 0)" in result.stdout
    assert "21 4 (x + z, y + z) mod 2" in summary
    assert "No 21-bond histogram." in summary
    assert lines[-1] == (
        "(0, 0, 1) (0, 1, 0) (1, 0, 0) (0, 1, -1) "
        "(1, -1, 0) (1, 0, -1) (1, 0, 1) (1, 1, 0)"
    )


def test_wire(tmp_path):
    result = run(tmp_path, "--wire")
    assert result.returncode == 0, result.stderr
    assert "labels only 1    parity 0    periodic 0" in result.stdout


def test_reject_partial_deposit(tmp_path):
    wrong = tmp_path / "1000-atoms.xyz"
    wrong.write_bytes(b"1000\n")
    result = run(tmp_path, "--xyz", str(wrong))
    assert result.returncode != 0
    assert "Wrong SHA-256" in result.stderr
    assert not result.stdout
