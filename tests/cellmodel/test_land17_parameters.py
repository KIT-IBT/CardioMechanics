"""Behaviour of Land17 parameter loading in CellModelTest (ionic + Land17 coupled)."""
import subprocess
from pathlib import Path

import numpy as np
import pytest

from helpers.compare import read_trace

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "electrophysiology" / "data"


def _run_coupled(binary, env, tmp_path, fvfile, ev="CourtemancheEtAl", tend="0.05"):
    outfile = tmp_path / "trace.txt"
    args = [
        binary("CellModelTest"),
        "-evfile", DATA_DIR / f"{ev}.ev",
        "-fvfile", fvfile,
        "-tend", tend, "-tinc", "1e-5", "-toutinc", "500",
        "-outfile", outfile,
    ]
    proc = subprocess.run(
        [str(a) for a in args], cwd=str(tmp_path), env=env,
        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300,
    )
    return proc, outfile


def _fv_without(source, key, dest):
    """Copy a .fv file, dropping the line that defines `key` and fixing the count."""
    lines = source.read_text().splitlines()
    kept = [l for l in lines if l.split()[:1] != [key]]
    assert len(kept) == len(lines) - 1, f"{key} not found exactly once in {source}"
    kept[2] = str(int(kept[2]) - 1)  # third line holds the parameter count
    dest.write_text("\n".join(kept) + "\n")
    return dest


def test_missing_land17_parameter_stops_the_run(binary, cm_env, tmp_path):
    fv = _fv_without(DATA_DIR / "Land17.fv", "xi", tmp_path / "Land17_no_xi.fv")

    proc, _ = _run_coupled(binary, cm_env, tmp_path, fv)

    assert proc.returncode != 0, "run with a missing Land17 parameter should fail"
    assert "parameter 'xi' not found" in proc.stderr


def test_courtemanche_with_atrial_land17_gives_finite_tension(binary, cm_env, tmp_path):
    proc, outfile = _run_coupled(binary, cm_env, tmp_path, DATA_DIR / "Land17Atrial.fv", tend="1.0")
    assert proc.returncode == 0, proc.stderr[-2000:]

    names, data = read_trace(outfile)
    ta = data[:, names.index("Ta")]

    assert np.all(np.isfinite(ta)), "atrial Land17 tension must be finite"
    assert ta.max() > 1.0, "atrial twitch should develop tension (kPa)"
    assert ta.min() >= 0.0


@pytest.mark.parametrize("key", ["fTnI_PKA", "fMyBPC_PKA"])
def test_missing_pka_fraction_stops_the_run(binary, cm_env, tmp_path, key):
    fv = _fv_without(DATA_DIR / "Land17.fv", key, tmp_path / f"Land17_no_{key}.fv")

    proc, _ = _run_coupled(binary, cm_env, tmp_path, fv)

    assert proc.returncode != 0, f"run without {key} should fail"
    assert f"parameter '{key}' not found" in proc.stderr
