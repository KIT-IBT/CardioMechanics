"""Behaviour of single-cell models after the study-preparation fixes (CellModelTest)."""
from pathlib import Path

import pytest

from helpers.compare import read_trace
from helpers.run import run_binary

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "electrophysiology" / "data"


def _run(binary, env, tmp_path, evfile, tend, tinc="1e-5"):
    outfile = tmp_path / "trace.txt"
    run_binary(binary("CellModelTest"),
               ["-evfile", evfile, "-tend", tend, "-tinc", tinc, "-toutinc", "100",
                "-outfile", outfile],
               cwd=tmp_path, env=env)
    return read_trace(outfile)


def _ev_with(source, key, value, dest):
    """Copy a .ev file with `key` set to `value` (key must already be present)."""
    lines = source.read_text().splitlines()
    hits = [i for i, l in enumerate(lines) if l.split()[:1] == [key]]
    assert len(hits) == 1, f"{key} not found exactly once in {source}"
    lines[hits[0]] = f"{key} {value}"
    dest.write_text("\n".join(lines) + "\n")
    return dest


def _peak_cai(binary, env, tmp_path, evfile):
    names, data = _run(binary, env, tmp_path, evfile, "1.0")
    return data[:, names.index("Ca_i")].max()


def test_grandi_atrium_keeps_a_physiological_resting_potential(binary, cm_env, tmp_path):
    names, data = _run(binary, cm_env, tmp_path, DATA_DIR / "GrandiEtAlAtrium.ev", "10.0")
    t, vm_mV = data[:, 0], 1000 * data[:, names.index("V_m")]
    last_beat = (t >= 9.0) & (t < 10.0)

    assert -80.0 < vm_mV[last_beat].min() < -70.0, "diastolic Vm after 10 beats at 1 Hz"
    assert vm_mV[last_beat].max() > 0.0, "the cell still fires an action potential"


@pytest.mark.parametrize("ev,key", [("OHaraRudyIso_endo", "TnI_P_frac"),
                                    ("Tomek_endo", "fTnI_PKA"),
                                    ("CourtemancheEtAl", "fTnI_PKA")])
def test_troponin_i_phosphorylation_lowers_ionic_troponin_ca_affinity(ev, key, binary, cm_env, tmp_path):
    source = DATA_DIR / f"{ev}.ev"
    baseline = _ev_with(source, key, "0.0031", tmp_path / "base.ev")
    phosphorylated = _ev_with(source, key, "1.0", tmp_path / "pka.ev")

    peak_base = _peak_cai(binary, cm_env, tmp_path, baseline)
    peak_pka = _peak_cai(binary, cm_env, tmp_path, phosphorylated)

    # Ca_T50 rises 1.45x: troponin binds less Ca2+, so free Ca2+ peaks higher.
    assert peak_pka > 1.02 * peak_base


@pytest.mark.parametrize("ev", ["Tomek_endo", "CourtemancheEtAl"])
def test_ev_file_without_troponin_i_fraction_behaves_as_baseline(ev, binary, cm_env, tmp_path):
    source = DATA_DIR / f"{ev}.ev"
    baseline = _ev_with(source, "fTnI_PKA", "0.0031", tmp_path / "base.ev")
    lines = source.read_text().splitlines()
    kept = [l for l in lines if l.split()[:1] != ["fTnI_PKA"]]
    kept[2] = str(int(kept[2]) - 1)  # third line holds the parameter count
    legacy = tmp_path / "legacy.ev"
    legacy.write_text("\n".join(kept) + "\n")

    assert _peak_cai(binary, cm_env, tmp_path, legacy) == _peak_cai(binary, cm_env, tmp_path, baseline)
