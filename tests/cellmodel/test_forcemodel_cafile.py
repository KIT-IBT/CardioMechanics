"""ForceModelTest -CaFile: a one-beat Ca_i table (uM, 1 ms samples) replayed every beat."""
import re
import subprocess
from pathlib import Path

import numpy as np

from helpers.compare import read_trace

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "electrophysiology" / "data"


def _coppini_table():
    """The built-in -CaCoppini table, read from CellModel.h."""
    src = (REPO_ROOT / "electrophysiology" / "src" / "CellModel" / "CellModel.h").read_text()
    block = src[src.index("tempCaTransient[] ="):]
    block = block[:block.index("};")]
    return [float(x) for x in re.findall(r"\d+\.\d+", block)]


def _force_model_test(binary, env, cwd, name, ca_args, tend):
    out = cwd / f"{name}.txt"
    proc = subprocess.run(
        [str(a) for a in [binary("ForceModelTest"), "-fvfile", DATA_DIR / "Land17.fv", *ca_args,
                          "-tend", tend, "-tinc", "1e-5", "-toutinc", "10", "-outfile", out]],
        cwd=str(cwd), env=env, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]
    names, data = read_trace(out)
    return data[:, names.index("t")], data[:, names.index("Ca_i")], data[:, names.index("Ta")]


def test_cafile_with_the_coppini_table_reproduces_cacoppini(binary, cm_env, tmp_path):
    table = tmp_path / "coppini.txt"
    table.write_text("\n".join(f"{c}" for c in _coppini_table()) + "\n")
    _, ca_ref, ta_ref = _force_model_test(binary, cm_env, tmp_path, "builtin", ["-CaCoppini"], "0.9")
    _, ca, ta = _force_model_test(binary, cm_env, tmp_path, "file", ["-CaFile", table], "0.9")
    np.testing.assert_array_equal(ca, ca_ref)
    np.testing.assert_allclose(ta, ta_ref, rtol=1e-12, atol=0)


def test_cafile_is_replayed_every_beat(binary, cm_env, tmp_path):
    # 250 samples = a 0.25 s beat: a ramp 0.1 -> 0.6 uM
    samples = [0.1 + 0.5 * i / 249 for i in range(250)]
    table = tmp_path / "ramp.txt"
    table.write_text("\n".join(f"{c:.6f}" for c in samples) + "\n")
    t, ca, _ = _force_model_test(binary, cm_env, tmp_path, "ramp", ["-CaFile", table], "1.0")
    beat = np.isclose(t % 0.25, 0.1, atol=1e-6)  # 100 ms into every beat
    assert beat.sum() == 4
    np.testing.assert_allclose(ca[beat], samples[100], rtol=0, atol=1e-6)
