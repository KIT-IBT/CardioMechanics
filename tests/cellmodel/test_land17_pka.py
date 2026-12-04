"""β-adrenergic myofilament inputs (fTnI_PKA, fMyBPC_PKA) of the CellModelTest Land17."""
import subprocess
from pathlib import Path

import numpy as np
import pytest

from helpers.compare import read_trace

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "electrophysiology" / "data"

HIGH_PKA = 0.83  # fTnI at the top of the ISO schedule


def _fv_with(dest, **values):
    """Copy Land17.fv with the given keys set (added if absent; count line fixed)."""
    lines = (DATA_DIR / "Land17.fv").read_text().splitlines()
    for key, value in values.items():
        idx = [i for i, l in enumerate(lines) if l.split()[:1] == [key]]
        if idx:
            lines[idx[0]] = f"{key} {value}"
        else:
            lines.append(f"{key} {value}")
            lines[2] = str(int(lines[2]) + 1)  # third line holds the parameter count
    dest.write_text("\n".join(lines) + "\n")
    return dest


def _run(binary, env, cwd, args):
    proc = subprocess.run(
        [str(a) for a in args], cwd=str(cwd), env=env,
        capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]


def _coupled_ta(binary, env, tmp_path, name, **pka):
    """Ta(t) of one 1 Hz beat of ORd endo + Land17 with the given PKA fractions."""
    fv = _fv_with(tmp_path / f"{name}.fv", **pka)
    out = tmp_path / f"{name}.txt"
    _run(binary, env, tmp_path, [
        binary("CellModelTest"), "-evfile", DATA_DIR / "OHaraRudy_endo.ev", "-fvfile", fv,
        "-tend", "1.0", "-tinc", "1e-5", "-toutinc", "100", "-outfile", out,
    ])
    names, data = read_trace(out)
    return data[:, names.index("t")], data[:, names.index("Ta")]


def test_high_tni_pka_lowers_peak_tension(binary, cm_env, tmp_path):
    _, ta_base = _coupled_ta(binary, cm_env, tmp_path, "base", fTnI_PKA=0.0031, fMyBPC_PKA=0)
    _, ta_tni = _coupled_ta(binary, cm_env, tmp_path, "tni", fTnI_PKA=HIGH_PKA, fMyBPC_PKA=0)

    # Ca50 x ~1.37 at 0.83: same CaT, less troponin bound -> clearly lower twitch
    assert ta_tni.max() < 0.8 * ta_base.max()


def _const_ca_ta(binary, env, tmp_path, name, ca=1.0, tend="0.3", **pka):
    """Ta(t) of Land17 alone (ForceModelTest) activated by a constant Ca_i step."""
    fv = _fv_with(tmp_path / f"{name}.fv", **pka)
    out = tmp_path / f"{name}_ca.txt"
    _run(binary, env, tmp_path, [
        binary("ForceModelTest"), "-fvfile", fv, "-CaConst", ca,
        "-tend", tend, "-tinc", "1e-5", "-toutinc", "10", "-outfile", out,
    ])
    names, data = read_trace(out)
    return data[:, names.index("t")], data[:, names.index("Ta")]


def _time_to_half(t, ta):
    return t[np.argmax(ta >= 0.5 * ta[-1])]


def test_high_mybpc_pka_raises_force_and_speeds_activation(binary, cm_env, tmp_path):
    _, ta_base = _coupled_ta(binary, cm_env, tmp_path, "base", fTnI_PKA=0.0031, fMyBPC_PKA=0)
    _, ta_mybpc = _coupled_ta(binary, cm_env, tmp_path, "mybpc", fTnI_PKA=0.0031, fMyBPC_PKA=HIGH_PKA)
    # force x (1 + 0.26 f) ~ x1.22, and faster attachment raises occupancy further
    assert ta_mybpc.max() > 1.2 * ta_base.max()

    # kws, kuw x (1 + f/2): tension approaches its plateau sooner after a Ca step
    t, ta_base = _const_ca_ta(binary, cm_env, tmp_path, "base", fTnI_PKA=0.0031, fMyBPC_PKA=0)
    _, ta_mybpc = _const_ca_ta(binary, cm_env, tmp_path, "mybpc", fTnI_PKA=0.0031, fMyBPC_PKA=HIGH_PKA)
    assert _time_to_half(t, ta_mybpc) < 0.95 * _time_to_half(t, ta_base)


def _mechanics_land17_ta(t_out, ca, fTnI_PKA, fMyBPC_PKA, dt=0.01):
    """Ta(t_out) of mechanics/src/CBTensionModel/CBTensionModelLand17.cpp
    (CalcActiveTension) at its XML defaults, lambda 1, no velocity, constant Cai.

    Independent port: rates are taken in the mechanics parametrisation (kws, kuw
    given directly), not the CellModelTest one (mu, nu), and forward Euler in ms.
    """
    TRPNn, TRPNk, Ca50, ku, nTM, TRPN50 = 2.0, 0.1, 0.805, 1.0, 5.0, 0.35
    kuw, kws, rs, rw, phi, Aeff, beta0, Tref, xi = 0.182, 0.012, 0.25, 0.5, 2.23, 25.0, 2.3, 120.0, 1.0
    kws = xi * kws
    kwu = kuw * (1.0 / rw - 1.0) - kws
    ksu = kws * rw * (1.0 / rs - 1.0)
    XSSS, XWSS = rs * 0.5, (1.0 - rs) * rw * 0.5
    ktm_block = ku * TRPN50 ** nTM * 0.5 / (0.5 - XSSS - XWSS)

    lambda_m = 1.0
    h = max(0.0, 1.0 + beta0 * (lambda_m + min(0.87, lambda_m) - 1.87))
    ca_unbinding = 1.45 - 0.45 * (1.0 - fTnI_PKA) / (1.0 - 0.0031)
    force = 1.0 + fMyBPC_PKA * 0.26
    xb_accel = 1.0 + fMyBPC_PKA / 2
    ca50 = Ca50 * ca_unbinding  # + beta1 * (lambda_m - 1) = 0

    XS = XW = TRPN = 0.0
    Tm = 1.0
    steps = np.rint(np.asarray(t_out) * 1000.0 / dt).astype(int)
    ta_out, step = [], 0
    for target in steps:
        while step <= target:  # the sample at t has taken t/dt + 1 steps
            XU = (1.0 - Tm) - XW - XS
            xb_ws, xb_uw = kws * XW * xb_accel, kuw * XU * xb_accel
            XS, XW = XS + dt * (xb_ws - ksu * XS), XW + dt * (xb_uw - kwu * XW - xb_ws)
            TRPN = TRPN + dt * TRPNk * ((ca / ca50) ** TRPNn * (1.0 - TRPN) - TRPN)
            trpn_np = min(100.0, TRPN ** (-nTM / 2.0)) if TRPN > 0 else 100.0
            Tm = Tm + dt * (ktm_block * trpn_np * XU - ku * TRPN ** (nTM / 2.0) * Tm)
            step += 1
        ta_out.append(max(0.0, force * h * (Tref / rs) * XS))
    return np.array(ta_out)


@pytest.mark.parametrize("fTnI,fMyBPC", [(0.0031, 0.0), (HIGH_PKA, HIGH_PKA), (0.4, 0.9)])
def test_tension_matches_mechanics_land17(binary, cm_env, tmp_path, fTnI, fMyBPC):
    t, ta = _const_ca_ta(binary, cm_env, tmp_path, "pka", ca=1.0,
                         fTnI_PKA=fTnI, fMyBPC_PKA=fMyBPC)
    expected = _mechanics_land17_ta(t, 1.0, fTnI, fMyBPC)
    np.testing.assert_allclose(ta, expected, rtol=1e-6, atol=1e-6)
