#!/usr/bin/env python3
"""
Post-process pulled Shenzhen LineShine 6D elliptical 3D+3D Helium TDSE results
and generate PRL-grade multi-panel analysis figures & JSON audit.

Usage:
  /home/marcelo-group/miniconda3/envs/lcd/bin/python scripts/analyze_6d_ellip_results.py \
      --data-dir results/lineshine_real/6d_ellip_112ch_I090
"""
import argparse
import csv
import glob
import json
import math
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HA_EV = 27.211386245988
OMEGA_400 = 0.11390838
H1_EV = OMEGA_400 * HA_EV  # 3.0996 eV


def load_csv(path):
    cols = {}
    with open(path, "r") as f:
        r = csv.DictReader(f)
        for k in r.fieldnames:
            cols[k] = []
        for row in r:
            for k, v in row.items():
                cols[k].append(float(v))
    return {k: np.array(v, dtype=float) for k, v in cols.items()}


def compute_hhg_xy(data, mult=1.0):
    t = data["t"]
    dt = float(t[1] - t[0])
    w = np.hanning(len(t))
    ax = (data["acc_x"] - np.mean(data["acc_x"])) * w * mult
    ay = (data["acc_y"] - np.mean(data["acc_y"])) * w * mult
    Ax = np.fft.rfft(ax) * dt
    Ay = np.fft.rfft(ay) * dt
    freqs_au = 2.0 * math.pi * np.fft.rfftfreq(len(t), d=dt)
    ev = freqs_au * HA_EV
    S0 = np.abs(Ax) ** 2 + np.abs(Ay) ** 2
    S1 = np.abs(Ax) ** 2 - np.abs(Ay) ** 2
    S2 = 2.0 * np.real(np.conj(Ax) * Ay)
    S3 = 2.0 * np.imag(np.conj(Ax) * Ay)
    return ev, S0, S1, S2, S3


def band_metrics(ev, S0, S1, S2, S3, emin, emax):
    m = (ev >= emin) & (ev <= emax)
    s0 = float(np.sum(S0[m]))
    if s0 <= 0.0:
        return {"yield": 0.0, "ellip": 0.0, "psi_deg": 0.0}
    s1 = float(np.sum(S1[m]))
    s2 = float(np.sum(S2[m]))
    s3 = float(np.sum(S3[m]))
    sin2chi = max(-1.0, min(1.0, s3 / s0))
    chi = 0.5 * math.asin(sin2chi)
    eps_h = math.tan(chi)
    psi_deg = 0.5 * math.degrees(math.atan2(s2, s1))
    return {"yield": s0, "ellip": eps_h, "psi_deg": psi_deg}


def parse_eps_from_name(path):
    m = re.search(r"eps(\d+)", os.path.basename(path))
    if not m:
        return None
    s = m.group(1)
    return float(s[0] + "." + s[1:])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=os.path.join(ROOT, "results", "lineshine_real", "6d_ellip_112ch_I090"))
    ap.add_argument("--out-prefix", default=os.path.join(ROOT, "figures", "fig_prl_6d_he_ellipticity"))
    args = ap.parse_args()

    full_csvs = sorted(glob.glob(os.path.join(args.data_dir, "he6d_*_full_eps*.csv")))
    sae_csvs = sorted(glob.glob(os.path.join(args.data_dir, "he1e_sae_*_eps*.csv")))
    if not full_csvs:
        raise SystemExit(f"No 6D full CSV files found in {args.data_dir}")

    records = []
    spectra = {}
    for p in full_csvs:
        eps = parse_eps_from_name(p)
        d = load_csv(p)
        jpath = p.replace(".csv", ".json")
        meta = json.load(open(jpath)) if os.path.exists(jpath) else {}
        ev, S0, S1, S2, S3 = compute_hhg_xy(d, mult=1.0)
        ser = band_metrics(ev, S0, S1, S2, S3, 35.0, 68.0)
        der = band_metrics(ev, S0, S1, S2, S3, 95.0, 155.0)
        vn_vals = d["s_vn"][d["s_vn"] >= 0.0] if "s_vn" in d else np.array([0.0])
        records.append({
            "eps": eps,
            "ser_yield": ser["yield"],
            "der_yield": der["yield"],
            "ser_ellip": ser["ellip"],
            "der_ellip": der["ellip"],
            "ser_psi_deg": ser["psi_deg"],
            "der_psi_deg": der["psi_deg"],
            "final_norm": float(meta.get("final_norm", d["norm"][-1])),
            "ion_pct": 100.0 * (1.0 - float(meta.get("final_norm", d["norm"][-1]))),
            "peak_svn": float(np.max(vn_vals)) if len(vn_vals) else 0.0,
            "final_svn": float(meta.get("final_s_vn", vn_vals[-1] if len(vn_vals) else 0.0)),
            "peak_pii": float(np.max(d["p_ii"])) if "p_ii" in d else 0.0,
        })
        spectra[eps] = (ev, S0)

    records.sort(key=lambda r: r["eps"])
    ser0 = records[0]["ser_yield"]
    der0 = records[0]["der_yield"]
    for r in records:
        r["ser_rel"] = r["ser_yield"] / max(ser0, 1e-300)
        r["der_rel"] = r["der_yield"] / max(der0, 1e-300)

    sae_recs = []
    for p in sae_csvs:
        eps = parse_eps_from_name(p)
        d = load_csv(p)
        ev, S0, S1, S2, S3 = compute_hhg_xy(d, mult=2.0)
        ser = band_metrics(ev, S0, S1, S2, S3, 35.0, 68.0)
        sae_recs.append({"eps": eps, "ser_yield": ser["yield"]})
    sae_recs.sort(key=lambda r: r["eps"])
    if sae_recs:
        s0_sae = sae_recs[0]["ser_yield"]
        for r in sae_recs:
            r["ser_rel"] = r["ser_yield"] / max(s0_sae, 1e-300)

    # Load semiclassical predictions if available
    semi_path = os.path.join(ROOT, "results", "semiclassical_2e_ellip_predictions.json")
    semi = json.load(open(semi_path)) if os.path.exists(semi_path) else None

    # Save audit JSON
    audit_path = os.path.join(args.data_dir, "ellip_6d_audit.json")
    with open(audit_path, "w") as f:
        json.dump({"records": records, "sae_records": sae_recs}, f, indent=2)

    # Generate 4-panel PRL-style figure
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=200)
    eps_arr = np.array([r["eps"] for r in records])

    # Panel (a): SER vs DER normalized ellipticity decay
    ax = axes[0, 0]
    ax.semilogy(eps_arr, [r["ser_rel"] for r in records], "o-", color="#0284c7", lw=2.2, label="6D He SER (35–68 eV)")
    ax.semilogy(eps_arr, [r["der_rel"] for r in records], "s-", color="#7c3aed", lw=2.4, label="6D He DER (95–155 eV)")
    if sae_recs:
        ax.semilogy([r["eps"] for r in sae_recs], [r["ser_rel"] for r in sae_recs],
                    "^--", color="#64748b", lw=1.6, label="3D SAE He (35–68 eV)")
    if semi:
        se = [r["eps"] for r in semi["ser"]]
        ax.semilogy(se, [r["ser_rel_yield"] for r in semi["ser"]], ":", color="#0ea5e9", lw=1.5, label="Semiclassical 1e SER")
        ax.semilogy(se, [r["c2_vee"]["rel_yield"] for r in semi["der"]], "-.", color="#d946ef", lw=1.5, label="Semiclassical 2e Case II")
    ax.set_xlabel(r"Driving ellipticity $\varepsilon$")
    ax.set_ylabel(r"Normalized HHG yield $Y(\varepsilon)/Y(0)$")
    ax.set_title("(a) 6D He SER vs DER Ellipticity Dependence")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8, loc="lower left")

    # Panel (b): 6D HHG spectra across ellipticities
    ax = axes[0, 1]
    show_eps = [e for e in [0.0, 0.1, 0.2, 0.3, 0.5] if e in spectra]
    if not show_eps:
        show_eps = sorted(spectra.keys())[:5]
    ref_peak = max(float(np.max(spectra[0.0][1][(spectra[0.0][0] >= 15) & (spectra[0.0][0] <= 75)])) if 0.0 in spectra else 1.0, 1e-30)
    colors = ["#4c1d95", "#2563eb", "#059669", "#d97706", "#dc2626"]
    for c, e in zip(colors, show_eps):
        ev, S0 = spectra[e]
        m = (ev >= 10) & (ev <= 200)
        ax.semilogy(ev[m], np.maximum(S0[m] / ref_peak, 1e-16), lw=1.3, color=c, label=rf"$\varepsilon={e:.2f}$")
    ax.axvline(71.7, color="#0284c7", ls="--", lw=1.0, alpha=0.7)
    ax.axvline(160.0, color="#7c3aed", ls="--", lw=1.0, alpha=0.7)
    ax.set_xlim(10, 200)
    ax.set_ylim(1e-15, 3)
    ax.set_xlabel("Photon energy (eV)")
    ax.set_ylabel("Normalized 6D HHG power")
    ax.set_title("(b) Full 6D He Elliptical HHG Spectra")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8, loc="upper right")

    # Panel (c): Harmonic ellipticity & rotation angle (SER vs DER)
    ax = axes[1, 0]
    ax.plot(eps_arr, [r["ser_ellip"] for r in records], "o-", color="#0284c7", lw=2.0, label=r"SER $\varepsilon_H$ (35–68 eV)")
    ax.plot(eps_arr, [r["der_ellip"] for r in records], "s-", color="#7c3aed", lw=2.2, label=r"DER $\varepsilon_H$ (95–155 eV)")
    ax.plot(eps_arr, eps_arr, "k:", lw=1.1, alpha=0.6, label=r"$\varepsilon_H = \varepsilon$")
    ax.set_xlabel(r"Driving ellipticity $\varepsilon$")
    ax.set_ylabel(r"Emitted harmonic ellipticity $\varepsilon_H$")
    ax.set_title("(c) Polarization State of SER vs DER Emission")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8)

    # Panel (d): 6D Entanglement S_vN & Double-Continuum P_II vs Ellipticity
    ax = axes[1, 1]
    ax.plot(eps_arr, [r["peak_svn"] for r in records], "o-", color="#c026d3", lw=2.2, label=r"Peak $S_{\mathrm{vN}}(\varepsilon)$")
    ax.plot(eps_arr, [r["final_svn"] for r in records], "s--", color="#7c3aed", lw=1.8, label=r"Final $S_{\mathrm{vN}}(\varepsilon)$")
    ax.set_xlabel(r"Driving ellipticity $\varepsilon$")
    ax.set_ylabel(r"3D von Neumann entanglement $S_{\mathrm{vN}}$", color="#7c3aed")
    ax.set_title("(d) Two-Electron Entanglement & Ionization vs Ellipticity")
    ax.grid(True, alpha=0.25)
    ax2 = ax.twinx()
    ax2.plot(eps_arr, [r["ion_pct"] for r in records], "^:", color="#ea580c", lw=1.8, label="Total ionization (%)")
    ax2.set_ylabel("Total ionization (%)", color="#ea580c")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper right")

    fig.tight_layout()
    os.makedirs(os.path.dirname(args.out_prefix), exist_ok=True)
    fig.savefig(args.out_prefix + ".pdf")
    fig.savefig(args.out_prefix + ".png", dpi=200)
    print(f"Saved audit -> {audit_path}")
    print(f"Saved figure -> {args.out_prefix}.{{pdf,png}}")


if __name__ == "__main__":
    main()
