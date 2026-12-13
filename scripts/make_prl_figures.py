#!/usr/bin/env python3
"""
Generate publication-grade APS Physical Review Letters (PRL) vector PDF & 220-dpi PNG
figures and exact word-count / numerical audit JSON for full-dimensional 6D velocity-gauge
elliptically polarized high-harmonic generation in Helium.

Incorporates all 3 Shenzhen LineShine 6D HPC waves:
  - Wave 1: Complete 11-point dense 112ch 6D velocity-gauge scan (eps = 0.00..0.50)
            + identical-grid uncorrelated V_ee=0 6D controls (eps = 0.00, 0.20, 0.45)
  - Wave 2: Monopole-only K_max=0 6D lateral-repulsion controls (eps = 0.00, 0.20, 0.30)
            + Nyquist-free 52ch Nr=512 dt=0.005 (lmax=4, Lmax=6, Kmax=8) linear check
  - Wave 3: 58.8M-unknown 293ch (lmax=4, Lmax=6, Mmax=6, Kmax=8, dt=0.005) full-6D
            elliptical convergence benchmarks (eps = 0.00, 0.20)
  - Read-only 11-point 3D Tong-Lin SAE Mode 44 benchmark

Owned outputs:
  - paper/figures/fig1_spectra.{pdf,png}
  - paper/figures/fig2_cooperative_law.{pdf,png}
  - paper/figures/fig3_entanglement.{pdf,png}
  - paper/figures/prl_metrics_summary.json

Usage:
  /home/marcelo-group/miniconda3/envs/lcd/bin/python scripts/make_prl_figures.py
"""
import argparse
import glob
import json
import math
import os
import re
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Fundamental atomic units & laser parameters (400 nm, I = 0.90e15 W/cm^2)
HA_EV = 27.211386245988
AU_TIME_FS = 0.024188843265857
OMEGA_400 = 0.1139083788875
E0_400 = 0.160141
H1_EV = OMEGA_400 * HA_EV                      # 3.09960489 eV
UP_AU = (E0_400 ** 2) / (4.0 * OMEGA_400 ** 2)
UP_EV = UP_AU * HA_EV                          # 13.4457306 eV
IP1_EV = 0.90357 * HA_EV                       # 24.58739 eV (He I_p1)
IP2_EV = 2.00000 * HA_EV                       # 54.42277 eV (He+ I_p2)
CUTOFF_SER_EV = IP1_EV + 3.17 * UP_EV          # 67.21 eV
CUTOFF_HEP_EV = IP2_EV + 3.17 * UP_EV          # 97.05 eV
T0_AU = 2.0 * math.pi / OMEGA_400              # 55.1600 a.u. (1.334 fs)


def configure_prl_style():
    """Configure APS Physical Review Letters STIX/Times serif typography."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["STIXGeneral", "Nimbus Roman", "Liberation Serif", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.labelsize": 8.5,
        "axes.titlesize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 6.8,
        "axes.linewidth": 0.7,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.6,
        "ytick.minor.size": 1.6,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "lines.linewidth": 1.2,
        "savefig.pad_inches": 0.0,
    })


def load_csv_fast(path):
    """Fast numpy loader for 6D/1e TDSE trace files."""
    with open(path, "r") as f:
        header = f.readline().strip().split(",")
    arr = np.loadtxt(path, delimiter=",", skiprows=1, dtype=float)
    if arr.ndim == 1:
        arr = arr[None, :]
    return {k: arr[:, i] for i, k in enumerate(header)}


def parse_eps(path):
    m = re.search(r"eps(\d+)", os.path.basename(path))
    if not m:
        return None
    s = m.group(1)
    return float(s[0] + "." + s[1:])


def compute_hhg_xy(data, mult=1.0):
    t = data["t"]
    dt = float(t[1] - t[0])
    w = np.hanning(len(t))
    nfft = 1 << (len(t) - 1).bit_length()
    ax = (data["acc_x"] - np.mean(data["acc_x"])) * w * mult
    ay = (data["acc_y"] - np.mean(data["acc_y"])) * w * mult
    Ax = np.fft.rfft(ax, n=nfft) * dt
    Ay = np.fft.rfft(ay, n=nfft) * dt
    freqs_au = 2.0 * math.pi * np.fft.rfftfreq(nfft, d=dt)
    ev = freqs_au * HA_EV
    S0 = np.abs(Ax) ** 2 + np.abs(Ay) ** 2
    S1 = np.abs(Ax) ** 2 - np.abs(Ay) ** 2
    S2 = 2.0 * np.real(Ax * np.conj(Ay))
    S3 = 2.0 * np.imag(Ax * np.conj(Ay))
    return ev, S0, S1, S2, S3


def compute_hhg_linz(data, mult=1.0):
    t = data["t"]
    dt = float(t[1] - t[0])
    w = np.hanning(len(t))
    nfft = 1 << (len(t) - 1).bit_length()
    az = (data["acc_z"] - np.mean(data["acc_z"])) * w * mult
    Az = np.fft.rfft(az, n=nfft) * dt
    freqs_au = 2.0 * math.pi * np.fft.rfftfreq(nfft, d=dt)
    ev = freqs_au * HA_EV
    S0 = np.abs(Az) ** 2
    return ev, S0


def harmonic_metrics(ev, S0, S1, S2, S3, hn, half_w=0.45):
    h = ev / H1_EV
    m = np.abs(h - hn) <= half_w
    s0 = float(np.trapezoid(S0[m], h[m]))
    if s0 <= 0.0:
        return {"yield": 0.0, "s3_norm": 0.0, "abs_s3_norm": 0.0, "ellip": 0.0, "psi_deg": 0.0}
    s1 = float(np.trapezoid(S1[m], h[m]))
    s2 = float(np.trapezoid(S2[m], h[m]))
    s3 = float(np.trapezoid(S3[m], h[m]))
    s3n = max(-1.0, min(1.0, s3 / s0))
    eps_h = math.tan(0.5 * math.asin(s3n))
    psi_deg = 0.5 * math.degrees(math.atan2(s2, s1))
    return {
        "yield": s0,
        "s3_norm": s3n,
        "abs_s3_norm": abs(s3n),
        "ellip": eps_h,
        "psi_deg": psi_deg,
    }


def band_yield(ev, S0, emin, emax):
    m = (ev >= emin) & (ev <= emax)
    return float(np.trapezoid(S0[m], ev[m]))


def band_median(ev, S0, emin, emax):
    m = (ev >= emin) & (ev <= emax)
    return float(np.median(S0[m]))


def fit_gaussian_alpha(eps_arr, y_norm, max_eps=0.305):
    e = np.array(eps_arr, dtype=float)
    y = np.maximum(np.array(y_norm, dtype=float), 1e-300)
    m = (e > 0.0) & (e <= max_eps)
    e2 = e[m] ** 2
    ly = np.log(y[m])
    alpha = float(-np.sum(e2 * ly) / max(np.sum(e2 ** 2), 1e-30))
    eps_half = math.sqrt(math.log(2.0) / max(alpha, 1e-12))
    return alpha, eps_half


def prl_word_equiv(width_in, height_in, column_span=1):
    aspect = width_in / height_in
    if column_span == 1:
        words = int(150.0 / aspect + 20.0)
    else:
        words = int(300.0 / (0.5 * aspect) + 40.0)
    return round(aspect, 6), words


def load_wave_dataset(csv_pattern, odd_harms, mult=1.0):
    """Load a set of ellipticity CSV/JSON traces and compute spectra + harmonic metrics."""
    paths = sorted(glob.glob(csv_pattern))
    dataset = {}
    for p in paths:
        eps = parse_eps(p)
        if eps is None:
            continue
        d = load_csv_fast(p)
        jpath = p.replace(".csv", ".json")
        meta = json.load(open(jpath)) if os.path.exists(jpath) else {}
        ev, S0, S1, S2, S3 = compute_hhg_xy(d, mult=mult)
        harms = {hn: harmonic_metrics(ev, S0, S1, S2, S3, hn) for hn in odd_harms}
        vn_mask = d["s_vn"] >= 0.0 if "s_vn" in d else np.zeros(len(d["t"]), dtype=bool)
        vn_t = d["t"][vn_mask] if np.any(vn_mask) else np.array([0.0])
        vn_vals = d["s_vn"][vn_mask] if np.any(vn_mask) else np.array([0.0])
        final_norm = float(meta.get("final_norm", d["norm"][-1] if "norm" in d else 1.0))
        pulse_mask = d["t"] > T0_AU if "t" in d else np.ones(1, dtype=bool)
        pulse_peak_pii = float(np.max(d["p_ii"][pulse_mask])) if ("p_ii" in d and np.any(pulse_mask)) else 0.0
        dataset[eps] = {
            "eps": eps,
            "path": p,
            "meta": meta,
            "raw": d,
            "ev": ev,
            "S0": S0,
            "S1": S1,
            "S2": S2,
            "S3": S3,
            "harms": harms,
            "vn_t": vn_t,
            "vn_vals": vn_vals,
            "gs_svn": float(vn_vals[0]),
            "peak_svn": float(np.max(vn_vals)),
            "final_svn": float(meta.get("final_s_vn", vn_vals[-1])),
            "delta_svn": float(np.max(vn_vals) - vn_vals[0]),
            "peak_pii": float(np.max(d["p_ii"])) if "p_ii" in d else 0.0,
            "pulse_peak_pii": pulse_peak_pii,
            "final_pii": float(meta.get("final_p_ii", d["p_ii"][-1] if "p_ii" in d else 0.0)),
            "final_pbi": float(meta.get("final_p_bi", d["p_bi"][-1] if "p_bi" in d else 0.0)),
            "final_norm": final_norm,
            "ion_frac": 1.0 - final_norm,
            "ion_pct": 100.0 * (1.0 - final_norm),
            "ser_band_55_75": band_yield(ev, S0, 55.0, 75.0),
            "der_band_95_155": band_yield(ev, S0, 95.0, 155.0),
            "der_band_100_155": band_yield(ev, S0, 100.0, 155.0),
            "der_band_125_155": band_yield(ev, S0, 125.0, 155.0),
            "der_med_100_140": band_median(ev, S0, 100.0, 140.0),
            "der_med_125_155": band_median(ev, S0, 125.0, 155.0),
        }
    return dataset


def make_fig1_spectra(full_ds, vee0_ds, out_dir):
    """
    Fig. 1 (PRL single-column: 3.375 in x 2.55 in):
    Full 6D velocity-gauge HHG spectra S0(E) (15-185 eV) across 5 representative
    ellipticities (0.00, 0.10, 0.20, 0.30, 0.50) alongside identical-grid V_ee=0
    controls (eps=0.00, 0.20), shading SER cutoff (55-72 eV) and correlated 2e DER
    plateau (100-155 eV, ~1.2e5x above V_ee=0), marking classical SER (67.2 eV)
    and He+ 1e (97.0 eV) cutoffs. Kept ultra-clean (7 curves total).
    """
    w_in, h_in = 3.375, 2.55
    fig = plt.figure(figsize=(w_in, h_in))
    ax = fig.add_axes([0.175, 0.165, 0.790, 0.695])

    ev0 = full_ds[0.0]["ev"]
    s0_0 = full_ds[0.0]["S0"]
    ref_peak = float(np.max(s0_0[(ev0 >= 15.0) & (ev0 <= 80.0)]))

    # Shaded physical regimes
    ax.axvspan(55.0, 72.0, color="#e0f2fe", alpha=0.85, zorder=0, lw=0)
    ax.axvspan(100.0, 155.0, color="#f3e8ff", alpha=0.75, zorder=0, lw=0)

    # Classical 1e cutoffs
    ax.axvline(CUTOFF_SER_EV, color="#0369a1", ls="--", lw=0.85, zorder=2, alpha=0.9)
    ax.axvline(CUTOFF_HEP_EV, color="#475569", ls="-.", lw=0.85, zorder=2, alpha=0.9)

    # Identical-grid uncorrelated V_ee=0 controls (eps=0.00, 0.20)
    if 0.0 in vee0_ds:
        ev, sv = vee0_ds[0.0]["ev"], vee0_ds[0.0]["S0"]
        m = (ev >= 15.0) & (ev <= 185.0)
        ax.semilogy(ev[m], np.maximum(sv[m] / ref_peak, 1e-21),
                    ls="--", lw=0.9, color="#475569", alpha=0.92, zorder=3,
                    label=r"$V_{ee}\!=\!0$ ($\varepsilon\!=\!0$)")
    if 0.20 in vee0_ds:
        ev, sv = vee0_ds[0.20]["ev"], vee0_ds[0.20]["S0"]
        m = (ev >= 15.0) & (ev <= 185.0)
        ax.semilogy(ev[m], np.maximum(sv[m] / ref_peak, 1e-21),
                    ls=":", lw=0.95, color="#0f172a", alpha=0.88, zorder=3,
                    label=r"$V_{ee}\!=\!0$ ($\varepsilon\!=\!0.20$)")

    # 5 representative Full correlated 6D V_ee=1 spectra across the scan
    palette = {
        0.00: "#1e1b4b",
        0.10: "#0284c7",
        0.20: "#0d9488",
        0.30: "#d97706",
        0.45: "#dc2626",
        0.50: "#dc2626",
    }
    eps_keys = sorted(full_ds.keys())
    target_set = {0, 10, 20, 30, 50} if 0.50 in full_ds else {0, 10, 20, 30, 45}
    plot_eps = eps_keys if len(eps_keys) <= 5 else [e for e in eps_keys if round(e * 100) in target_set]

    for i, e in enumerate(plot_eps):
        ev, s0 = full_ds[e]["ev"], full_ds[e]["S0"]
        m = (ev >= 15.0) & (ev <= 185.0)
        c = palette.get(round(e, 2), plt.cm.plasma(i / max(len(plot_eps) - 1, 1)))
        lw = 1.05 if e == 0.0 else 0.85
        lbl = rf"$\varepsilon\!=\!{e:.2f}$"
        ax.semilogy(ev[m], np.maximum(s0[m] / ref_peak, 1e-21),
                    lw=lw, color=c, alpha=0.95, zorder=4 + i * 0.1, label=lbl)

    # Annotations for SER, He+ cutoffs, and ~1.2e5x DER correlation enhancement
    ax.text(59.8, 2.8, "SER", fontsize=6.8, color="#0369a1", ha="center", va="center", fontweight="bold")
    ax.text(65.6, 2.2e-18, "67.2 eV", fontsize=6.5, color="#0369a1", rotation=90,
            ha="right", va="bottom")
    ax.text(95.4, 2.2e-18, r"$\mathrm{He}^+$ 97.0 eV", fontsize=6.5, color="#334155", rotation=90,
            ha="right", va="bottom")
    ax.text(127.5, 1.4e-7, "Correlated 2e DER", fontsize=6.9, color="#5b21b6",
            ha="center", va="bottom", fontweight="bold")

    if 0.0 in vee0_ds:
        ax.annotate("", xy=(140.0, 2.2e-11), xytext=(140.0, 1.8e-16),
                    arrowprops=dict(arrowstyle="<->", color="#5b21b6", lw=0.95, shrinkA=0, shrinkB=0),
                    zorder=8)
        ax.annotate(r"$\sim\!1.2\!\times\!10^5\times$" + "\n" + r"over $V_{ee}\!=\!0$",
                    xy=(140.5, 1.5e-13), xytext=(163.5, 3.0e-10),
                    fontsize=6.3, color="#5b21b6", ha="center", va="center",
                    arrowprops=dict(arrowstyle="->", color="#5b21b6", lw=0.65, shrinkB=2),
                    zorder=9)

    ax.set_xlim(15.0, 185.0)
    ax.set_ylim(1e-19, 12.0)
    ax.set_xlabel(r"Photon energy $E$ (eV)", labelpad=2.5)
    ax.set_ylabel(r"Normalized HHG power $S_0(E)$", labelpad=2.5)
    ax.xaxis.set_major_locator(mticker.MultipleLocator(25))
    ax.xaxis.set_minor_locator(mticker.MultipleLocator(5))
    ax.set_yticks([1e-18, 1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1e0])
    ax.grid(True, which="major", ls=":", lw=0.45, color="#cbd5e1", alpha=0.7)

    # Top secondary x-axis in harmonic order q = E / (hbar * omega)
    ax_top = ax.twiny()
    ax_top.set_xlim(15.0 / H1_EV, 185.0 / H1_EV)
    ax_top.set_xticks([11, 21, 31, 41, 51])
    ax_top.set_xticklabels(["11", "21", "31", "41", "51"])
    ax_top.xaxis.set_minor_locator(mticker.MultipleLocator(2))
    ax_top.set_xlabel(r"Harmonic order $q = E/(\hbar\omega)$", labelpad=3.0, fontsize=8.0)
    ax_top.tick_params(axis="x", direction="in", labelsize=7.2)

    ax.legend(loc="upper right", ncol=2, frameon=True, facecolor="white",
              edgecolor="#cbd5e1", framealpha=0.92, fontsize=6.3,
              handlelength=1.45, handletextpad=0.35, columnspacing=0.65,
              borderpad=0.3, labelspacing=0.22)

    pdf_path = os.path.join(out_dir, "fig1_spectra.pdf")
    png_path = os.path.join(out_dir, "fig1_spectra.png")
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=220)
    plt.close(fig)
    return w_in, h_in, pdf_path, png_path


def make_fig2_cooperative_law(full_ds, sae_ds, kmax0_ds, conv293_ds, harm_fits, kmax0_fits, alpha_ser, alpha_der, out_dir):
    """
    Fig. 2 (PRL double-column: 7.0 in x 2.75 in, 2-panel horizontal (a) and (b)):
      (a) All 11 dense points (eps=0.00..0.50) of Y(eps)/Y(0) comparing 3D SAE 1e H21,
          6D He SER H21, and 6D He DER H35, H43, H45 + K_max=0 monopole-only controls
          (H35 mid-DER alpha=45.0, H45 cutoff alpha=68.6) + 293ch 58.8M-unknown
          converged DER band anchors at eps=0.20 (125-155 eV R=0.0465, 95-155 eV R=0.0282)
          against exp(-alpha_1e eps^2) and exp(-2 alpha_1e eps^2).
      (b) Harmonic-resolved Gaussian decay rate alpha(E) (left axis) & half-width eps_1/2(E)
          (right axis) from the 11-point fits + K_max=0 multipole dissection + 293ch
          effective DER band alpha level, plus shared-x bottom sub-strip showing
          Stokes circularity |S3|/S0 at eps=0.30 and 0.45.
    """
    w_in, h_in = 7.0, 2.75
    fig = plt.figure(figsize=(w_in, h_in))

    ax_a = fig.add_axes([0.078, 0.165, 0.378, 0.770])
    ax_b = fig.add_axes([0.545, 0.435, 0.382, 0.500])
    ax_s = fig.add_axes([0.545, 0.165, 0.382, 0.235], sharex=ax_b)

    e_max = max(max(full_ds.keys()), 0.50)
    e_dense = np.linspace(0.0, e_max + 0.015, 260)

    def rel_harm(ds, hn):
        ek = sorted(ds.keys())
        y0 = ds[ek[0]]["harms"][hn]["yield"]
        return np.array(ek), np.array([ds[e]["harms"][hn]["yield"] / max(y0, 1e-300) for e in ek])

    # ---- Panel (a): 11-Point Cooperative Law + K_max=0 + 293ch Anchors ----
    ax_a.semilogy(e_dense, np.exp(-alpha_ser * e_dense ** 2), ls=":", lw=1.45, color="#0284c7",
                  label=rf"1e Gaussian $e^{{-\alpha_{{1\mathrm{{e}}}}\varepsilon^2}}$ ($\alpha_{{1\mathrm{{e}}}}\!=\!{alpha_ser:.1f}$)")
    ax_a.semilogy(e_dense, np.exp(-2.0 * alpha_ser * e_dense ** 2), ls="--", lw=1.6, color="#111827",
                  label=rf"2e cooperative $[Y_{{\mathrm{{SER}}}}]^2\!=\!e^{{-2\alpha_{{1\mathrm{{e}}}}\varepsilon^2}}$")

    if sae_ds:
        se, sy = rel_harm(sae_ds, 21)
        ax_a.semilogy(se, sy, "^--", color="#64748b", lw=1.0, ms=4.0,
                      mfc="white", mew=0.95, zorder=4,
                      label=r"3D SAE 1e H21 (65.1 eV)")

    e6, y21 = rel_harm(full_ds, 21)
    _, y35 = rel_harm(full_ds, 35)
    _, y43 = rel_harm(full_ds, 43)
    _, y45 = rel_harm(full_ds, 45)

    hf_map = {h["harmonic"]: h for h in harm_fits}
    ax_a.semilogy(e6, y21, "o-", color="#0284c7", lw=1.35, ms=4.0, zorder=6,
                  label=rf"6D SER H21 (65.1 eV, $\alpha\!=\!{hf_map[21]['alpha']:.1f}$)")
    ax_a.semilogy(e6, y35, "v-", color="#0d9488", lw=1.25, ms=4.0, zorder=5.5,
                  label=rf"6D DER H35 (108.5 eV, $\alpha\!=\!{hf_map[35]['alpha']:.1f}$)")
    ax_a.semilogy(e6, y43, "s-", color="#7c3aed", lw=1.35, ms=3.8, zorder=6,
                  label=rf"6D DER H43 (133.3 eV, $\alpha\!=\!{hf_map[43]['alpha']:.1f}$)")
    ax_a.semilogy(e6, y45, "D-", color="#be185d", lw=1.25, ms=3.5, zorder=5.8,
                  label=rf"6D DER H45 (139.5 eV, $\alpha\!=\!{hf_map[45]['alpha']:.1f}$)")

    # Overlay K_max=0 monopole-only lateral-repulsion dissection points (H35 & H45)
    if kmax0_ds and len(kmax0_ds) >= 2:
        kf_map = {h["harmonic"]: h for h in kmax0_fits}
        ek0, yk35 = rel_harm(kmax0_ds, 35)
        _, yk45 = rel_harm(kmax0_ds, 45)
        ek_dense = np.linspace(0.0, float(np.max(ek0)), 120)
        ax_a.semilogy(ek_dense, np.exp(-kf_map[35]["alpha"] * ek_dense ** 2), ":",
                      color="#0f766e", lw=1.05, zorder=6.3)
        ax_a.semilogy(ek0, yk35, "v", color="#0f766e", ls="none", ms=4.4,
                      mfc="white", mew=1.1, zorder=6.5)
        ax_a.semilogy([], [], "v:", color="#0f766e", lw=1.05, ms=4.2,
                      mfc="white", mew=1.05,
                      label=rf"$K_{{\max}}\!=\!0$ H35 ($\alpha\!=\!{kf_map[35]['alpha']:.1f}$)")
        ax_a.semilogy(ek_dense, np.exp(-kf_map[45]["alpha"] * ek_dense ** 2), ":",
                      color="#d97706", lw=1.05, zorder=6.4)
        ax_a.semilogy(ek0, yk45, "D", color="#d97706", ls="none", ms=4.0,
                      mfc="white", mew=1.1, zorder=6.6)
        ax_a.semilogy([], [], "D:", color="#d97706", lw=1.05, ms=3.8,
                      mfc="white", mew=1.05,
                      label=rf"$K_{{\max}}\!=\!0$ H45 ($\alpha\!=\!{kf_map[45]['alpha']:.1f}$)")

    # Overlay 293ch 58.8M-unknown converged DER band anchors at eps = 0.20
    if conv293_ds and 0.0 in conv293_ds and 0.20 in conv293_ds:
        r293_95 = conv293_ds[0.20]["der_band_95_155"] / conv293_ds[0.0]["der_band_95_155"]
        r293_125 = conv293_ds[0.20]["der_band_125_155"] / conv293_ds[0.0]["der_band_125_155"]
        ax_a.plot([0.20, 0.20], [r293_95, r293_125], "-", color="#991b1b", lw=1.0, zorder=7.2)
        ax_a.semilogy([0.20], [r293_125], "*", color="#fef08a", mec="#991b1b",
                      mew=0.95, ms=7.2, ls="none", zorder=7.5,
                      label=r"293ch DER ($\alpha_{\mathrm{eff}}\!=\!77$–$89$)")
        ax_a.semilogy([0.20], [r293_95], "*", color="#fde047", mec="#991b1b",
                      mew=0.95, ms=6.8, ls="none", zorder=7.5)

    ax_a.set_xlim(-0.014, e_max + 0.018)
    ax_a.set_ylim(3.5e-6, 2.4)
    ax_a.set_xlabel(r"Driving ellipticity $\varepsilon$", labelpad=2.5)
    ax_a.set_ylabel(r"Normalized harmonic yield $Y(\varepsilon)/Y(0)$", labelpad=2.5)
    ax_a.xaxis.set_major_locator(mticker.MultipleLocator(0.1))
    ax_a.xaxis.set_minor_locator(mticker.MultipleLocator(0.05))
    ax_a.yaxis.set_major_locator(mticker.LogLocator(base=10.0, numticks=8))
    ax_a.tick_params(top=True, right=True, which="both")
    ax_a.grid(True, which="major", ls=":", lw=0.45, color="#cbd5e1", alpha=0.7)
    ax_a.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1",
                framealpha=0.93, fontsize=5.55, handlelength=1.4, handletextpad=0.3,
                borderpad=0.22, labelspacing=0.135)
    ax_a.text(-0.155, 1.02, "(a)", transform=ax_a.transAxes, fontsize=9.5,
              fontweight="bold", va="top", ha="left")

    # ---- Panel (b) Upper: Harmonic-resolved alpha(E) & eps_1/2(E) + K_max=0 + 293ch ----
    ax_b.axvspan(50.0, 75.0, color="#e0f2fe", alpha=0.85, zorder=0, lw=0)
    ax_b.axvspan(100.0, 150.0, color="#f3e8ff", alpha=0.75, zorder=0, lw=0)

    ev_all = np.array([h["energy_ev"] for h in harm_fits])
    al_all = np.array([h["alpha"] for h in harm_fits])
    eh_all = np.array([h["eps_half"] for h in harm_fits])
    hn_all = np.array([h["harmonic"] for h in harm_fits])

    notch_set = {31, 37, 39, 41}
    is_notch = np.array([hn in notch_set for hn in hn_all])
    is_clean = ~is_notch

    # Reference horizontal lines
    ax_b.axhline(alpha_ser, color="#0284c7", ls="--", lw=1.05, zorder=2)
    ax_b.axhline(2.0 * alpha_ser, color="#111827", ls=":", lw=1.15, zorder=2)
    ax_b.axhline(alpha_der, color="#6d28d9", ls="-.", lw=1.0, alpha=0.8, zorder=2)

    # Full harmonic connector (subtle dotted) + clean plateau line
    ax_b.plot(ev_all, al_all, ls=":", lw=0.85, color="#8b5cf6", alpha=0.75, zorder=3)
    ser_clean = (hn_all <= 29) & is_clean
    der_clean = (hn_all >= 33) & is_clean
    ax_b.plot(ev_all[ser_clean], al_all[ser_clean], "-", lw=1.4, color="#6d28d9", zorder=4)
    ax_b.plot(ev_all[der_clean], al_all[der_clean], "-", lw=1.4, color="#6d28d9", zorder=4)

    ax_b.plot(ev_all[is_clean], al_all[is_clean], "o", color="#6d28d9", ms=4.3, zorder=5,
              label=r"$\alpha(E)$")
    ax_b.plot(ev_all[is_notch], al_all[is_notch], "o", color="#6d28d9", mfc="white",
              mew=1.15, ms=4.3, zorder=5, label=r"Notches")

    # Overlay K_max=0 clean harmonic alphas (H21, H33, H35, H43, H45, H47)
    if kmax0_fits:
        k_harms = {21, 33, 35, 43, 45, 47}
        ev_k = np.array([h["energy_ev"] for h in kmax0_fits if h["harmonic"] in k_harms])
        al_k = np.array([h["alpha"] for h in kmax0_fits if h["harmonic"] in k_harms])
        hn_k = np.array([h["harmonic"] for h in kmax0_fits if h["harmonic"] in k_harms])
        m_kder = hn_k >= 33
        ax_b.plot(ev_k[m_kder], al_k[m_kder], "--", lw=0.95, color="#d97706", alpha=0.85, zorder=4.6)
        ax_b.plot(ev_k, al_k, "D", color="#d97706", mfc="#fef3c7", mew=1.05, ms=3.7, zorder=5.4,
                  label=r"$K_{\max}\!=\!0$")

    # Overlay 293ch 125-155 eV effective DER decay rate bar + star anchor
    if conv293_ds and 0.0 in conv293_ds and 0.20 in conv293_ds:
        r293_125 = conv293_ds[0.20]["der_band_125_155"] / conv293_ds[0.0]["der_band_125_155"]
        al293_125 = -math.log(max(r293_125, 1e-300)) / (0.20 ** 2)
        ax_b.plot([129.5, 148.0], [al293_125, al293_125], "-", color="#991b1b", lw=1.1, zorder=5.6)
        ax_b.plot([139.0], [al293_125], "*", color="#fde047", mec="#991b1b", mew=0.9,
                  ms=6.4, zorder=5.8, label="293ch")

    ax_b.set_xlim(49.0, 149.5)
    ax_b.set_ylim(4.0, 94.0)
    ax_b.set_ylabel(r"Decay rate $\alpha$ ($e^{-\alpha\varepsilon^2}$)", color="#5b21b6", labelpad=2.5)
    ax_b.tick_params(axis="y", colors="#5b21b6")
    ax_b.tick_params(axis="x", labelbottom=False, top=True)
    ax_b.xaxis.set_major_locator(mticker.MultipleLocator(20))
    ax_b.xaxis.set_minor_locator(mticker.MultipleLocator(5))
    ax_b.yaxis.set_major_locator(mticker.MultipleLocator(20))
    ax_b.grid(True, which="major", ls=":", lw=0.45, color="#cbd5e1", alpha=0.7)

    # Direct clean annotations for SER and DER plateau levels in open regions
    ax_b.text(51.2, alpha_ser - 7.5, rf"$\alpha_{{\mathrm{{SER}}}}\!=\!{alpha_ser:.1f}$",
              fontsize=6.4, color="#0369a1", ha="left", va="top")
    ax_b.text(76.2, 2.0 * alpha_ser - 1.8, rf"$2\alpha_{{\mathrm{{SER}}}}\!=\!{2*alpha_ser:.1f}$",
              fontsize=6.3, color="#111827", ha="left", va="top")
    ax_b.text(76.2, alpha_der + 1.8, rf"$\alpha_{{\mathrm{{DER}}}}\!=\!{alpha_der:.1f}$",
              fontsize=6.4, color="#5b21b6", ha="left", va="bottom", fontweight="bold")
    ax_b.annotate("H37, H41\nnotches", xy=(114.7, 14.9), xytext=(94.0, 11.2),
                  fontsize=6.0, color="#475569", ha="center", va="center",
                  arrowprops=dict(arrowstyle="->", color="#64748b", lw=0.65, shrinkB=3))

    # Twin right y-axis: half-width eps_1/2(E)
    ax_b2 = ax_b.twinx()
    ax_b2.plot(ev_all, eh_all, ls=":", lw=0.75, color="#10b981", alpha=0.7, zorder=2.5)
    ax_b2.plot(ev_all[ser_clean], eh_all[ser_clean], "--", lw=1.1, color="#047857", zorder=3.5)
    ax_b2.plot(ev_all[der_clean], eh_all[der_clean], "--", lw=1.1, color="#047857", zorder=3.5)
    ax_b2.plot(ev_all[is_clean], eh_all[is_clean], "s", color="#047857", ms=3.4, zorder=4.5,
               label=r"$\varepsilon_{1/2}$")
    ax_b2.plot(ev_all[is_notch], eh_all[is_notch], "s", color="#047857", mfc="white",
               mew=1.0, ms=3.5, zorder=4.5)
    ax_b2.set_ylim(0.075, 0.258)
    ax_b2.set_ylabel(r"Half-width $\varepsilon_{1/2}$", color="#047857", labelpad=3.0)
    ax_b2.tick_params(axis="y", colors="#047857")
    ax_b2.yaxis.set_major_locator(mticker.MultipleLocator(0.04))

    h1, l1 = ax_b.get_legend_handles_labels()
    h2, l2 = ax_b2.get_legend_handles_labels()
    ax_b.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, facecolor="white",
                edgecolor="#cbd5e1", framealpha=0.92, fontsize=5.65, ncol=5,
                handlelength=0.95, handletextpad=0.22, columnspacing=0.38, borderpad=0.20)
    ax_b.text(-0.155, 1.04, "(b)", transform=ax_b.transAxes, fontsize=9.5,
              fontweight="bold", va="top", ha="left")

    # ---- Panel (b) Bottom Sub-Strip: Stokes Circularity |S3|/S0 ----
    ax_s.axvspan(50.0, 75.0, color="#e0f2fe", alpha=0.85, zorder=0, lw=0)
    ax_s.axvspan(100.0, 150.0, color="#f3e8ff", alpha=0.75, zorder=0, lw=0)
    ax_s.axhspan(0.60, 0.73, color="#fce7f3", alpha=0.65, zorder=1, lw=0)

    s3_030 = np.array([abs(h["s3_at_030"]) for h in harm_fits])
    ax_s.plot(ev_all, s3_030, "o-", color="#be185d", lw=1.25, ms=3.5, zorder=4,
              label=r"$\varepsilon\!=\!0.30$")
    if 0.45 in full_ds:
        s3_045 = np.array([full_ds[0.45]["harms"][int(hn)]["abs_s3_norm"] for hn in hn_all])
        ax_s.plot(ev_all, s3_045, "^--", color="#64748b", lw=0.85, ms=2.7,
                  mfc="white", mew=0.8, alpha=0.85, zorder=3,
                  label=r"$\varepsilon\!=\!0.45$")

    ax_s.set_ylim(0.0, 0.98)
    ax_s.set_yticks([0.0, 0.4, 0.8])
    ax_s.set_xlabel(r"Harmonic photon energy $E$ (eV)", labelpad=2.5)
    ax_s.set_ylabel(r"$|S_3|/S_0$", labelpad=4.0)
    ax_s.tick_params(top=True, right=True, which="both")
    ax_s.grid(True, which="major", ls=":", lw=0.45, color="#cbd5e1", alpha=0.7)
    ax_s.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1",
                framealpha=0.92, fontsize=5.9, ncol=1, handlelength=1.2,
                handletextpad=0.3, borderpad=0.2, labelspacing=0.15)
    ax_s.text(121.0, 0.77, "0.60–0.73", fontsize=6.0, color="#9d174d", ha="center", va="bottom")

    pdf_path = os.path.join(out_dir, "fig2_cooperative_law.pdf")
    png_path = os.path.join(out_dir, "fig2_cooperative_law.png")
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=220)
    plt.close(fig)
    return w_in, h_in, pdf_path, png_path


def make_fig3_entanglement(full_ds, conv293_ds, out_dir):
    """
    Fig. 3 (PRL single-column: 3.375 in x 3.45 in, 2-panel vertical (a) and (b)):
      (a) Time-resolved 6D von Neumann entanglement entropy S_vN(t) (upper strip)
          and double-continuum population P_II(t) (lower strip) during the 8-cycle
          pulse for eps = 0.00, 0.20, 0.45.
      (b) Complete 11-point ellipticity dependence (eps = 0.00..0.50) contrasting
          exponential collapse of peak P_II(eps)/P_II(0) (220x drop) and DER yield
          (1.3e4x integrated / 6.1e4x median drop) against resilient normalized
          driven 6D entanglement gain Delta S_vN(eps)/Delta S_vN(0) (right linear axis),
          including 58.8M-unknown 293ch converged star benchmarks at eps = 0.20
          (Delta S_vN ratio = 0.751 tracking ionization 0.791, vs P_II = 0.182 and
          DER = 0.0282 [35.5x drop]).
    """
    w_in, h_in = 3.375, 3.45
    fig = plt.figure(figsize=(w_in, h_in))

    ax_a1 = fig.add_axes([0.190, 0.730, 0.770, 0.195])
    ax_a2 = fig.add_axes([0.190, 0.520, 0.770, 0.190], sharex=ax_a1)
    ax_b = fig.add_axes([0.190, 0.112, 0.640, 0.305])

    t_env = np.linspace(0.0, 8.0, 300)
    env = np.sin(math.pi * t_env / 8.0) ** 4

    ax_a1.fill_between(t_env, 0.0595, 0.0595 + 0.0110 * env, color="#e2e8f0", alpha=0.5, zorder=0, lw=0)
    ax_a2.fill_between(t_env, 0.0, 1.62 * env, color="#e2e8f0", alpha=0.45, zorder=0, lw=0)

    gs_svn = full_ds[0.0]["gs_svn"]
    ax_a1.axhline(gs_svn, color="#64748b", ls=":", lw=0.8, zorder=1)

    trace_styles = [
        (0.00, "#1e1b4b", "o", "-", 1.25, r"$\varepsilon\!=\!0.00$"),
        (0.20, "#0d9488", "s", "-", 1.25, r"$\varepsilon\!=\!0.20$"),
        (0.45, "#dc2626", "^", "-", 1.20, r"$\varepsilon\!=\!0.45$"),
    ]
    for eps, col, mk, ls, lw, lbl in trace_styles:
        if eps not in full_ds:
            continue
        rec = full_ds[eps]
        ax_a1.plot(rec["vn_t"] / T0_AU, rec["vn_vals"], marker=mk, ls=ls, color=col,
                   lw=lw, ms=2.5, zorder=4, label=lbl)
        t_all = rec["raw"]["t"] / T0_AU
        pii_scaled = rec["raw"]["p_ii"] * 1e5
        ax_a2.plot(t_all, pii_scaled, ls=ls, color=col, lw=lw, zorder=4, label=lbl)

    ax_a1.set_xlim(0.0, 8.0)
    ax_a1.set_ylim(0.0595, 0.0718)
    ax_a1.set_yticks([0.060, 0.065, 0.070])
    ax_a1.set_ylabel(r"$S_{\mathrm{vN}}(t)$", labelpad=3.0)
    ax_a1.tick_params(axis="x", labelbottom=False, top=True)
    ax_a1.tick_params(axis="y", right=True)
    ax_a1.xaxis.set_major_locator(mticker.MultipleLocator(2.0))
    ax_a1.xaxis.set_minor_locator(mticker.MultipleLocator(0.5))
    ax_a1.grid(True, which="major", ls=":", lw=0.45, color="#cbd5e1", alpha=0.7)
    ax_a1.legend(bbox_to_anchor=(0.52, 1.03), loc="lower center", ncol=3, frameon=True,
                 facecolor="white", edgecolor="#cbd5e1", framealpha=0.95, fontsize=6.2,
                 handlelength=1.15, handletextpad=0.3, columnspacing=0.65, borderpad=0.22)
    ax_a1.text(0.22, 0.0686, "Resilient 6D\nentanglement", fontsize=6.2, color="#0f766e",
               ha="left", va="center")
    ax_a1.text(-0.235, 1.24, "(a)", transform=ax_a1.transAxes, fontsize=9.5,
               fontweight="bold", va="top", ha="left")

    ax_a2.set_ylim(-0.07, 1.82)
    ax_a2.set_yticks([0.0, 0.8, 1.6])
    ax_a2.set_xlabel(r"Time $t / T_0$ (optical cycles)", labelpad=2.0)
    ax_a2.set_ylabel(r"$10^5\,P_{\mathrm{II}}(t)$", labelpad=5.0)
    ax_a2.tick_params(top=True, right=True, which="both")
    ax_a2.grid(True, which="major", ls=":", lw=0.45, color="#cbd5e1", alpha=0.7)
    ax_a2.annotate(r"$220\times$ collapse", xy=(4.85, 0.03), xytext=(1.65, 0.96),
                   fontsize=6.3, color="#b91c1c", ha="center", va="center",
                   arrowprops=dict(arrowstyle="->", color="#dc2626", lw=0.75, shrinkB=2))
    ax_a2.text(6.95, 1.32, r"$I(t)$", fontsize=6.3, color="#64748b", ha="center", va="center")

    # ---- Panel (b): 11-Point Ellipticity Collapse vs Normalized Delta S_vN + 293ch ----
    eps_arr = np.array(sorted(full_ds.keys()))
    e_max = float(eps_arr[-1])
    r0 = full_ds[eps_arr[0]]

    pii_rel = np.array([full_ds[e]["peak_pii"] / r0["peak_pii"] for e in eps_arr])
    der_int_rel = np.array([full_ds[e]["der_band_95_155"] / r0["der_band_95_155"] for e in eps_arr])
    der_med_rel = np.array([full_ds[e]["der_med_100_140"] / r0["der_med_100_140"] for e in eps_arr])
    ion_rel = np.array([full_ds[e]["ion_frac"] / r0["ion_frac"] for e in eps_arr])
    d_svn_rel = np.array([full_ds[e]["delta_svn"] / r0["delta_svn"] for e in eps_arr])

    ax_b.semilogy(eps_arr, ion_rel, "^:", color="#d97706", lw=1.15, ms=3.5, zorder=3,
                  label=r"Ionization $1\!-\!N$")
    ax_b.semilogy(eps_arr, pii_rel, "D-", color="#dc2626", lw=1.25, ms=3.4, zorder=4,
                  label=r"Peak $P_{\mathrm{II}}$")
    ax_b.semilogy(eps_arr, der_int_rel, "s--", color="#7c3aed", lw=1.2, ms=3.3, zorder=4,
                  label=r"DER band")
    ax_b.semilogy(eps_arr, der_med_rel, "v-.", color="#be185d", lw=1.05, ms=3.3, zorder=3.8,
                  label=r"DER median")

    # 293ch converged star markers on left log axis (P_II and DER band at eps=0.20)
    if conv293_ds and 0.0 in conv293_ds and 0.20 in conv293_ds:
        c0, c2 = conv293_ds[0.0], conv293_ds[0.20]
        ax_b.semilogy([0.20], [c2["peak_pii"] / c0["peak_pii"]], "*",
                      color="#fde047", mec="#b91c1c", mew=0.85, ms=6.0, ls="none", zorder=6.5)
        ax_b.semilogy([0.20], [c2["der_band_95_155"] / c0["der_band_95_155"]], "*",
                      color="#fde047", mec="#5b21b6", mew=0.85, ms=6.0, ls="none", zorder=6.5)

    ax_b.set_xlim(-0.015, e_max + 0.018)
    ax_b.set_ylim(2.5e-6, 18.0)
    ax_b.set_xlabel(r"Driving ellipticity $\varepsilon$", labelpad=2.0)
    ax_b.set_ylabel("Normalized yield / pop.", labelpad=2.5)
    ax_b.xaxis.set_major_locator(mticker.MultipleLocator(0.1))
    ax_b.xaxis.set_minor_locator(mticker.MultipleLocator(0.05))
    ax_b.set_yticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1e0])
    ax_b.tick_params(top=True, which="both")
    ax_b.grid(True, which="major", ls=":", lw=0.45, color="#cbd5e1", alpha=0.7)

    # Right linear axis: dimensionless Delta S_vN(eps) / Delta S_vN(0)
    ax_b2 = ax_b.twinx()
    ax_b2.plot(eps_arr, d_svn_rel, "o-", color="#0d9488", lw=1.5, ms=3.9,
               mec="white", mew=0.55, zorder=6,
               label=r"$\Delta S_{\mathrm{vN}}/\Delta S_{\mathrm{vN}}(0)$")
    if conv293_ds and 0.0 in conv293_ds and 0.20 in conv293_ds:
        c0, c2 = conv293_ds[0.0], conv293_ds[0.20]
        r_svn293 = c2["delta_svn"] / c0["delta_svn"]
        ax_b2.plot([0.0, 0.20], [1.0, r_svn293], "--", color="#0f766e", lw=0.95, alpha=0.85, zorder=6.2)
        ax_b2.plot([0.20], [r_svn293], "*", color="#fde047", mec="#0f766e",
                   mew=0.85, ms=6.3, ls="none", zorder=7,
                   label=r"293ch ($\varepsilon\!=\!0.20$)")

    ax_b2.set_ylim(0.0, 1.13)
    ax_b2.set_yticks([0.0, 0.5, 1.0])
    ax_b2.set_ylabel(r"$\Delta S_{\mathrm{vN}}(\varepsilon)/\Delta S_{\mathrm{vN}}(0)$",
                     color="#0f766e", labelpad=3.5)
    ax_b2.tick_params(axis="y", colors="#0f766e")

    h1, l1 = ax_b.get_legend_handles_labels()
    h2, l2 = ax_b2.get_legend_handles_labels()
    ax_b.legend(h1 + h2, l1 + l2, loc="lower left", frameon=True, facecolor="white",
                edgecolor="#cbd5e1", framealpha=0.93, fontsize=5.7,
                handlelength=1.2, handletextpad=0.25, borderpad=0.20, labelspacing=0.13)
    ax_b.text(-0.282, 1.05, "(b)", transform=ax_b.transAxes, fontsize=9.5,
              fontweight="bold", va="top", ha="left")

    pdf_path = os.path.join(out_dir, "fig3_entanglement.pdf")
    png_path = os.path.join(out_dir, "fig3_entanglement.png")
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=220)
    plt.close(fig)
    return w_in, h_in, pdf_path, png_path


def main():
    t0 = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=os.path.join(ROOT, "results", "lineshine_real", "6d_ellip_vel_112ch_I090"))
    ap.add_argument("--linz-dir", default=os.path.join(ROOT, "results", "lineshine_real", "6d_vel_verdict_linz"))
    ap.add_argument("--conv293-dir", default=os.path.join(ROOT, "results", "lineshine_real", "6d_ellip_vel_293ch_I090"))
    ap.add_argument("--sae-dir", default="/home/marcelo-group/Desktop/lineshine-tdse/results/lineshine_real/ellip_1e")
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "paper", "figures"))
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    configure_prl_style()

    odd_harms = list(range(17, 49, 2))

    # Load primary 112-channel 6D velocity-gauge 11-point scan + V_ee=0 & K_max=0 controls
    full_ds = load_wave_dataset(os.path.join(args.data_dir, "he6d_*_full_eps*.csv"), odd_harms, mult=1.0)
    if not full_ds:
        raise SystemExit(f"No 6D full CSV traces found in {args.data_dir}")
    vee0_ds = load_wave_dataset(os.path.join(args.data_dir, "he6d_*_vee0_eps*.csv"), odd_harms, mult=1.0)
    kmax0_ds = load_wave_dataset(os.path.join(args.data_dir, "he6d_*_kmax0_eps*.csv"), odd_harms, mult=1.0)

    # Wave 3: 293-channel 58.8M-unknown convergence dataset
    conv293_ds = {}
    if os.path.isdir(args.conv293_dir):
        conv293_ds = load_wave_dataset(os.path.join(args.conv293_dir, "he6d_*_full_eps*.csv"), odd_harms, mult=1.0)
        if not kmax0_ds:
            kmax0_ds = load_wave_dataset(os.path.join(args.conv293_dir, "he6d_*_kmax0_eps*.csv"), odd_harms, mult=1.0)

    # Read-only 11-point 3D Tong-Lin SAE Mode 44 benchmark
    sae_pattern = os.path.join(args.data_dir, "he1e_sae_*_eps*.csv")
    sae_ds = load_wave_dataset(sae_pattern, odd_harms, mult=2.0)
    if not sae_ds and os.path.isdir(args.sae_dir):
        sae_ds = load_wave_dataset(os.path.join(args.sae_dir, "he400_eps*.csv"), odd_harms, mult=2.0)

    eps_arr = np.array(sorted(full_ds.keys()))

    # Harmonic-resolved Gaussian fits (0 < eps <= 0.30, 6 nonzero points on 11-point grid)
    harm_fits = []
    for hn in odd_harms:
        y0 = full_ds[eps_arr[0]]["harms"][hn]["yield"]
        yn = [full_ds[e]["harms"][hn]["yield"] / max(y0, 1e-300) for e in eps_arr]
        alpha, eh = fit_gaussian_alpha(eps_arr, yn, max_eps=0.305)
        s3_by_eps = {f"{e:.2f}": full_ds[e]["harms"][hn]["s3_norm"] for e in eps_arr if e > 0.0}
        abs_s3_by_eps = {f"{e:.2f}": full_ds[e]["harms"][hn]["abs_s3_norm"] for e in eps_arr if e > 0.0}
        harm_fits.append({
            "harmonic": hn,
            "energy_ev": hn * H1_EV,
            "is_interference_notch": hn in (31, 37, 39, 41),
            "alpha": alpha,
            "eps_half": eh,
            "rel_yields": {f"{e:.2f}": y for e, y in zip(eps_arr, yn)},
            "s3_at_030": full_ds[0.30]["harms"][hn]["s3_norm"] if 0.30 in full_ds else 0.0,
            "abs_s3_at_030": full_ds[0.30]["harms"][hn]["abs_s3_norm"] if 0.30 in full_ds else 0.0,
            "s3_by_eps": s3_by_eps,
            "abs_s3_by_eps": abs_s3_by_eps,
        })

    alpha_ser = float(np.mean([h["alpha"] for h in harm_fits if 17 <= h["harmonic"] <= 23]))
    alpha_der = float(np.mean([h["alpha"] for h in harm_fits if h["harmonic"] in (33, 35, 43, 45, 47)]))
    eh_ser = math.sqrt(math.log(2.0) / alpha_ser)
    eh_der = math.sqrt(math.log(2.0) / alpha_der)

    # K_max=0 monopole-only harmonic Gaussian fits & multipole dissection
    kmax0_fits = []
    kmax0_summary = {}
    if kmax0_ds and len(kmax0_ds) >= 2:
        ek0 = np.array(sorted(kmax0_ds.keys()))
        for hn in odd_harms:
            yk0 = kmax0_ds[ek0[0]]["harms"][hn]["yield"]
            ykn = [kmax0_ds[e]["harms"][hn]["yield"] / max(yk0, 1e-300) for e in ek0]
            alk, ehk = fit_gaussian_alpha(ek0, ykn, max_eps=0.305)
            kmax0_fits.append({
                "harmonic": hn,
                "energy_ev": hn * H1_EV,
                "alpha": alk,
                "eps_half": ehk,
                "rel_yields": {f"{e:.2f}": y for e, y in zip(ek0, ykn)},
            })
        kf_map = {h["harmonic"]: h for h in kmax0_fits}
        kmax0_summary = {
            "ellipticities": [round(float(e), 2) for e in ek0],
            "gs_energy_Ha": float(kmax0_ds[ek0[0]]["meta"].get("imag_final_energy", -2.881169693655495)),
            "gs_s_vn": kmax0_ds[ek0[0]]["gs_svn"],
            "alpha_SER_mean_H17_H23": float(np.mean([kf_map[h]["alpha"] for h in (17, 19, 21, 23)])),
            "alpha_mid_DER_mean_H33_H35_H43": float(np.mean([kf_map[h]["alpha"] for h in (33, 35, 43)])),
            "alpha_cutoff_DER_mean_H45_H47": float(np.mean([kf_map[h]["alpha"] for h in (45, 47)])),
            "alpha_by_harmonic": {f"H{h['harmonic']}": h["alpha"] for h in kmax0_fits},
            "eps_half_by_harmonic": {f"H{h['harmonic']}": h["eps_half"] for h in kmax0_fits},
            "delta_s_vn_by_eps": {f"{e:.2f}": kmax0_ds[e]["delta_svn"] for e in ek0},
            "peak_s_vn_by_eps": {f"{e:.2f}": kmax0_ds[e]["peak_svn"] for e in ek0},
            "final_s_vn_by_eps": {f"{e:.2f}": kmax0_ds[e]["final_svn"] for e in ek0},
            "peak_pii_by_eps": {f"{e:.2f}": kmax0_ds[e]["peak_pii"] for e in ek0},
            "monotonic_entanglement_no_peak": bool(
                all(kmax0_ds[ek0[i]]["delta_svn"] >= kmax0_ds[ek0[i + 1]]["delta_svn"]
                    for i in range(len(ek0) - 1))
            ),
            "harmonic_table": kmax0_fits,
        }

    # Wave 3: 293ch 58.8M-unknown full-6D elliptical convergence summary
    conv293_summary = {}
    if conv293_ds and 0.0 in conv293_ds:
        c0 = conv293_ds[0.0]
        m0 = c0["meta"]
        ref0 = float(np.max(c0["S0"][(c0["ev"] >= 15.0) & (c0["ev"] <= 80.0)]))
        conv293_summary = {
            "lmax": int(m0.get("lmax", 4)),
            "Lmax": int(m0.get("Lmax", 6)),
            "Mmax": int(m0.get("Mmax", 6)),
            "Kmax": int(m0.get("Kmax", 8)),
            "n_channels": int(m0.get("n_chan", 293)),
            "Nr": int(m0.get("Nr", 448)),
            "dr_au": float(m0.get("dr", 0.16)),
            "dt_au": 0.005,
            "real_steps": int(m0.get("real_steps", 88256)),
            "total_complex_unknowns": int(m0.get("total_unknowns", 58806272)),
            "ellipticities": [round(float(e), 2) for e in sorted(conv293_ds.keys())],
            "gs_energy_Ha": float(m0.get("imag_final_energy", -2.90698383838978)),
            "gs_s_vn": c0["gs_svn"],
            "eps000": {
                "final_exch_residual": float(m0.get("final_exch_residual", 5.481e-15)),
                "ion_pct": c0["ion_pct"],
                "peak_pii": c0["peak_pii"],
                "peak_svn": c0["peak_svn"],
                "final_svn": c0["final_svn"],
                "delta_svn": c0["delta_svn"],
                "raw_median_125_155eV": c0["der_med_125_155"],
                "norm_median_125_155eV": c0["der_med_125_155"] / ref0,
                "raw_floor_180_250eV": band_median(c0["ev"], c0["S0"], 180.0, 250.0),
                "raw_floor_180_300eV": band_median(c0["ev"], c0["S0"], 180.0, 300.0),
            },
        }
        if 0.20 in conv293_ds:
            c2 = conv293_ds[0.20]
            m2 = c2["meta"]
            ref2 = float(np.max(c2["S0"][(c2["ev"] >= 15.0) & (c2["ev"] <= 80.0)]))

            def eff_fit(r_val):
                al_e = -math.log(max(r_val, 1e-300)) / (0.20 ** 2)
                return {
                    "ratio_020_over_000": r_val,
                    "drop_factor": 1.0 / max(r_val, 1e-300),
                    "alpha_eff": al_e,
                    "eps_half_eff": math.sqrt(math.log(2.0) / max(al_e, 1e-12)),
                }

            der_harm_alphas = {}
            s3_020_293 = {}
            for hn in odd_harms:
                rh = c2["harms"][hn]["yield"] / max(c0["harms"][hn]["yield"], 1e-300)
                der_harm_alphas[f"H{hn}"] = eff_fit(rh)
                s3_020_293[f"H{hn}"] = c2["harms"][hn]["abs_s3_norm"]
            all8_der_al = [der_harm_alphas[f"H{hn}"]["alpha_eff"] for hn in range(33, 49, 2)]

            conv293_summary["eps020"] = {
                "final_exch_residual": float(m2.get("final_exch_residual", 6.734e-15)),
                "ion_pct": c2["ion_pct"],
                "ion_retention_ratio": c2["ion_frac"] / c0["ion_frac"],
                "peak_pii": c2["peak_pii"],
                "peak_pii_ratio": c2["peak_pii"] / c0["peak_pii"],
                "peak_pii_drop_factor": c0["peak_pii"] / c2["peak_pii"],
                "peak_svn": c2["peak_svn"],
                "final_svn": c2["final_svn"],
                "delta_svn": c2["delta_svn"],
                "delta_svn_retention_ratio": c2["delta_svn"] / c0["delta_svn"],
                "raw_median_125_155eV": c2["der_med_125_155"],
                "norm_median_125_155eV": c2["der_med_125_155"] / ref0,
                "raw_floor_180_250eV": band_median(c2["ev"], c2["S0"], 180.0, 250.0),
                "raw_floor_180_300eV": band_median(c2["ev"], c2["S0"], 180.0, 300.0),
                "ser_band_55_75": eff_fit(c2["ser_band_55_75"] / c0["ser_band_55_75"]),
                "der_band_95_155": eff_fit(c2["der_band_95_155"] / c0["der_band_95_155"]),
                "der_band_100_155": eff_fit(c2["der_band_100_155"] / c0["der_band_100_155"]),
                "der_band_125_155": eff_fit(c2["der_band_125_155"] / c0["der_band_125_155"]),
                "der_median_100_140": eff_fit(c2["der_med_100_140"] / c0["der_med_100_140"]),
                "der_median_125_155": eff_fit(c2["der_med_125_155"] / c0["der_med_125_155"]),
                "der_H33_H47_all8_median_alpha": float(np.median(all8_der_al)),
                "der_H33_H47_all8_mean_alpha": float(np.mean(all8_der_al)),
                "abs_s3_over_s0_at_eps020": s3_020_293,
                "per_harmonic_020_over_000": der_harm_alphas,
            }

    # Nyquist-free 52ch Nr=512 dt=0.005 (lmax=4, Lmax=6, Kmax=8) cross-basis convergence audit
    conv52_summary = {}
    p52_csv = os.path.join(args.linz_dir, "he3d_vel_52ch_Nr512_dt005_I090.csv")
    p52_json = p52_csv.replace(".csv", ".json")
    if os.path.exists(p52_csv):
        d52 = load_csv_fast(p52_csv)
        m52 = json.load(open(p52_json)) if os.path.exists(p52_json) else {}
        ev52, s0_52 = compute_hhg_linz(d52, mult=1.0)
        ref52 = float(np.max(s0_52[(ev52 >= 15.0) & (ev52 <= 80.0)]))
        ref112 = float(np.max(full_ds[0.0]["S0"][(full_ds[0.0]["ev"] >= 15.0) & (full_ds[0.0]["ev"] <= 80.0)]))
        conv52_summary = {
            "lmax": int(m52.get("lmax", 4)),
            "Lmax": int(m52.get("Lmax", 6)),
            "Kmax": int(m52.get("Kmax", 8)),
            "n_channels": int(m52.get("n_chan", 52)),
            "Nr": int(m52.get("Nr", 512)),
            "dr_au": float(m52.get("dr", 0.16)),
            "rmax_au": float(m52.get("Nr", 512)) * float(m52.get("dr", 0.16)),
            "dt_au": 0.005,
            "real_steps": int(m52.get("real_steps", 88256)),
            "gs_energy_Ha": float(m52.get("imag_final_energy", -2.906983838389783)),
            "gs_s_vn": float(m52.get("gs_s_vn", 0.06021819709416149)),
            "final_s_vn": float(m52.get("final_s_vn", 0.06092482061719869)),
            "final_norm": float(m52.get("final_norm", 0.9780872479592989)),
            "raw_median_125_155eV_52ch": band_median(ev52, s0_52, 125.0, 155.0),
            "raw_median_125_155eV_112ch": full_ds[0.0]["der_med_125_155"],
            "norm_median_125_155eV_52ch": band_median(ev52, s0_52, 125.0, 155.0) / ref52,
            "norm_median_125_155eV_112ch": full_ds[0.0]["der_med_125_155"] / ref112,
            "norm_median_180_300eV_floor_52ch": band_median(ev52, s0_52, 180.0, 300.0) / ref52,
        }

    # 3D SAE H21 fit
    alpha_sae_h21, eh_sae_h21 = 0.0, 0.0
    if sae_ds:
        se = np.array(sorted(sae_ds.keys()))
        sy0 = sae_ds[se[0]]["harms"][21]["yield"]
        syn = [sae_ds[e]["harms"][21]["yield"] / max(sy0, 1e-300) for e in se]
        alpha_sae_h21, eh_sae_h21 = fit_gaussian_alpha(se, syn, max_eps=0.305)

    # V_ee=0 DER plateau enhancements (125-155 eV)
    vee0_enh_125_155 = {}
    for e, vrec in sorted(vee0_ds.items()):
        if e in full_ds:
            vee0_enh_125_155[f"{e:.2f}"] = full_ds[e]["der_med_125_155"] / max(vrec["der_med_125_155"], 1e-300)

    # Render all 3 APS PRL figures
    f1_w, f1_h, f1_pdf, f1_png = make_fig1_spectra(full_ds, vee0_ds, args.out_dir)
    f2_w, f2_h, f2_pdf, f2_png = make_fig2_cooperative_law(
        full_ds, sae_ds, kmax0_ds, conv293_ds, harm_fits, kmax0_fits, alpha_ser, alpha_der, args.out_dir
    )
    f3_w, f3_h, f3_pdf, f3_png = make_fig3_entanglement(full_ds, conv293_ds, args.out_dir)

    ar1, w1 = prl_word_equiv(f1_w, f1_h, column_span=1)
    ar2, w2 = prl_word_equiv(f2_w, f2_h, column_span=2)
    ar3, w3 = prl_word_equiv(f3_w, f3_h, column_span=1)

    r0 = full_ds[eps_arr[0]]
    r45 = full_ds.get(0.45, full_ds[eps_arr[-1]])
    rmax = full_ds[eps_arr[-1]]

    summary = {
        "laser_and_grid": {
            "wavelength_nm": 400.0,
            "omega_au": OMEGA_400,
            "photon_energy_eV": H1_EV,
            "E0_au": E0_400,
            "intensity_W_cm2": 0.90e15,
            "Up_eV": UP_EV,
            "Ip1_eV": IP1_EV,
            "Ip2_eV": IP2_EV,
            "cutoff_SER_eV": CUTOFF_SER_EV,
            "cutoff_HePlus_1e_eV": CUTOFF_HEP_EV,
            "cycles": 8,
            "T0_au": T0_AU,
            "T0_fs": T0_AU * AU_TIME_FS,
            "pulse_duration_au": float(r0["raw"]["t"][-1]),
            "pulse_duration_fs": float(r0["raw"]["t"][-1]) * AU_TIME_FS,
            "gauge": "velocity",
            "Nr": 448,
            "dr_au": 0.16,
            "rmax_au": 71.68,
            "lmax": 3,
            "Lmax": 4,
            "Mmax": 4,
            "Kmax": 6,
            "n_channels": 112,
            "total_complex_unknowns": 22478848,
            "n_ellipticities": len(eps_arr),
            "ellipticities": [round(float(e), 2) for e in eps_arr],
            "gs_energy_Ha": float(r0["meta"].get("imag_final_energy", -2.906731954097901)),
            "gs_s_vn": r0["gs_svn"],
            "gs_s_lin": float(r0["meta"].get("gs_s_lin", 0.01638217216468274)),
        },
        "basis_and_timestep_convergence_52ch_dt005": conv52_summary,
        "full6d_293ch_58M_convergence": conv293_summary,
        "cooperative_law_metrics": {
            "fit_window": "0 < eps <= 0.30 (6 nonzero points on 11-point grid)",
            "alpha_SER_mean_H17_H23": alpha_ser,
            "eps_half_SER": eh_ser,
            "two_alpha_SER_cooperative_pred": 2.0 * alpha_ser,
            "eps_half_cooperative_pred": eh_ser / math.sqrt(2.0),
            "alpha_DER_clean_mean_H33_H35_H43_H45_H47": alpha_der,
            "eps_half_DER": eh_der,
            "alpha_ratio_DER_over_SER": alpha_der / alpha_ser,
            "eps_half_ratio_DER_over_SER": eh_der / eh_ser,
            "inv_sqrt2_theoretical": 1.0 / math.sqrt(2.0),
            "alpha_SAE_1e_H21": alpha_sae_h21,
            "eps_half_SAE_1e_H21": eh_sae_h21,
            "vee0_der_125_155eV_enhancement": vee0_enh_125_155,
            "der_stokes_abs_s3_at_eps030": {
                "H35": full_ds[0.30]["harms"][35]["abs_s3_norm"] if 0.30 in full_ds else None,
                "H37": full_ds[0.30]["harms"][37]["abs_s3_norm"] if 0.30 in full_ds else None,
                "H39": full_ds[0.30]["harms"][39]["abs_s3_norm"] if 0.30 in full_ds else None,
            },
            "der_stokes_abs_s3_max_at_eps045": {
                "H33": full_ds[0.45]["harms"][33]["abs_s3_norm"] if 0.45 in full_ds else None,
                "H35": full_ds[0.45]["harms"][35]["abs_s3_norm"] if 0.45 in full_ds else None,
            },
        },
        "kmax0_multipole_dissection": kmax0_summary,
        "entanglement_vs_recollision_collapse": {
            "eps_min": float(eps_arr[0]),
            "eps_max": float(eps_arr[-1]),
            "peak_pii_eps0": r0["peak_pii"],
            "peak_pii_eps045": r45["peak_pii"],
            "peak_pii_eps_max": rmax["peak_pii"],
            "pii_collapse_factor_eps045": r0["peak_pii"] / max(r45["peak_pii"], 1e-300),
            "pii_collapse_factor_eps_max": r0["peak_pii"] / max(rmax["peak_pii"], 1e-300),
            "pulse_peak_pii_after_1cyc_collapse_eps045": r0["pulse_peak_pii"] / max(r45["pulse_peak_pii"], 1e-300),
            "pulse_peak_pii_after_1cyc_collapse_eps_max": r0["pulse_peak_pii"] / max(rmax["pulse_peak_pii"], 1e-300),
            "der_band_95_155_collapse_eps045": r0["der_band_95_155"] / max(r45["der_band_95_155"], 1e-300),
            "der_band_95_155_collapse_eps_max": r0["der_band_95_155"] / max(rmax["der_band_95_155"], 1e-300),
            "der_band_100_155_collapse_eps045": r0["der_band_100_155"] / max(r45["der_band_100_155"], 1e-300),
            "der_band_100_155_collapse_eps_max": r0["der_band_100_155"] / max(rmax["der_band_100_155"], 1e-300),
            "der_median_100_140_collapse_eps045": r0["der_med_100_140"] / max(r45["der_med_100_140"], 1e-300),
            "der_median_100_140_collapse_eps_max": r0["der_med_100_140"] / max(rmax["der_med_100_140"], 1e-300),
            "ser_band_55_75_collapse_eps045": r0["ser_band_55_75"] / max(r45["ser_band_55_75"], 1e-300),
            "ser_band_55_75_collapse_eps_max": r0["ser_band_55_75"] / max(rmax["ser_band_55_75"], 1e-300),
            "ionization_pct_eps0": r0["ion_pct"],
            "ionization_pct_eps045": r45["ion_pct"],
            "ionization_pct_eps_max": rmax["ion_pct"],
            "ionization_drop_factor_eps045": r0["ion_frac"] / max(r45["ion_frac"], 1e-300),
            "ionization_drop_factor_eps_max": r0["ion_frac"] / max(rmax["ion_frac"], 1e-300),
            "gs_s_vn": r0["gs_svn"],
            "delta_s_vn_112ch_arch_eps020_pct": 100.0 * (full_ds[0.20]["delta_svn"] / r0["delta_svn"] - 1.0) if 0.20 in full_ds else 0.0,
            "delta_s_vn_by_eps": {f"{e:.2f}": full_ds[e]["delta_svn"] for e in eps_arr},
            "delta_s_vn_rel_by_eps": {f"{e:.2f}": full_ds[e]["delta_svn"] / r0["delta_svn"] for e in eps_arr},
            "peak_s_vn_by_eps": {f"{e:.2f}": full_ds[e]["peak_svn"] for e in eps_arr},
            "final_s_vn_by_eps": {f"{e:.2f}": full_ds[e]["final_svn"] for e in eps_arr},
        },
        "optional_overlays_detected": {
            "kmax0_ellipticities": [round(float(e), 2) for e in sorted(kmax0_ds.keys())],
            "conv293_ellipticities": [round(float(e), 2) for e in sorted(conv293_ds.keys())],
            "conv52_dt005_present": bool(conv52_summary),
        },
        "ellipticity_records": [
            {
                "eps": float(e),
                "ser_band_55_75_rel": full_ds[e]["ser_band_55_75"] / r0["ser_band_55_75"],
                "der_band_95_155_rel": full_ds[e]["der_band_95_155"] / r0["der_band_95_155"],
                "der_band_100_155_rel": full_ds[e]["der_band_100_155"] / r0["der_band_100_155"],
                "der_med_100_140_rel": full_ds[e]["der_med_100_140"] / r0["der_med_100_140"],
                "h21_rel": full_ds[e]["harms"][21]["yield"] / r0["harms"][21]["yield"],
                "h35_rel": full_ds[e]["harms"][35]["yield"] / r0["harms"][35]["yield"],
                "h43_rel": full_ds[e]["harms"][43]["yield"] / r0["harms"][43]["yield"],
                "h45_rel": full_ds[e]["harms"][45]["yield"] / r0["harms"][45]["yield"],
                "peak_pii": full_ds[e]["peak_pii"],
                "peak_pii_rel": full_ds[e]["peak_pii"] / r0["peak_pii"],
                "pulse_peak_pii": full_ds[e]["pulse_peak_pii"],
                "pulse_peak_pii_rel": full_ds[e]["pulse_peak_pii"] / r0["pulse_peak_pii"],
                "final_pbi": full_ds[e]["final_pbi"],
                "final_pii": full_ds[e]["final_pii"],
                "ion_pct": full_ds[e]["ion_pct"],
                "ion_rel": full_ds[e]["ion_frac"] / r0["ion_frac"],
                "peak_svn": full_ds[e]["peak_svn"],
                "final_svn": full_ds[e]["final_svn"],
                "delta_svn": full_ds[e]["delta_svn"],
                "delta_svn_rel": full_ds[e]["delta_svn"] / r0["delta_svn"],
            }
            for e in eps_arr
        ],
        "harmonic_table": harm_fits,
        "figures_prl_word_count": {
            "fig1_spectra": {
                "pdf": "figures/fig1_spectra.pdf",
                "column_span": 1,
                "width_in": f1_w,
                "height_in": f1_h,
                "aspect_ratio": ar1,
                "prl_word_equiv": w1,
                "formula": "int(150 / aspect_ratio + 20)",
            },
            "fig2_cooperative_law": {
                "pdf": "figures/fig2_cooperative_law.pdf",
                "column_span": 2,
                "width_in": f2_w,
                "height_in": f2_h,
                "aspect_ratio": ar2,
                "prl_word_equiv": w2,
                "formula": "int(300 / (0.5 * aspect_ratio) + 40)",
            },
            "fig3_entanglement": {
                "pdf": "figures/fig3_entanglement.pdf",
                "column_span": 1,
                "width_in": f3_w,
                "height_in": f3_h,
                "aspect_ratio": ar3,
                "prl_word_equiv": w3,
                "formula": "int(150 / aspect_ratio + 20)",
            },
            "total_figures_prl_word_equiv": w1 + w2 + w3,
        },
    }

    summary_path = os.path.join(args.out_dir, "prl_metrics_summary.json")
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)

    dt_s = time.perf_counter() - t0
    print(f"Generated 3 PRL figures + summary JSON in {dt_s:.2f} s:")
    print(f"  1. {f1_pdf} ({f1_w:.3f} x {f1_h:.3f} in, AR={ar1:.4f}, PRL words={w1})")
    print(f"  2. {f2_pdf} ({f2_w:.3f} x {f2_h:.3f} in, AR={ar2:.4f}, PRL words={w2})")
    print(f"  3. {f3_pdf} ({f3_w:.3f} x {f3_h:.3f} in, AR={ar3:.4f}, PRL words={w3})")
    print(f"  Total figure PRL word-equivalent: {w1 + w2 + w3} words")
    print(f"  Metrics JSON -> {summary_path}")


if __name__ == "__main__":
    main()
