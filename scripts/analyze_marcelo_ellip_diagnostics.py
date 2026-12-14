#!/usr/bin/env python3
"""
Exact implementation of the observables and diagnostics proposed in
M. F. Ciappina's technical research note:
  "Ellipticity-resolved spectroscopy of correlated two-electron recollision"
  (MainElliptical.pdf, 14 Dec 2026)

Evaluated on our existing full-6D velocity-gauge LineShine dataset at
lambda = 400 nm, I0 = 0.90e15 W/cm^2 (112ch 11-pt eps scan, 293ch 58.8M-unk
converged anchors at eps=0.00/0.20, and 112ch K_max=0 lateral-repulsion
controls at eps=0.00/0.20/0.30).

Exact conventions from MainElliptical.pdf:
  - Eq. (3):  E(t) = E0 f(t)/sqrt(1+eps^2) [x cos(wt) + eps y sin(wt)]
  - Eq. (9):  A_j(Omega; eps) = int dt w(t) ddot{d}_j(t; eps) exp(+i Omega t)
  - Eq. (10): Y_q(eps) = int_{B_q} dOmega (|A_x|^2 + |A_y|^2), R_q = Y_q/Y_q(0)
  - Eq. (11): ln R_q(eps) = -beta_q eps^2 - gamma_q eps^4 + ...
  - Eq. (14-17): J_ij = int_{B_q} A_i^* A_j dOmega,
                 S0 = Jxx+Jyy, S1 = Jxx-Jyy, S2 = 2 Re Jxy, S3 = 2 Im Jxy,
                 P_q = sqrt(S1^2 + S2^2 + S3^2) / S0
  - Eq. (19): chi_q = [int_{B_q} A_x^(0)* A_y^(1) dOmega] / [int_{B_q} |A_x^(0)|^2 dOmega]
              satisfying S2/S0 = 2 eps Re(chi_q) + O(eps^3),
                         S3/S0 = 2 eps Im(chi_q) + O(eps^3).
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

BASE = "/home/marcelo-group/Desktop/he2e-elliptical-hhg"
DIR_112 = os.path.join(BASE, "results/lineshine_real/6d_ellip_vel_112ch_I090")
DIR_293 = os.path.join(BASE, "results/lineshine_real/6d_ellip_vel_293ch_I090")
OUT_JSON = os.path.join(BASE, "results/lineshine_real/marcelo_mainelliptical_audit.json")
OUT_PDF = os.path.join(BASE, "figures/fig_marcelo_mainelliptical_diagnostics.pdf")
OUT_PNG = os.path.join(BASE, "figures/fig_marcelo_mainelliptical_diagnostics.png")

HA_TO_EV = 27.211386245988
OMEGA_AU = 0.11390838
HW_EV = OMEGA_AU * HA_TO_EV  # 3.099605 eV
E0_AU = 0.160141
UP_EV = (E0_AU**2 / (4.0 * OMEGA_AU**2)) * HA_TO_EV  # 13.445 eV
IP1_EV = 24.58738
IP2_EV = 54.41776
I0_EV = IP1_EV + IP2_EV  # 79.005 eV

# Reference boundaries at I0 = 0.90e15 W/cm^2 (MainElliptical.pdf Eqs. 7-8)
EC_HE_SER = IP1_EV + 3.17 * UP_EV
EC_HEP_SER = IP2_EV + 3.17 * UP_EV
EC_DER_12 = I0_EV + 4.70 * UP_EV
EC_DER_13 = I0_EV + 5.55 * UP_EV

QC_HE_SER = EC_HE_SER / HW_EV
QC_HEP_SER = EC_HEP_SER / HW_EV
QC_DER_12 = EC_DER_12 / HW_EV
QC_DER_13 = EC_DER_13 / HW_EV


def load_spectrum(csv_path, half_width=0.5):
    """Load time-domain dipole acceleration and compute A_x(Omega), A_y(Omega)
    strictly using Eq. (9): integral w(t) (-acc_j(t)) exp(+i Omega t) dt."""
    data = np.loadtxt(csv_path, delimiter=",", skiprows=1)
    t = data[:, 0]
    ex = data[:, 4]
    ey = data[:, 5]
    # d(t) = -<r1+r2>, so ddot{d}_j = -acc_j
    ddx = -data[:, 13]
    ddy = -data[:, 14]
    dt = t[1] - t[0]
    n = len(t)

    # Smooth Hann^2 window identical across all ellipticities (Eq. 9)
    u = np.linspace(0.0, 1.0, n)
    w = np.sin(np.pi * u) ** 4

    # Zero-pad 4x for crisp harmonic-bin integration without changing window
    nfft = 1 << int(np.ceil(np.log2(n * 4)))
    freqs_au = 2.0 * np.pi * np.fft.rfftfreq(nfft, d=dt)
    q_axis = freqs_au / OMEGA_AU
    dw = freqs_au[1] - freqs_au[0]

    # Note: np.fft.rfft computes sum f(t) exp(-i Omega t),
    # so exp(+i Omega t) integral is dt * np.conj(rfft(w * f, nfft))!
    Ax = dt * np.conj(np.fft.rfft(w * ddx, n=nfft))
    Ay = dt * np.conj(np.fft.rfft(w * ddy, n=nfft))

    # Also compute driver spectrum at q=1 to verify helicity sign convention
    Ex_f = dt * np.conj(np.fft.rfft(w * ex, n=nfft))
    Ey_f = dt * np.conj(np.fft.rfft(w * ey, n=nfft))
    m1 = (q_axis >= 0.5) & (q_axis <= 1.5)
    jxx_d = float(np.sum(np.abs(Ex_f[m1]) ** 2) * dw)
    jyy_d = float(np.sum(np.abs(Ey_f[m1]) ** 2) * dw)
    jxy_d = complex(np.sum(np.conj(Ex_f[m1]) * Ey_f[m1]) * dw)
    s3_s0_driver = (2.0 * jxy_d.imag) / (jxx_d + jyy_d + 1e-300)

    # Estimate high-frequency numerical floor (q in [80, 110], 248-341 eV)
    m_floor = (q_axis >= 80.0) & (q_axis <= 110.0)
    floor_density = float(np.median(np.abs(Ax[m_floor]) ** 2 + np.abs(Ay[m_floor]) ** 2))
    floor_bin = floor_density * (2.0 * half_width * OMEGA_AU)

    return {
        "q_axis": q_axis,
        "dw": dw,
        "Ax": Ax,
        "Ay": Ay,
        "s3_s0_driver": s3_s0_driver,
        "floor_bin": floor_bin,
    }


def eval_bin_observables(spec, q_list, half_width=0.5):
    q_axis = spec["q_axis"]
    dw = spec["dw"]
    Ax = spec["Ax"]
    Ay = spec["Ay"]
    out = {}
    for q in q_list:
        m = (q_axis >= q - half_width) & (q_axis <= q + half_width)
        jxx = float(np.sum(np.abs(Ax[m]) ** 2) * dw)
        jyy = float(np.sum(np.abs(Ay[m]) ** 2) * dw)
        jxy = complex(np.sum(np.conj(Ax[m]) * Ay[m]) * dw)
        s0 = jxx + jyy
        s1 = jxx - jyy
        s2 = 2.0 * jxy.real
        s3 = 2.0 * jxy.imag
        p = float(np.sqrt(s1**2 + s2**2 + s3**2) / (s0 + 1e-300))
        out[q] = {
            "Y": s0,
            "S0": s0,
            "S1": s1,
            "S2": s2,
            "S3": s3,
            "S2_S0": s2 / (s0 + 1e-300),
            "S3_S0": s3 / (s0 + 1e-300),
            "P": p,
            "Jxy": jxy,
            "mask": m,
        }
    return out


def compute_chi_q(spec0, spec_eps, eps, q_list, half_width=0.5):
    """Eq. (19): chi_q = [int_{B_q} A_x^(0)* (A_y(eps)/eps) dOmega] / [int_{B_q} |A_x^(0)|^2 dOmega]."""
    q_axis = spec0["q_axis"]
    dw = spec0["dw"]
    Ax0 = spec0["Ax"]
    Ay_e = spec_eps["Ay"]
    chi = {}
    for q in q_list:
        m = (q_axis >= q - half_width) & (q_axis <= q + half_width)
        num = complex(np.sum(np.conj(Ax0[m]) * (Ay_e[m] / eps)) * dw)
        den = float(np.sum(np.abs(Ax0[m]) ** 2) * dw)
        val = num / (den + 1e-300)
        chi[q] = {
            "re": float(val.real),
            "im": float(val.imag),
            "abs": float(abs(val)),
            "arg_deg": float(np.degrees(np.angle(val))),
        }
    return chi


def fit_beta_gamma(eps_arr, R_arr, eps_max_quad=0.15, eps_max_quart=0.25):
    """Fit ln R(eps) = -beta eps^2 (eps <= eps_max_quad) and
    ln R(eps) = -beta eps^2 - gamma eps^4 (eps <= eps_max_quart)."""
    m1 = (eps_arr > 0) & (eps_arr <= eps_max_quad + 1e-9)
    x1 = eps_arr[m1] ** 2
    y1 = np.log(np.maximum(R_arr[m1], 1e-300))
    beta_lin = float(-np.dot(x1, y1) / np.dot(x1, x1))

    m2 = (eps_arr > 0) & (eps_arr <= eps_max_quart + 1e-9)
    x2 = eps_arr[m2] ** 2
    y2 = np.log(np.maximum(R_arr[m2], 1e-300))
    X = np.column_stack([-x2, -(x2**2)])
    coeff, *_ = np.linalg.lstsq(X, y2, rcond=None)
    beta_q4, gamma_q4 = float(coeff[0]), float(coeff[1])
    return beta_lin, beta_q4, gamma_q4


def main():
    eps_full = [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    q_odd = list(range(13, 53, 2))  # H13 .. H51 (40.3 eV .. 158.1 eV)

    print("Loading 112ch full 6D ellipticity scan (11 points)...")
    spec_112 = {}
    for e in eps_full:
        tag = f"{int(round(e * 100)):03d}"
        spec_112[e] = load_spectrum(os.path.join(DIR_112, f"he6d_vel_112ch_I090_full_eps{tag}.csv"))

    print("Loading 293ch converged 6D anchors (eps = 0.00, 0.20)...")
    spec_293 = {
        0.00: load_spectrum(os.path.join(DIR_293, "he6d_vel_293ch_I090_full_eps000.csv")),
        0.20: load_spectrum(os.path.join(DIR_293, "he6d_vel_293ch_I090_full_eps020.csv")),
    }

    print("Loading 112ch K_max=0 lateral-repulsion controls (eps = 0.00, 0.20, 0.30)...")
    spec_k0 = {
        0.00: load_spectrum(os.path.join(DIR_112, "he6d_vel_112ch_I090_kmax0_eps000.csv")),
        0.20: load_spectrum(os.path.join(DIR_112, "he6d_vel_112ch_I090_kmax0_eps020.csv")),
        0.30: load_spectrum(os.path.join(DIR_112, "he6d_vel_112ch_I090_kmax0_eps030.csv")),
    }

    # Driver helicity sanity check
    drv_s3_020 = spec_112[0.20]["s3_s0_driver"]
    drv_expected = 2 * 0.20 / (1 + 0.20**2)
    print(f"Driver helicity check (eps=0.20): S3/S0 = {drv_s3_020:+.6f} vs theory 2*eps/(1+eps^2) = {drv_expected:+.6f}")

    # Evaluate bin-integrated observables (B_q = [q-0.5, q+0.5]) & check sensitivity ([q-0.35, q+0.35])
    obs_112 = {e: eval_bin_observables(spec_112[e], q_odd, 0.50) for e in eps_full}
    obs_112_narrow = {e: eval_bin_observables(spec_112[e], q_odd, 0.35) for e in [0.00, 0.05, 0.10, 0.15, 0.20, 0.25]}
    obs_293 = {e: eval_bin_observables(spec_293[e], q_odd, 0.50) for e in [0.00, 0.20]}
    obs_k0 = {e: eval_bin_observables(spec_k0[e], q_odd, 0.50) for e in [0.00, 0.20, 0.30]}

    # Complex linear transverse response chi_q (Eq. 19) at eps=0.05 and linearity check at eps=0.10
    chi_005 = compute_chi_q(spec_112[0.00], spec_112[0.05], 0.05, q_odd, 0.50)
    chi_010 = compute_chi_q(spec_112[0.00], spec_112[0.10], 0.10, q_odd, 0.50)
    chi_005_narrow = compute_chi_q(spec_112[0.00], spec_112[0.05], 0.05, q_odd, 0.35)

    eps_arr = np.array(eps_full)
    floor_112 = spec_112[0.00]["floor_bin"]
    floor_293 = spec_293[0.00]["floor_bin"]

    results = {
        "meta": {
            "I0_Wcm2": 0.90e15,
            "lambda_nm": 400.0,
            "hw_eV": HW_EV,
            "Up_eV": UP_EV,
            "Ec_He_SER_eV": EC_HE_SER,
            "Ec_Hep_SER_eV": EC_HEP_SER,
            "Ec_DER_12_eV": EC_DER_12,
            "Ec_DER_13_eV": EC_DER_13,
            "qc_He_SER": QC_HE_SER,
            "qc_Hep_SER": QC_HEP_SER,
            "qc_DER_12": QC_DER_12,
            "qc_DER_13": QC_DER_13,
            "driver_S3_S0_eps020": drv_s3_020,
            "driver_S3_S0_theory": drv_expected,
            "floor_bin_112": floor_112,
            "floor_bin_293": floor_293,
            "convention": "MainElliptical.pdf Eq.(9) exp(+i Omega t), Eq.(14)-(19)",
        },
        "harmonics": {},
    }

    print("\n" + "=" * 124)
    print(f"{'q':>3} {'E(eV)':>6} | {'Y0_112':>9} {'SNR0':>7} | {'b112_fit':>8} {'g112':>8} {'b112_2pt':>8} {'b293_2pt':>8} {'bK0_2pt':>8} | {'|chi|':>6} {'arg(deg)':>8} | {'S3_112':>7} {'S3_293':>7} {'S3_K0':>7} {'P293':>5}")
    print("-" * 124)

    for q in q_odd:
        y0_112 = obs_112[0.00][q]["Y"]
        R_112 = np.array([obs_112[e][q]["Y"] / y0_112 for e in eps_full])
        b_lin, b_q4, g_q4 = fit_beta_gamma(eps_arr, R_112, 0.15, 0.25)

        # Narrow-bin sensitivity check
        y0_n = obs_112_narrow[0.00][q]["Y"]
        R_n = np.array([obs_112_narrow[e][q]["Y"] / y0_n for e in [0.00, 0.05, 0.10, 0.15, 0.20, 0.25]])
        b_lin_n, b_q4_n, g_q4_n = fit_beta_gamma(np.array([0.00, 0.05, 0.10, 0.15, 0.20, 0.25]), R_n, 0.15, 0.25)

        # Direct apples-to-apples 2-point curvature at eps=0.20: -ln R(0.20) / 0.20^2
        b112_2pt = float(-np.log(max(obs_112[0.20][q]["Y"] / y0_112, 1e-300)) / (0.20**2))
        b293_2pt = float(-np.log(max(obs_293[0.20][q]["Y"] / obs_293[0.00][q]["Y"], 1e-300)) / (0.20**2))
        bk0_2pt = float(-np.log(max(obs_k0[0.20][q]["Y"] / obs_k0[0.00][q]["Y"], 1e-300)) / (0.20**2))

        # Direct HWHM eps_1/2 from 112ch curve (log-linear interpolation)
        eps_half = None
        for idx in range(len(eps_full) - 1):
            if R_112[idx] >= 0.5 and R_112[idx + 1] < 0.5:
                # linear interp in log R
                y_a, y_b = np.log(R_112[idx]), np.log(R_112[idx + 1])
                frac = (np.log(0.5) - y_a) / (y_b - y_a)
                eps_half = float(eps_full[idx] + frac * (eps_full[idx + 1] - eps_full[idx]))
                break

        s3_112 = obs_112[0.20][q]["S3_S0"]
        s3_293 = obs_293[0.20][q]["S3_S0"]
        s3_k0 = obs_k0[0.20][q]["S3_S0"]
        p_293 = obs_293[0.20][q]["P"]
        p_112 = obs_112[0.20][q]["P"]
        snr0 = y0_112 / (floor_112 + 1e-300)

        # Cross-check Eq. (19): 2*eps*Im(chi) vs S3/S0 at eps=0.05
        s3_from_chi = 2.0 * 0.05 * chi_005[q]["im"]
        s3_direct_005 = obs_112[0.05][q]["S3_S0"]

        results["harmonics"][str(q)] = {
            "q": q,
            "E_eV": q * HW_EV,
            "Y0_112": y0_112,
            "Y0_293": obs_293[0.00][q]["Y"],
            "Y0_k0": obs_k0[0.00][q]["Y"],
            "SNR0_112": snr0,
            "R_112": [float(v) for v in R_112],
            "beta_112_lin015": b_lin,
            "beta_112_q4_025": b_q4,
            "gamma_112_q4_025": g_q4,
            "beta_112_lin015_bin035": b_lin_n,
            "beta_112_2pt_020": b112_2pt,
            "beta_293_2pt_020": b293_2pt,
            "beta_k0_2pt_020": bk0_2pt,
            "eps_half_112": eps_half,
            "chi_005": chi_005[q],
            "chi_010": chi_010[q],
            "chi_005_bin035": chi_005_narrow[q],
            "eq19_S3_check_005": {"from_chi": s3_from_chi, "direct": s3_direct_005},
            "S3_S0_eps020_112": s3_112,
            "S3_S0_eps020_293": s3_293,
            "S3_S0_eps020_k0": s3_k0,
            "S2_S0_eps020_293": obs_293[0.20][q]["S2_S0"],
            "P_eps020_112": p_112,
            "P_eps020_293": p_293,
        }

        print(
            f"{q:3d} {q*HW_EV:6.1f} | {y0_112:9.2e} {snr0:7.1e} | "
            f"{b_lin:8.1f} {g_q4:8.0f} {b112_2pt:8.1f} {b293_2pt:8.1f} {bk0_2pt:8.1f} | "
            f"{chi_005[q]['abs']:6.2f} {chi_005[q]['arg_deg']:8.1f} | "
            f"{s3_112:+7.3f} {s3_293:+7.3f} {s3_k0:+7.3f} {p_293:5.3f}"
        )

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved audit JSON -> {OUT_JSON}")

    # =========================================================================
    # Build crisp 4-panel PRL/Nature-style diagnostic figure
    # =========================================================================
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.labelsize": 9.0,
        "axes.titlesize": 9.5,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.4,
        "axes.linewidth": 0.9,
        "lines.linewidth": 1.6,
        "pdf.fonttype": 42,
    })

    fig = plt.figure(figsize=(11.6, 9.1), dpi=220)
    gs = GridSpec(2, 2, figure=fig, wspace=0.27, hspace=0.35,
                  left=0.07, right=0.935, top=0.815, bottom=0.065)

    q_arr = np.array(q_odd, dtype=float)

    def add_boundaries(ax, label_y=0.975, label_va="top", skip_labels=()):
        bounds = [
            (QC_HE_SER, r"He SER", "#475569", "--"),
            (QC_HEP_SER, r"He$^+$", "#7c3aed", ":"),
            (QC_DER_12, r"1+2 DER", "#d97706", "--"),
            (QC_DER_13, r"1+3 DER", "#dc2626", "-."),
        ]
        ax.axvspan(QC_HEP_SER, QC_DER_12, color="#fef3c7", alpha=0.22, zorder=0)
        ax.axvspan(QC_DER_12, QC_DER_13 + 2.5, color="#fee2e2", alpha=0.30, zorder=0)
        for qc, lbl, col, ls in bounds:
            ax.axvline(qc, color=col, linestyle=ls, linewidth=1.0, alpha=0.85, zorder=1)
            if lbl not in skip_labels:
                ax.text(qc + 0.35, label_y, lbl, transform=ax.get_xaxis_transform(),
                        rotation=90, va=label_va, ha="left", fontsize=6.9,
                        color=col, fontweight="bold")

    # -------------------------------------------------------------------------
    # Panel (a): Normalized Order-Ellipticity Map log10 R_q(eps) + Eq. (11)
    # -------------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    R_mat = np.array([results["harmonics"][str(q)]["R_112"] for q in q_odd])
    logR = np.log10(np.clip(R_mat, 1e-6, 2.0))
    im = ax_a.pcolormesh(
        q_arr, eps_arr, logR.T,
        shading="nearest", cmap="magma", vmin=-4.5, vmax=0.15
    )
    q_hw, e_hw = [], []
    for q in q_odd:
        eh = results["harmonics"][str(q)]["eps_half_112"]
        if eh is not None:
            q_hw.append(q)
            e_hw.append(eh)
    ax_a.plot(q_hw, e_hw, "o-", color="#38bdf8", markersize=3.8, linewidth=1.7,
              markeredgecolor="#0f172a", markeredgewidth=0.5,
              label=r"Measured $\varepsilon_{1/2}(q)$ ($R_q=0.5$)")
    for qc, lbl, col, ytxt in [
        (QC_HE_SER, "He SER", "#f1f5f9", 0.36),
        (QC_HEP_SER, "He$^+$", "#ddd6fe", 0.36),
        (QC_DER_12, "1+2", "#fde68a", 0.48),
        (QC_DER_13, "1+3", "#fecaca", 0.48),
    ]:
        ax_a.axvline(qc, color=col, ls="--", lw=1.0, alpha=0.9)
        ax_a.text(qc + 0.35, ytxt, lbl, color=col, fontsize=7.0,
                  fontweight="bold", va="top", rotation=90)
    cbar = fig.colorbar(im, ax=ax_a, pad=0.02, aspect=22)
    cbar.set_label(r"$\log_{10}[Y_q(\varepsilon)/Y_q(0)]$", fontsize=8.0)
    ax_a.set_xlabel("Harmonic order $q$")
    ax_a.set_ylabel(r"Driver ellipticity $\varepsilon$")
    ax_a.set_xlim(12, 52)
    ax_a.set_ylim(0.0, 0.50)
    ax_a.legend(loc="upper left", frameon=True, facecolor="#0f172a", edgecolor="none",
                labelcolor="white", framealpha=0.78, fontsize=7.2)

    ax_a_top = ax_a.twiny()
    ax_a_top.set_xlim(12 * HW_EV, 52 * HW_EV)
    ax_a_top.set_xlabel("Photon energy (eV)", fontsize=7.8, labelpad=4)
    ax_a_top.tick_params(labelsize=7.3)
    ax_a.set_title(r"(a) Normalized 6D yield map $R_q(\varepsilon)$ & half-width $\varepsilon_{1/2}(q)$",
                   fontweight="bold", loc="left", pad=26)

    # -------------------------------------------------------------------------
    # Panel (b): Curvature beta_q — Full 6D (293ch vs 112ch) vs K_max=0 (Eq. 24)
    # -------------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    add_boundaries(ax_b, label_y=0.03, label_va="bottom")
    b112_fit = np.array([results["harmonics"][str(q)]["beta_112_lin015"] for q in q_odd])
    b112_2pt = np.array([results["harmonics"][str(q)]["beta_112_2pt_020"] for q in q_odd])
    b293_2pt = np.array([results["harmonics"][str(q)]["beta_293_2pt_020"] for q in q_odd])
    bk0_2pt = np.array([results["harmonics"][str(q)]["beta_k0_2pt_020"] for q in q_odd])

    ax_b.plot(q_arr, b293_2pt, "o-", color="#dc2626", lw=2.0, ms=4.8, zorder=5,
              label=r"Full 6D 293ch (58.8M unk, $\varepsilon=0.20$)")
    ax_b.plot(q_arr, b112_2pt, "s--", color="#2563eb", lw=1.4, ms=3.8, alpha=0.88, zorder=4,
              label=r"Full 6D 112ch ($\varepsilon=0.20$)")
    ax_b.plot(q_arr, b112_fit, ":", color="#0284c7", lw=1.3, alpha=0.85, zorder=3,
              label=r"Full 6D 112ch small-$\varepsilon$ fit ($\varepsilon\leq 0.15$)")
    ax_b.plot(q_arr, bk0_2pt, "^-", color="#059669", lw=1.7, ms=4.5, zorder=4,
              label=r"Monopole $K_{\max}=0$ (no $k\geq 1$ lateral $V_{ee}$)")

    ax_b.annotate(r"Lateral $k\geq 1$ surge" + "\n" + r"($\beta$: $39 \to 157$ at H35)",
                  xy=(35, b293_2pt[q_odd.index(35)]), xytext=(37.5, 165),
                  fontsize=7.2, fontweight="bold", color="#991b1b",
                  arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0),
                  bbox=dict(boxstyle="round,pad=0.24", fc="#fff1f2", ec="#fca5a5", lw=0.8))
    ax_b.annotate(r"1+2 $\to$ 1+3 step" + "\n" + r"($41.3 \to 85.8$)",
                  xy=(47, b293_2pt[q_odd.index(47)]), xytext=(38.0, 123),
                  fontsize=7.2, fontweight="bold", color="#9a3412",
                  arrowprops=dict(arrowstyle="->", color="#9a3412", lw=1.0),
                  bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#fcd34d", lw=0.8))

    ax_b.set_xlim(12, 52)
    ax_b.set_ylim(-32, 198)
    ax_b.axhline(0.0, color="#64748b", lw=0.7, ls=":")
    ax_b.set_xlabel("Harmonic order $q$")
    ax_b.set_ylabel(r"Ellipticity curvature $\beta_q = -\partial_{\varepsilon^2}\ln R_q$")
    ax_b.grid(True, alpha=0.25, ls="--")
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=6.8)
    ax_b_top = ax_b.twiny()
    ax_b_top.set_xlim(12 * HW_EV, 52 * HW_EV)
    ax_b_top.set_xlabel("Photon energy (eV)", fontsize=7.8, labelpad=4)
    ax_b_top.tick_params(labelsize=7.3)
    ax_b.set_title(r"(b) Curvature $\beta_q$: Eq. (24) lateral-$V_{ee}$ & 1+2$\to$1+3 test",
                   fontweight="bold", loc="left", pad=26)

    # -------------------------------------------------------------------------
    # Panel (c): Complex Linear Transverse Response chi_q (Eq. 19)
    # -------------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    add_boundaries(ax_c, label_y=0.975, label_va="top")
    chi_abs = np.array([results["harmonics"][str(q)]["chi_005"]["abs"] for q in q_odd])
    chi_abs_010 = np.array([results["harmonics"][str(q)]["chi_010"]["abs"] for q in q_odd])
    chi_arg = np.array([results["harmonics"][str(q)]["chi_005"]["arg_deg"] for q in q_odd])

    l1, = ax_c.plot(q_arr, chi_abs, "o-", color="#1d4ed8", lw=1.9, ms=4.6, zorder=5,
                    label=r"$|\chi_q|$ ($\varepsilon=0.05$, Eq. 19)")
    l2, = ax_c.plot(q_arr, chi_abs_010, "x--", color="#60a5fa", lw=1.2, ms=4.2, alpha=0.85, zorder=4,
                    label=r"$|\chi_q|$ check ($\varepsilon=0.10$)")
    ax_c.set_xlim(12, 52)
    ax_c.set_ylim(0, 8.1)
    ax_c.set_xlabel("Harmonic order $q$")
    ax_c.set_ylabel(r"Transverse response magnitude $|\chi_q|$", color="#1d4ed8")
    ax_c.tick_params(axis="y", colors="#1d4ed8")
    ax_c.grid(True, alpha=0.25, ls="--")

    ax_c2 = ax_c.twinx()
    l3, = ax_c2.plot(q_arr, chi_arg, "d-", color="#e11d48", lw=1.5, ms=4.2, alpha=0.9, zorder=4,
                     label=r"$\arg(\chi_q)$ (deg, right axis)")
    ax_c2.axhline(0.0, color="#e11d48", ls=":", lw=0.8, alpha=0.5)
    ax_c2.set_ylim(-205, 225)
    ax_c2.set_yticks([-180, -90, 0, 90, 180])
    ax_c2.set_ylabel(r"Phase $\arg(\chi_q)$ (deg)", color="#e11d48")
    ax_c2.tick_params(axis="y", colors="#e11d48")

    ax_c.annotate(r"$3.3\times$ surge across" + "\n" + r"1+2 $\to$ 1+3 (H45$\to$H49)",
                  xy=(49, chi_abs[q_odd.index(49)]), xytext=(37.6, 6.75),
                  fontsize=7.0, fontweight="bold", color="#1e3a8a",
                  arrowprops=dict(arrowstyle="->", color="#1e3a8a", lw=1.0),
                  bbox=dict(boxstyle="round,pad=0.24", fc="#eff6ff", ec="#93c5fd", lw=0.8))

    lines_c = [l1, l2, l3]
    ax_c.legend(lines_c, [l.get_label() for l in lines_c], loc="center left",
                bbox_to_anchor=(0.01, 0.44), frameon=True, framealpha=0.94, fontsize=6.9)
    ax_c.set_title(r"(c) Complex linear transverse response $\chi_q$ (Eq. 19)",
                   fontweight="bold", loc="left", pad=8)

    # -------------------------------------------------------------------------
    # Panel (d): Circularity S3/S0 at eps=0.20 (Full 293ch vs 112ch vs K_max=0)
    # -------------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])
    add_boundaries(ax_d, label_y=0.03, label_va="bottom")
    s3_293 = np.array([results["harmonics"][str(q)]["S3_S0_eps020_293"] for q in q_odd])
    s3_112 = np.array([results["harmonics"][str(q)]["S3_S0_eps020_112"] for q in q_odd])
    s3_k0 = np.array([results["harmonics"][str(q)]["S3_S0_eps020_k0"] for q in q_odd])

    ax_d.axhline(0.0, color="#0f172a", lw=0.9, ls="-", alpha=0.6)
    ax_d.axhline(drv_s3_020, color="#64748b", lw=1.0, ls=":", alpha=0.8,
                 label=rf"Driver $S_3/S_0 = {drv_s3_020:+.2f}$")
    ax_d.plot(q_arr, s3_293, "o-", color="#dc2626", lw=2.0, ms=5.0, zorder=5,
              label=r"Full 6D 293ch ($\varepsilon=0.20$)")
    ax_d.plot(q_arr, s3_112, "s--", color="#2563eb", lw=1.4, ms=3.8, alpha=0.85, zorder=4,
              label=r"Full 6D 112ch ($\varepsilon=0.20$)")
    ax_d.plot(q_arr, s3_k0, "^-", color="#059669", lw=1.7, ms=4.5, zorder=4,
              label=r"Monopole $K_{\max}=0$ ($\varepsilon=0.20$)")

    h49_val = s3_293[q_odd.index(49)]
    h45_k0 = s3_k0[q_odd.index(45)]
    h45_293 = s3_293[q_odd.index(45)]
    ax_d.annotate(rf"Helicity flip at 1+3" + "\n" + rf"(H49: $S_3/S_0 = {h49_val:+.2f}$)",
                  xy=(49, h49_val), xytext=(33.0, -0.92),
                  fontsize=7.2, fontweight="bold", color="#991b1b",
                  arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0),
                  bbox=dict(boxstyle="round,pad=0.24", fc="#fff1f2", ec="#fca5a5", lw=0.8))
    ax_d.annotate(rf"$K_{{\max}}=0$ vs Full 6D" + "\n" + rf"(H45: {h45_k0:+.2f} vs {h45_293:+.2f})",
                  xy=(45, h45_k0), xytext=(23.2, 0.86),
                  fontsize=7.1, fontweight="bold", color="#065f46",
                  arrowprops=dict(arrowstyle="->", color="#065f46", lw=1.0),
                  bbox=dict(boxstyle="round,pad=0.24", fc="#ecfdf5", ec="#6ee7b7", lw=0.8))

    ax_d.set_xlim(12, 52)
    ax_d.set_ylim(-1.12, 1.15)
    ax_d.set_xlabel("Harmonic order $q$")
    ax_d.set_ylabel(r"Harmonic circularity $S_3/S_0$ (Eq. 16)")
    ax_d.grid(True, alpha=0.25, ls="--")
    ax_d.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=6.8)
    ax_d.set_title(r"(d) Stokes circularity $S_3/S_0$: 1+2$\to$1+3 flip & $K_{\max}=0$ control",
                   fontweight="bold", loc="left", pad=8)

    fig.suptitle(
        r"Preliminary Audit of MainElliptical.pdf Observables on Existing Full-6D Helium Data"
        "\n"
        r"($\lambda = 400\,\mathrm{nm}$, $I_0 = 0.90\times 10^{15}\,\mathrm{W/cm^2}$, velocity gauge, "
        r"112ch 11-pt scan + 293ch 58.8M-unk anchor + $K_{\max}=0$ control)",
        fontsize=10.5, fontweight="bold", y=0.968
    )

    os.makedirs(os.path.dirname(OUT_PDF), exist_ok=True)
    fig.savefig(OUT_PDF, bbox_inches="tight")
    fig.savefig(OUT_PNG, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved diagnostic figure -> {OUT_PDF} and {OUT_PNG}")

    # Quick print of key sanity checks (Eq. 19 check + bin-width sensitivity)
    print("\n=== Eq. (19) Cross-Check: 2*eps*Im(chi_q) vs direct S3/S0 at eps=0.05 ===")
    for q in [19, 25, 35, 41, 45, 47, 49]:
        h = results["harmonics"][str(q)]
        c = h["eq19_S3_check_005"]
        print(f"  H{q:2d} ({h['E_eV']:5.1f} eV): 2*eps*Im(chi)={c['from_chi']:+.4f} vs S3/S0={c['direct']:+.4f} | "
              f"beta(bin 0.50)={h['beta_112_lin015']:.1f} vs beta(bin 0.35)={h['beta_112_lin015_bin035']:.1f} | "
              f"P_293(0.20)={h['P_eps020_293']:.3f}")


if __name__ == "__main__":
    main()
