<div align="center">

<p>
  <strong>English</strong> &nbsp;·&nbsp; <a href="README_ZH.md">简体中文</a>
</p>

<br />

<h1>Cooperative Two-Electron Ellipticity Law<br />&amp; Resilient 6D Quantum Entanglement</h1>

<p>
  <em>First full-dimensional (6D) velocity-gauge two-electron TDSE simulations of elliptically polarized high-harmonic generation in helium — up to 58.8M complex unknowns on the Shenzhen LineShine supercomputer.</em>
</p>

<p>
  <a href="https://ruizhu1.github.io/he2e-elliptical-hhg/"><strong>🚀 Launch Live 6D Interactive Lab (EN) ↗</strong></a>
  &nbsp;&nbsp;·&nbsp;&nbsp;
  <a href="https://ruizhu1.github.io/he2e-elliptical-hhg/zh.html"><strong>交互式 6D 实验室 (中文) ↗</strong></a>
  &nbsp;&nbsp;·&nbsp;&nbsp;
  <a href="paper/manuscript_prl.pdf"><strong>4-Page PRL Draft (PDF)</strong></a>
</p>

<br />

<img src="docs/assets/hero_6d_ellip_live.svg" alt="Live Full 6D Elliptical Helium Cooperative Law & Entanglement Animation" width="100%" />

<sub><em>Auto-playing vector animation driven by real Shenzhen LineShine 6D velocity-gauge data (11 ellipticities ε = 0.00–0.50 + 58.8M-unknown 293-channel convergence benchmarks). Click <strong>Launch Live 6D Interactive Lab</strong> above to slide ε live, orbit the 6D field, and hover every PRL dataset.</em></sub>

</div>

<br />

---

<div align="center">

| Cooperative Ratio `α_DER / α_SER` | Half-Width Narrowing `ε₁/₂` | DER Circularity `|S₃|/S₀` | Recollision Collapse vs. 6D Entanglement |
| :---: | :---: | :---: | :---: |
| **`2.13`** | **`0.150 → 0.103`** | **`0.73 – 0.92`** | **`6.1×10⁴× ↓` vs. `67–75% ✓`** |
| *Zero-free-parameter law `≈ 2.0`* | *Ratio `0.685 ≈ 1/√2` (`293ch ≤ 0.10`)* | *Noncollinear 2e return helicity* | *DER & P_II collapse; ΔS_vN holds resilient* |

</div>

---

## Two Universal Laws in Uncharted 6D Territory

Breaking axial symmetry with elliptical polarization couples every magnetic sublevel $M_L \in [-L, L]$, demanding a true **full six-dimensional (6D = 3D+3D)** two-electron quantum simulation. Previously, all *ab initio* two-electron HHG calculations were confined either to 1D+1D models or to 5D linearly polarized ($M_L = 0$) symmetry.

We solve the exact full-6D two-electron TDSE for helium ($400\,\mathrm{nm}$, $I = 0.90 \times 10^{15}\,\mathrm{W/cm^2}$) across an **11-point ellipticity scan ($\varepsilon = 0.00 \to 0.50$)**, identical-grid uncorrelated ($V_{ee} = 0$) and monopole-only ($K_{\max} = 0$) controls, and **58.8M-unknown (`293-channel`, $l_{\max}=4, L_{\max}=6, \Delta t = 0.005$)** convergence anchors on **2,880 LineShine Kunpeng cores**.

### 01 · Zero-Free-Parameter Cooperative Ellipticity Law
Because double-electron recombination (DER, $100\text{--}155\,\mathrm{eV}$, verified **`1.18 × 10⁵×`** above $V_{ee}=0$) requires **both** continuum wave packets to compensate the transverse laser drift and overlap the $\mathrm{He}^{2+}$ core simultaneously, multiplying the two Gaussian return probabilities yields a parameter-free square law:

$$\frac{Y_{\mathrm{DER}}(\varepsilon)}{Y_{\mathrm{DER}}(0)} \;\approx\; \left[\frac{Y_{\mathrm{SER}}(\varepsilon)}{Y_{\mathrm{SER}}(0)}\right]^2 \;=\; \exp\!\bigl(-2\alpha_{1\mathrm{e}}\varepsilon^2\bigr)$$

| Regime / Harmonic | Photon Energy (eV) | Decay Exponent $\alpha$ | Half-Width $\varepsilon_{1/2}$ | Yield at $\varepsilon = 0.30$ |
| :--- | :---: | :---: | :---: | :---: |
| **3D Tong–Lin SAE 1e H21** | 65.1 | 33.0 | 0.145 | `5.04 × 10⁻²` |
| **6D He SER (H17–H23 mean)** | 52.7–71.3 | **30.8** | **0.150** | `7.28 × 10⁻²` *(H21)* |
| **6D He DER (clean plateau mean)** | 102.3–145.7 | **65.6** | **0.103** | `1.98 – 5.61 × 10⁻³` |
| **Cooperative 2e prediction $[Y_{\mathrm{SER}}]^2$** | — | **61.5** | **0.106** | — |
| **Converged 293ch DER (`58.8M` unk)** | 125–155 | **76.7** *(at $\varepsilon=0.20$)* | **0.095** | — |

- **$K_{\max} = 0$ Angular Dissection**: Removing lateral $k \ge 1$ repulsion preserves the kinematic $2\alpha_{\mathrm{SER}}$ law at the cutoff (`H45/H47`), while revealing lateral Coulomb steepening across the mid-DER shelf (`α: 43.0 → 63.9`).
- **Bright Circularity**: Noncollinear 2D return velocities impart high DER circularity $|S_3|/S_0 = \mathbf{0.41\text{--}0.44}$ (`293ch`, $\varepsilon=0.20$), **`0.60–0.73`** ($\varepsilon=0.30$), and **`0.86–0.92`** ($\varepsilon=0.45\text{--}0.50$).

### 02 · Recollision Collapse vs. Resilient 6D Quantum Entanglement
Across $\varepsilon = 0 \to 0.50$, DER median power plunges **`6.10 × 10⁴×`** and double-continuum population $P_{\mathrm{II}}$ plunges **`220×`** (`1.22 × 10³×` after cycle 1). Yet exact two-sector 6D Schmidt decomposition reveals that laser-driven entanglement $\Delta S_{\mathrm{vN}}(\varepsilon)$ remains remarkably resilient—retaining **`75%`** ($\varepsilon=0.45$) and **`67%`** ($\varepsilon=0.50$). In our converged **58.8M-unknown 293-channel** benchmark at $\varepsilon=0.20$, DER (`95–155 eV`) is already extinguished by **`35.5×`** (`2.82%` left), whereas $\Delta S_{\mathrm{vN}}$ retains **`75.1%`**, cleanly tracking direct single ionization (`79.1%`). Moderate ellipticity ($\varepsilon \approx 0.20\text{--}0.30$) therefore acts as an **ultrafast recollision-free switch** isolating direct ion–photoelectron entanglement.

### 03 · Exact Unitary 6D Velocity-Gauge Architecture
In any truncated angular basis ($l_j \le l_{\max}$), projected direction cosines fail to commute ($[\hat{x}_{j,\mathrm{trunc}}, \hat{y}_{j,\mathrm{trunc}}] \neq 0$), creating $r_j^2$-amplified spurious transverse torque in the length gauge. Our unitary velocity-gauge propagator evaluates $\hat{\mathbf{n}}_A(t)\cdot\hat{\mathbf{r}}_j = e^{-i\theta_A(t)L_z}\hat{x}_j e^{i\theta_A(t)L_z}$ analytically:
- **6D $SO(3)$ rotational invariance**: `1.9 × 10⁻¹⁴` (`7.99 × 10⁻¹⁵` live on ARMv8+SVE)
- **Chirality mirror symmetry ($\varepsilon \leftrightarrow -\varepsilon$)**: `1.1 × 10⁻¹⁴`
- **Cross-code 1e benchmark ($V_{ee}=0$ vs. independent 3D Mode 44 at $\varepsilon=0.35$)**: `< 2.6 × 10⁻⁹`
- **293ch ($\Delta t = 0.005$) centrifugal-Nyquist noise floor**: `5.3 × 10⁻¹⁶` ($\varepsilon=0$) and `7.2 × 10⁻¹⁸` ($\varepsilon=0.20$), exchange residual `≤ 6.7 × 10⁻¹⁵`.

---

<details>
<summary><strong>Build, Verification &amp; LineShine HPC Reproducibility</strong></summary>

<br />

- **Core Solver**: `include/qprop2e_ellip.hpp`, `src/qprop2e_ellip_core.cpp`, `src/main_2e_ellip.cpp` (`--gauge velocity` default, exact $z$-reflection parity `l1 + l2 + M_L == even`, cache-resident `< 42 KB` multipole $V_{ee}$, `sym_1trans` ADI, MPI-IO `L=0 → 6D` checkpoints).
- **Automated 7-Test Local Mathematical Audit**:
  ```bash
  python3 tests/test_6d_ellip_verification.py
  ```
- **Build & Run on Shenzhen LineShine (BiSheng `clang++` + HMPI)**:
  ```bash
  bash scripts/lineshine_build.sh
  dlogin
  dsub -s scripts/lineshine_donau_6d_smoke_and_scaling.sh
  dsub -s scripts/lineshine_donau_6d_he_ellip_scan_4n.sh
  dsub -s scripts/lineshine_donau_6d_he_ellip_293ch_conv_8n.sh
  ```
- **Regenerate All PRL Vector Figures & Metrics**:
  ```bash
  python3 scripts/make_prl_figures.py
  ```
- **Enable Live Interactive 6D Lab on GitHub Pages**: Repository **Settings → Pages → Deploy from a branch → `main` / `/docs` → Save**.

</details>

<br />

<div align="center">
  <sub><strong>Rui Zhu</strong> (<a href="https://orcid.org/0009-0001-9109-8618">ORCID 0009-0001-9109-8618</a>) &amp; <strong>Marcelo F. Ciappina</strong> (<a href="https://orcid.org/0000-0002-1123-6460">ORCID 0000-0002-1123-6460</a>) · GTIIT &amp; Technion–Israel Institute of Technology</sub>
</div>
