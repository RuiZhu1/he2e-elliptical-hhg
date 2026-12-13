# `he2e-elliptical-hhg` — Full 6D Elliptically Polarized Two-Electron Helium HHG & DER (PRL Project)

Standalone, HPC-ready repository for **Project 2 (PRL Target)**: full 6D `(l1, l2, L, M_L)` two-electron TDSE (`qprop2e_ellip` / `qprop2e_ellip_mpi`) + 3D Mode 44 1e SAE benchmark (`qprop1e`) + 2D elliptical semiclassical 2e trajectory theory (`scripts/semiclassical_2e_ellip.py`).

## What Is Inside

- **`include/qprop2e_ellip.hpp`, `src/qprop2e_ellip_core.cpp`, `src/main_2e_ellip.cpp`**
  - Full 6D `(l1, l2, L, M_L)` coupled bipolar spherical harmonics with **exact $z$-reflection parity** `l1 + l2 + M_L == even` (exact 2× channel reduction, zero approximation, includes unnatural parity channels).
  - **Prototype-grouped $M_L$-shared `low_mem` $V_{ee}$** (< 80 KB cache-resident multipole tensors; Horner + Gershgorin-Chebyshev / shared Jacobi built once per `(L, M mod 2)` across all $M_L \in [-L, L]$).
  - **Exact unitary $O(N_{\mathrm{chan}})$ sparse CSR Chebyshev elliptical dipole propagator** for $\mathbf{E}(t) = \frac{E_0}{\sqrt{1+\varepsilon^2}} f(t)[\cos(\omega t+\varphi)\hat{x} + \varepsilon\sin(\omega t+\varphi)\hat{y}]$ (also supports optional two-color / bicircular fields via `--E02 --omega2 --ellip2 --cep2`).
  - **Exact exchange-symmetry single-transpose ADI (`sym_1trans`)** (50% less cross-node `MPI_Alltoallv`).
  - **Shared `L=0, M=0` MPI-IO ground-state checkpointing** (`--gs-only --save-gs-ckpt` → `--load-ckpt` into any 6D basis on any MPI rank count).
  - **Exact 6D distributed von Neumann entanglement $S_{\mathrm{vN}}(t)$ & linear entropy $S_{\mathrm{lin}}(t)$** across both exact $z$-parity RDM sectors.
- **`tests/test_6d_ellip_verification.py`** — 6-test automated mathematical audit (all verified locally to `10⁻¹⁴ – 10⁻¹⁷`, including exact 6D $SO(3)$ rotation invariance `ELLIP_XY ε=0` vs `LINEAR_Z`, chirality mirror symmetry `ε ↔ -ε`, unitarity, `sym_1trans == two_trans`, 4-rank MPI equivalence, `L=0 → 6D` checkpoint expansion, and `V_ee = 0` zero-entanglement check).
- **`scripts/semiclassical_2e_ellip.py`** — 2D elliptical semiclassical 1e SER & 2e Case I / Case II DER return model (with and without mutual Coulomb $V_{ee}$).
- **`scripts/lineshine_donau_*.sh`** — Ready-to-submit Shenzhen LineShine Donau scripts (smoke+scaling, 4N 112ch 11-ellipticity discovery scan, and 8N 293ch 58.8M-unknown converged PRL production + `K_max=0` angular dissection).
- **`scripts/analyze_6d_ellip_results.py`** — Automatic PRL 4-panel figure & Stokes-ellipticity audit script.

---

## Quick Start on Shenzhen LineShine (Copy-Paste)

### 1. Upload tarball from local workstation (after connecting TopVPN)
```bash
scp /home/marcelo-group/Desktop/he2e-elliptical-hhg/dist/he2e-elliptical-upload.tar.gz lineshine:~/
```

### 2. Unpack, build with BiSheng `clang++` + HMPI, and authenticate Donau
```bash
ssh lineshine
cd ~ && tar -xzf ~/he2e-elliptical-upload.tar.gz && cd ~/he2e-elliptical-hhg
bash scripts/lineshine_build.sh
dlogin
```

### 3. Submit Step 1 (2–3 min live ARMv8+SVE audit + 112ch/293ch scaling check, < 100 core-hours)
```bash
dsub -nn 2 -s scripts/lineshine_donau_6d_smoke_and_scaling.sh
dsub -nn 4 -s scripts/lineshine_donau_6d_smoke_and_scaling.sh
djob
```

### 4. Submit Step 2 (4N 112ch 11-ellipticity discovery scan + `V_ee=0` & 3D SAE controls)
```bash
# Single job (~1.5 h wall, ~3,500 core-hours):
dsub -s scripts/lineshine_donau_6d_he_ellip_scan_4n.sh

# Or run two 4N batches in parallel (~45 min wall!):
# First generate shared L=0 GS checkpoints, or run batch 1 then batch 2:
EPS_LIST="0.00 0.05 0.10 0.15 0.20 0.25" dsub -s scripts/lineshine_donau_6d_he_ellip_scan_4n.sh
EPS_LIST="0.30 0.35 0.40 0.45 0.50" RUN_CONTROLS=0 dsub -s scripts/lineshine_donau_6d_he_ellip_scan_4n.sh
```

### 5. Submit Step 3 (8N 4,608-core Full Converged 293ch = 58.8M unknowns + `K_max=0` dissection)
```bash
dsub -s scripts/lineshine_donau_6d_he_ellip_293ch_conv_8n.sh
```

### 6. Pull results locally & generate PRL figures
```bash
mkdir -p /home/marcelo-group/Desktop/he2e-elliptical-hhg/results/lineshine_real/6d_ellip_112ch_I090
scp lineshine:~/he2e-elliptical-hhg/results/lineshine_donau/6d_ellip_112ch_I090/*.{json,csv} \
    /home/marcelo-group/Desktop/he2e-elliptical-hhg/results/lineshine_real/6d_ellip_112ch_I090/
/home/marcelo-group/miniconda3/envs/lcd/bin/python \
    /home/marcelo-group/Desktop/he2e-elliptical-hhg/scripts/analyze_6d_ellip_results.py
```
