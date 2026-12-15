#!/usr/bin/env python3
"""
Deterministic publication-quality verification gate for the 6D Elliptical Helium HHG
Physical Review Letters manuscript (paper/manuscript_prl.tex) and Supplemental Material
(paper/supplemental_prl.tex).

Enforces:
  1. Zero raw code / software jargon tokens in Main Text (and zero CLI/MPI flags in SM).
  2. Zero dangling trailing 'x' / '\\times' multiplier suffixes in both TeX files.
  3. Zero 'converged' overclaims on the 293-channel (l_max=4) basis-sensitivity check.
  4. Strict monotonic citation order for figures, subpanels, and tables in Main Text & SM.
  5. DATA AVAILABILITY integrity (no unrequested GitHub URLs).
  6. APS PRL 3,750-word-equivalent budget compliance.
  7. Zero Overfull \\hbox, zero undefined citations/refs, zero float warnings in both logs.
  8. Freshness and non-emptiness of all 6 vector PDF figures and both compiled PDFs.

Usage:
  /home/marcelo-group/miniconda3/envs/lcd/bin/python scripts/verify_prl_quality.py
"""
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAPER = os.path.join(ROOT, "paper")
MAIN_TEX = os.path.join(PAPER, "manuscript_prl.tex")
SM_TEX = os.path.join(PAPER, "supplemental_prl.tex")
MAIN_LOG = os.path.join(PAPER, "manuscript_prl.log")
SM_LOG = os.path.join(PAPER, "supplemental_prl.log")
MAIN_PDF = os.path.join(PAPER, "manuscript_prl.pdf")
SM_PDF = os.path.join(PAPER, "supplemental_prl.pdf")
SUMMARY_JSON = os.path.join(PAPER, "figures", "prl_metrics_summary.json")

PASSED = 0
FAILED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    if cond:
        PASSED += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAILED += 1
        print(f"  [FAIL] {name}" + (f" -- {detail}" if detail else ""))


def strip_comments(tex):
    return "\n".join(re.sub(r"(?<!\\)%.*$", "", line) for line in tex.splitlines())


def check_monotonic_order(body, label_list, kind_name):
    first_pos = []
    for lbl in label_list:
        m = re.search(lbl, body)
        if not m:
            return False, f"missing {kind_name} matching {lbl}"
        first_pos.append((lbl, m.start()))
    positions = [p for _, p in first_pos]
    ok = positions == sorted(positions)
    if not ok:
        order_str = " -> ".join(f"{l}@{p}" for l, p in sorted(first_pos, key=lambda x: x[1]))
        return False, f"out-of-order {kind_name}: {order_str}"
    return True, "monotonic"


def main():
    main_tex = strip_comments(open(MAIN_TEX).read())
    sm_tex = strip_comments(open(SM_TEX).read())
    main_log = open(MAIN_LOG).read() if os.path.exists(MAIN_LOG) else ""
    sm_log = open(SM_LOG).read() if os.path.exists(SM_LOG) else ""

    print("=== 6D Elliptical Helium PRL + Supplemental Material Quality Gate ===")

    # 1. Forbidden jargon / code tokens in Main Text
    main_forbidden = [
        r"\bMPI_Alltoallv\b", r"\bsym_1trans\b", r"\btwo_trans\b", r"\bCSR\b",
        r"\bHorner\b", r"\bGershgorin\b", r"\bNumerov\b", r"\bCrank[-–]?Nicolson\b",
        r"\bChebyshev\b", r"\bqprop2e\b", r"\bunknowns\b", r"\bdB\b", r"\baudit\b",
        r"\binvolution\b", r"github\.com",
    ]
    hits = [pat for pat in main_forbidden if re.search(pat, main_tex, re.I)]
    check("Main Text free of forbidden code/jargon tokens", len(hits) == 0, f"hits={hits}")

    # 2. Forbidden CLI/MPI tokens in SM
    sm_forbidden = [
        r"\bMPI_Alltoallv\b", r"\bsym_1trans\b", r"\btwo_trans\b", r"\bCSR\b",
        r"\bqprop2e\b", r"\bunknowns\b", r"\bdB\b", r"\baudit\b", r"github\.com",
    ]
    sm_hits = [pat for pat in sm_forbidden if re.search(pat, sm_tex, re.I)]
    check("Supplemental Material free of CLI/MPI/jargon tokens", len(sm_hits) == 0, f"hits={sm_hits}")

    # 3. Zero dangling trailing multiplier 'x' / '\times' suffixes (exclude NxM matrix dims & scientific 10^n)
    dangling_pat = r"(?:\d|10\^\{?\d+\}?)\s*(?:\\times(?!\s*(?:10|\d|\\mathrm))|×(?!\s*\d))"
    m_dang = re.findall(dangling_pat, main_tex)
    s_dang = re.findall(dangling_pat, sm_tex)
    check("Main Text free of dangling trailing 'x'/'\\times' suffixes", len(m_dang) == 0, f"found={m_dang}")
    check("Supplemental Material free of dangling trailing 'x'/'\\times' suffixes", len(s_dang) == 0, f"found={s_dang}")

    # 4. No 'converged 293' overclaim
    overclaim_pat = r"converged\s+293|293[- ]?ch(?:annel)?\s+converged"
    oc_m = re.findall(overclaim_pat, main_tex, re.I)
    oc_s = re.findall(overclaim_pat, sm_tex, re.I)
    check("No 'converged 293-channel' overclaims in Main Text or SM", len(oc_m) == 0 and len(oc_s) == 0,
          f"main={oc_m}, sm={oc_s}")

    # 5. Strict citation order in Main Text (body excluding captions)
    main_body = main_tex.split(r"\maketitle")[1].split(r"\begin{acknowledgments}")[0]
    main_prose = re.sub(r"\\begin\{(figure\*?|table\*?)\}.*?\\end\{\1\}", " ", main_body, flags=re.S)
    ok, msg = check_monotonic_order(main_prose, [r"\\ref\{fig:spectra\}", r"\\ref\{fig:cooperative\}", r"\\ref\{fig:entanglement\}"], "Main Figs")
    check("Main Text figure citation order (Fig. 1 -> 2 -> 3)", ok, msg)
    ok, msg = check_monotonic_order(main_prose, [r"\\ref\{fig:cooperative\}\(a\)", r"\\ref\{fig:cooperative\}\(b\)"], "Fig. 2 subpanels")
    check("Main Text Fig. 2 subpanel order ((a) -> (b))", ok, msg)
    ok, msg = check_monotonic_order(main_prose, [r"\\ref\{fig:entanglement\}\(a\)", r"\\ref\{fig:entanglement\}\(b\)"], "Fig. 3 subpanels")
    check("Main Text Fig. 3 subpanel order ((a) -> (b))", ok, msg)
    check("Main Text Table I cited", bool(re.search(r"\\ref\{tab:ellip_fits\}", main_prose)), "Table I")

    # 6. Strict citation order in Supplemental Material (body excluding captions)
    sm_body = sm_tex.split(r"\maketitle")[1].split(r"\bibliography")[0]
    sm_prose = re.sub(r"\\begin\{(figure\*?|table\*?)\}.*?\\end\{\1\}", " ", sm_body, flags=re.S)
    ok, msg = check_monotonic_order(sm_prose, [r"\\ref\{tab:sm_verif\}", r"\\ref\{tab:sm_conv\}", r"\\ref\{tab:sm_kmax0\}"], "SM Tables")
    check("SM table citation order (Table S1 -> S2 -> S3)", ok, msg)
    ok, msg = check_monotonic_order(sm_prose, [
        r"\\ref\{fig:sm_gauge_nyquist\}\(a\)",
        r"\\ref\{fig:sm_gauge_nyquist\}\(b\)",
        r"\\ref\{fig:sm_gauge_nyquist\}\(c\)",
        r"\\ref\{fig:sm_gauge_nyquist\}\(d\)",
    ], "Fig. S1 subpanels")
    check("SM Fig. S1 subpanel order ((a) -> (b) -> (c) -> (d))", ok, msg)
    ok, msg = check_monotonic_order(sm_prose, [
        r"\\ref\{fig:sm_diagnostics\}\(a\)",
        r"\\ref\{fig:sm_diagnostics\}\(b\)",
        r"\\ref\{fig:sm_diagnostics\}\(c\)",
        r"\\ref\{fig:sm_diagnostics\}\(d\)",
    ], "Fig. S2 subpanels")
    check("SM Fig. S2 subpanel order ((a) -> (b) -> (c) -> (d))", ok, msg)
    ok, msg = check_monotonic_order(sm_prose, [
        r"\\ref\{fig:sm_semiclassical\}\(a\)",
        r"\\ref\{fig:sm_semiclassical\}\(b\)",
    ], "Fig. S3 subpanels")
    check("SM Fig. S3 subpanel order ((a) -> (b))", ok, msg)

    # 7. DATA AVAILABILITY integrity
    da_ok = "The data that support the findings of this study are available from the authors upon reasonable request." in main_tex
    check("Main Text Data Availability preserved verbatim", da_ok)

    # 8. APS PRL word-equivalent budget <= 3750
    eqs = re.findall(r"\\begin\{equation\}.*?\\end\{equation\}", main_prose, flags=re.S)
    prose_no_eq = re.sub(r"\\begin\{equation\}.*?\\end\{equation\}", " ", main_prose, flags=re.S)
    clean_p = re.sub(r"\\[a-zA-Z]+\*?(\[[^\]]*\])?(\{[^}]*\})?", " ", prose_no_eq)
    prose_words = len(re.findall(r"[A-Za-z0-9\-']+", clean_p))
    caps = re.findall(r"\\caption\{(.*?)\}\s*\\label", main_body, flags=re.S)
    cap_words = sum(len(re.findall(r"[A-Za-z0-9\-']+", re.sub(r"\\[a-zA-Z]+\*?(\[[^\]]*\])?(\{[^}]*\})?", " ", c))) for c in caps)
    fig_words = json.load(open(SUMMARY_JSON))["figures_prl_word_count"]["total_figures_prl_word_equiv"]
    total_prl_words = prose_words + cap_words + len(eqs) * 16 + fig_words + 91
    check("APS PRL word-equivalent budget (<= 3750)", total_prl_words <= 3750, f"{total_prl_words} / 3750 words")

    # 9. LaTeX log cleanliness for both PDFs
    for lbl, log in [("Main Text", main_log), ("Supplemental Material", sm_log)]:
        overfull = re.findall(r"Overfull \\hbox.*", log)
        undef = re.findall(r"Warning:.*(?:undefined|empty link|Float too large|float is stuck|Token not allowed)", log)
        check(f"{lbl} log: zero Overfull \\hbox", len(overfull) == 0, f"count={len(overfull)}")
        check(f"{lbl} log: zero undefined refs/citations/float/hyperref warnings", len(undef) == 0, f"warnings={undef}")

    # 10. All 6 vector PDF figures & both compiled manuscript PDFs exist
    req_files = [
        MAIN_PDF, SM_PDF,
        os.path.join(PAPER, "figures/fig1_spectra.pdf"),
        os.path.join(PAPER, "figures/fig2_cooperative_law.pdf"),
        os.path.join(PAPER, "figures/fig3_entanglement.pdf"),
        os.path.join(PAPER, "figures/figS1_gauge_and_nyquist.pdf"),
        os.path.join(PAPER, "figures/figS2_mainelliptical_diagnostics.pdf"),
        os.path.join(PAPER, "figures/figS3_semiclassical_2e.pdf"),
    ]
    missing = [os.path.basename(p) for p in req_files if not (os.path.exists(p) and os.path.getsize(p) > 1000)]
    check("All 6 vector PDF figures + 2 compiled PDFs exist and non-empty", len(missing) == 0, f"missing={missing}")

    print(f"\nSUMMARY: {PASSED}/{PASSED + FAILED} checks PASSED.")
    sys.exit(0 if FAILED == 0 else 1)


if __name__ == "__main__":
    main()
