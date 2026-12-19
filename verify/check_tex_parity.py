#!/usr/bin/env python3
"""
Strict TeX parity audit for paper/main.tex against verify_zero_float.py and lean/RGGConfluence.lean.
Parses real LaTeX table cells, verifies all reported counts and Lean theorem names,
enforces canonical author spelling (Lluis Eriksson, zero accent), zero prose dashes,
and zero hardcoded commit SHAs.
"""

import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "verify"))
from verify_zero_float import run_all_checks


def main(summary=None):
    tex_path = os.path.join(ROOT, "paper", "main.tex")
    lean_path = os.path.join(ROOT, "lean", "RGGConfluence.lean")
    audit_path = os.path.join(ROOT, "lean", "AuditAxioms.lean")

    with open(tex_path, encoding="utf-8") as f:
        tex = f.read()
    with open(lean_path, encoding="utf-8") as f:
        lean_src = f.read()
    with open(audit_path, encoding="utf-8") as f:
        audit_src = f.read()

    # 1. Single \documentclass check
    assert tex.count(r"\documentclass") == 1, "Expected exactly one \\documentclass"

    # 2. Canonical author spelling: Lluis Eriksson, zero accented 'í' or \'i
    assert r"\author{Lluis Eriksson}" in tex, "Canonical author missing"
    assert "Lluís" not in tex and r"Llu\'is" not in tex and r"Llu\'{\i}s" not in tex, "Accented author found"

    # 3. Zero prose dashes (--, ---, em-dash, en-dash) outside LaTeX comments / CLI flags
    for lineno, line in enumerate(tex.splitlines(), 1):
        code = line.split("%", 1)[0]
        # Strip explicit CLI flag --check in \texttt{...}
        code_clean = code.replace("sha256sum --check SHA256SUMS", "")
        assert "---" not in code_clean, f"Triple dash at line {lineno}: {line}"
        assert "--" not in code_clean, f"Double dash at line {lineno}: {line}"
        assert "\u2014" not in code_clean, f"Em-dash at line {lineno}: {line}"
        assert "\u2013" not in code_clean, f"En-dash at line {lineno}: {line}"

    # 4. No hardcoded 40-char git commit SHAs
    assert re.search(r"\b[0-9a-f]{40}\b", tex) is None, "Hardcoded commit SHA found in main.tex"

    # 5. Never claim "axiom-free"
    assert "axiom-free" not in tex.lower(), "Forbidden phrase 'axiom-free' found"

    # 6. Parse Table A.2 (tab:lean) cells and verify exact 1-to-1 parity with AuditAxioms.lean & RGGConfluence.lean
    tab_lean_match = re.search(r"\\label\{tab:lean\}.*?\\midrule(.*?)\\bottomrule", tex, re.S)
    assert tab_lean_match is not None, "tab:lean not found"
    tab_lean_body = tab_lean_match.group(1)
    tex_lean_names = [
        m.group(1).replace(r"\_", "_")
        for m in re.finditer(r"(?m)^\\texttt\{([A-Za-z0-9\\\_]+)\}\s*&", tab_lean_body)
    ]
    audit_names = [
        m.group(1)
        for m in re.finditer(r"#print axioms RGGConfluence\.([A-Za-z0-9_]+)", audit_src)
    ]
    assert len(tex_lean_names) == 11, f"Expected 11 Lean theorems in tab:lean, got {len(tex_lean_names)}"
    assert tex_lean_names == audit_names, f"Lean table mismatch: {tex_lean_names} vs {audit_names}"
    for name in audit_names:
        assert re.search(rf"\btheorem\s+{re.escape(name)}\b", lean_src), f"Theorem {name} missing in RGGConfluence.lean"

    # 7. Parse Table A.1 (tab:scripts) and verify exact numerical parity with verify_zero_float.py
    if summary is None:
        summary = run_all_checks()
    tab_scripts_match = re.search(r"\\label\{tab:scripts\}.*?\\begin\{tabular\}.*?(.*?)\\end\{tabular\}", tex, re.S)
    assert tab_scripts_match is not None, "tab:scripts not found"
    tab_scripts = tab_scripts_match.group(1)

    expected_tokens = [
        f"${summary['disproof_3letter_pairs']}$ three-letter pairs",
        f"${summary['disproof_2letter_pairs']}$ two-letter pairs",
        f"${summary['deep_zero_row_witnesses']}$ deep zero-row witnesses",
        f"${summary['overlap_words_tested']}$ generated overlap words",
        f"${summary['words_with_multiple_matches']}$ multi-match words",
        f"${summary['words_with_distinct_branches']}$ words with distinct immediate branches",
        f"${summary['rule_applications']}$ rule applications",
        f"${summary['monomial_psi_comparisons']}$ strict monomial $\\Psi_n$-comparisons",
        f"${summary['annihilation_steps']}$ annihilation steps",
        f"${summary['exact_Q_rank_2d']}/{summary['exact_Q_count_2d']}$ (2D)",
        f"${summary['exact_Q_rank_3d']}/{summary['exact_Q_count_3d']}$ (3D)",
        f"total degree ${summary['formal_exponential_cancellation_verified_deg']}$",
    ]
    for tok in expected_tokens:
        assert tok in tab_scripts, f"Missing exact parity token in tab:scripts: {tok}"

    print("TEX_PARITY_OK: all 11 Lean theorems, 12 exact counts, zero dashes, canonical author verified.")


if __name__ == "__main__":
    main()
