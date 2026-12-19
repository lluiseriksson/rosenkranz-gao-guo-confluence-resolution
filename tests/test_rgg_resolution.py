"""Adversarial pytest suite for the Rosenkranz-Gao-Guo Conjecture resolution."""

import ast
import os
import sys
import sympy as sp
from sympy import Rational, Matrix, expand

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "verify"))

from verify_zero_float import (
    Rewriter,
    E_tup,
    L_tup,
    T_tup,
    mat_to_tup,
    is_L_mat,
    run_all_checks,
)


def test_ast_zero_float_strict():
    """Verify AST (0, 0, 0): no float literals, no float() calls, no math/numpy imports."""
    path = os.path.join(ROOT, "verify", "verify_zero_float.py")
    with open(path, encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=path)

    float_literals = 0
    float_calls = 0
    forbidden_imports = 0

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_literals += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
            elif isinstance(node.func, ast.Attribute) and node.func.attr == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in {"math", "numpy", "scipy", "cmath"}:
                    forbidden_imports += 1
        elif isinstance(node, ast.ImportFrom) and node.module:
            if node.module.split(".")[0] in {"math", "numpy", "scipy", "cmath"}:
                forbidden_imports += 1

    assert (float_literals, float_calls, forbidden_imports) == (0, 0, 0)


def test_negative_control_without_R2star_breaks_confluence():
    """Adversarial negative control: without R2*, A_1 E_2^* A_2 has two distinct normal forms."""
    rw = Rewriter(2)
    w = (("A", 1), ("M", E_tup(2, 2)), ("A", 2))
    reds = rw.one_step(w, include_KA=False, include_R2star=False)
    by_rule = {rn.split("@")[0]: ex for rn, ex in reds}
    nf_r2, ok1, _ = rw.reduce(by_rule["R2"], include_KA=False, include_R2star=False)
    nf_r5, ok2, _ = rw.reduce(by_rule["R5"], include_KA=False, include_R2star=False)
    assert ok1 and ok2
    assert nf_r2 != nf_r5
    assert nf_r2 == {}
    assert nf_r5 == {(("M", E_tup(2, 2)), ("A", 1), ("A", 2)): Rational(1)}


def test_positive_control_with_R2star_restores_confluence():
    """Adversarial positive control: adding R2* restores unique normal form 0 on A_1 E_2^* A_2."""
    rw = Rewriter(2)
    w = (("A", 1), ("M", E_tup(2, 2)), ("A", 2))
    reds = rw.one_step(w, include_KA=False, include_R2star=True)
    nfs = []
    for _, ex in reds:
        nf, ok, _ = rw.reduce(ex, include_KA=False, include_R2star=True, check_psi=True)
        assert ok
        nfs.append(nf)
    assert all(nf == {} for nf in nfs)


def test_sharpness_negative_control_nonzero_v():
    """Adversarial sharpness control: E_2^* A_1 L_1(c)^* A_2 is nonzero for every c != 0."""
    rw = Rewriter(2)
    for c_val in [Rational(1), Rational(-2), Rational(3, 5)]:
        w = (("M", E_tup(2, 2)), ("A", 1), ("M", L_tup(1, [c_val], 2)), ("A", 2))
        assert not rw.is_deep_zero_row(w)
        val = rw.eval_op({w: Rational(1)}, rw.xs[1] * rw.xs[2])
        assert expand(val - (c_val ** 2) * rw.xs[1] ** 4 / Rational(8)) == 0


def test_three_term_pole_cancellation_independence():
    """Adversarial control: K1 - K2 + K3 (which cancels at xi2=0) is still nonzero!"""
    rw = Rewriter(2)
    M10 = mat_to_tup(Matrix([[1, 0], [1, 0]]), 2)
    K1 = (("M", E_tup(2, 2)), ("A", 1), ("M", L_tup(1, [Rational(1)], 2)), ("A", 2))
    K2 = (("M", M10), ("A", 1), ("A", 2))
    K3 = (("M", M10), ("A", 1), ("M", L_tup(1, [Rational(-1)], 2)), ("A", 2))
    combo = {K1: Rational(1), K2: Rational(-1), K3: Rational(1)}
    # Evaluate on f(x1, x2) = x1 * x2: must be nonzero!
    val = rw.eval_op(combo, rw.xs[1] * rw.xs[2])
    assert val != 0


def test_full_zero_float_suite_and_tex_parity():
    """Run the full zero-float audit and TeX parity verification."""
    summary = run_all_checks()
    assert summary["disproof_3letter_pairs"] == 10
    assert summary["words_with_multiple_matches"] == 182
    assert summary["words_with_distinct_branches"] == 116
    assert summary["rule_applications"] == 2628
    assert summary["monomial_psi_comparisons"] == 3618
    assert summary["annihilation_steps"] == 876
    assert summary["exact_Q_rank_2d"] == summary["exact_Q_count_2d"] == 65
    assert summary["exact_Q_rank_3d"] == summary["exact_Q_count_3d"] == 37

    import check_tex_parity
    check_tex_parity.main(summary=summary)
