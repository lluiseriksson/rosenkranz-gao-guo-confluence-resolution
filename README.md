# Disproof of the Rosenkranz-Gao-Guo Confluence Conjecture and Convergent Normal Forms for Polynomial Partial Integral Operators

**Author:** Lluis Eriksson

This repository contains the manuscript, zero-float exact rational verification scripts, 55-digit high-precision cross-checks, adversarial `pytest` suite, and Pure-`Init` Lean 4.36.0 formalization resolving Conjecture 4.12 (`conj:confluence`) and Theorems 4.10-4.11 of M. Rosenkranz, X. Gao, and L. Guo, *An Algebraic Study of Multivariable Integration and Linear Substitution* (`arXiv:1503.01694`; *J. Algebra Appl.* 18 (2019), 1950207).

## Quick Verification

```bash
python verify/verify_zero_float.py
python verify/hp_check.py
python verify/check_tex_parity.py
pytest -W error
cd lean && lake build && lake env lean AuditAxioms.lean
sha256sum --check SHA256SUMS
```

## Repository Layout

- `paper/main.tex`, `paper/main.pdf`: Complete self-contained manuscript.
- `figures/make_figures.py`, `figures/*.pdf`: Vector figures for the manuscript.
- `verify/verify_zero_float.py`: AST `(0,0,0)` zero-float exact-`Q` symbolic audit.
- `verify/hp_check.py`: 55-digit `mpmath` Gauss-Legendre integral cross-checks.
- `verify/check_tex_parity.py`: Automated TeX table/count/Lean parity checker.
- `tests/test_rgg_resolution.py`: Adversarial positive and negative `pytest` suite.
- `lean/RGGConfluence.lean`, `lean/AuditAxioms.lean`: Pure-`Init` Lean 4.36.0 formalization (29 theorem declarations, 11 selected principal theorems audited by `#print axioms`, `-DwarningAsError=true`, axioms subset of `{propext, Quot.sound}`).
- `SHA256SUMS`: Linux LF file integrity manifest.
