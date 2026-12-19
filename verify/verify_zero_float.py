#!/usr/bin/env python3
"""
Exact zero-float verification suite for the complete resolution of the
Rosenkranz-Gao-Guo Conjecture (arXiv:1503.01694, Conj. 4.12 / JAA 2019).

Uses strictly exact rational arithmetic (fractions.Fraction and sympy.Rational).
Zero floating-point literals, zero float() calls, zero numpy/math imports.
"""

from fractions import Fraction
import json
import sympy as sp
from sympy import symbols, Rational, Matrix, expand, integrate, Poly


def make_vars(n):
    return [None] + [symbols(f"x{i}") for i in range(1, n + 1)]


def mat_to_tup(M, n):
    return tuple(tuple(Rational(M[i, j]) for j in range(n)) for i in range(n))


def tup_to_mat(T):
    return Matrix([[c for c in row] for row in T])


def eye_tup(n):
    return mat_to_tup(sp.eye(n), n)


def E_tup(j, n):
    M = sp.eye(n)
    M[j - 1, j - 1] = 0
    return mat_to_tup(M, n)


def L_tup(i, w, n):
    M = sp.eye(n)
    for idx, val in enumerate(w):
        M[i + idx, i - 1] = Rational(val)
    return mat_to_tup(M, n)


def T_tup(i, v, n):
    M = sp.eye(n)
    pos = 0
    for c in range(n):
        if c != i - 1:
            M[i - 1, c] = Rational(v[pos])
            pos += 1
    return mat_to_tup(M, n)


def is_L_mat(T, j, n):
    for r in range(n):
        for c in range(n):
            if c == j - 1:
                if r < j - 1 and T[r][c] != 0:
                    return None
                if r == j - 1 and T[r][c] != 1:
                    return None
            else:
                expected = 1 if r == c else 0
                if T[r][c] != expected:
                    return None
    return [T[r][j - 1] for r in range(j, n)]


def subst_poly(f, T, xs, n):
    subs_d = {
        xs[i + 1]: sum(T[i][j] * xs[j + 1] for j in range(n))
        for i in range(n)
    }
    return expand(f.subs(subs_d, simultaneous=True))


def int_poly(i, f, xs):
    t = symbols("_t")
    return expand(integrate(f.subs(xs[i], t), (t, 0, xs[i])))


def poly_vars(f, xs, n):
    return {i for i in range(1, n + 1) if xs[i] in f.free_symbols}


def poly_to_monoms(f, xs):
    f = expand(f)
    if f == 0:
        return []
    p = Poly(f, *xs[1:])
    res = []
    for deg, c in p.terms():
        m = sp.Integer(1)
        for idx, d in enumerate(deg):
            if d:
                m *= xs[idx + 1] ** d
        res.append((Rational(c), m))
    return res


class Rewriter:
    def __init__(self, n):
        self.n = n
        self.xs = make_vars(n)
        self.I_TUP = eye_tup(n)

    def norm_word(self, tokens):
        out = [(Rational(1), [])]
        for kind, val in tokens:
            if kind == "B":
                monoms = poly_to_monoms(val, self.xs)
                if not monoms:
                    return []
                new_out = []
                for c0, w0 in out:
                    for cm, m in monoms:
                        w = list(w0)
                        if w and w[-1][0] == "B":
                            m2 = expand(w[-1][1] * m)
                            if m2 == 1:
                                w.pop()
                            else:
                                w[-1] = ("B", m2)
                        else:
                            if m != 1:
                                w.append(("B", m))
                        new_out.append((c0 * cm, w))
                out = new_out
            elif kind == "M":
                if val == self.I_TUP:
                    continue
                for _, w in out:
                    if w and w[-1][0] == "M":
                        M_prod = mat_to_tup(
                            tup_to_mat(val) * tup_to_mat(w[-1][1]), self.n
                        )
                        if M_prod == self.I_TUP:
                            w.pop()
                        else:
                            w[-1] = ("M", M_prod)
                    else:
                        w.append(("M", val))
            elif kind == "A":
                for _, w in out:
                    w.append((kind, val))
        return [(c, tuple(w)) for c, w in out if c != 0]

    def add_expr(self, acc, items, scale=Rational(1)):
        for c, w in items:
            nc = acc.get(w, Rational(0)) + scale * c
            if nc == 0:
                acc.pop(w, None)
            else:
                acc[w] = nc

    def eval_op(self, expr_dict, f):
        total = sp.Integer(0)
        for w, c in expr_dict.items():
            cur = f
            for kind, val in reversed(w):
                if kind == "B":
                    cur = expand(val * cur)
                elif kind == "M":
                    cur = subst_poly(cur, val, self.xs, self.n)
                elif kind == "A":
                    cur = int_poly(val, cur, self.xs)
            total += c * cur
        return expand(total)

    def is_deep_zero_row(self, w):
        n_tok = len(w)
        for idx in range(n_tok):
            if w[idx][0] != "M":
                continue
            T = w[idx][1]
            zero_rows = {
                r + 1
                for r in range(self.n)
                if all(T[r][c] == 0 for c in range(self.n))
            }
            if not zero_rows:
                continue
            pos = idx + 1
            active_zero = set(zero_rows)
            prev_i = 0
            while pos < n_tok and w[pos][0] == "A":
                i_s = w[pos][1]
                if i_s <= prev_i:
                    break
                if i_s in active_zero:
                    return True
                prev_i = i_s
                pos += 1
                if (
                    pos < n_tok
                    and w[pos][0] == "B"
                    and poly_vars(w[pos][1], self.xs, self.n).issubset({i_s})
                ):
                    pos += 1
                if pos < n_tok and w[pos][0] == "M":
                    lv = is_L_mat(w[pos][1], i_s, self.n)
                    if lv is not None:
                        for r in range(i_s + 1, self.n + 1):
                            if lv[r - i_s - 1] != 0:
                                active_zero.discard(r)
                        pos += 1
                    else:
                        break
        return False

    def psi_n(self, w):
        segs = []
        indices = []
        cur = []
        for tok in w:
            if tok[0] == "A":
                segs.append(cur)
                indices.append(tok[1])
                cur = []
            else:
                cur.append(tok)
        segs.append(cur)
        r = len(indices)

        def seg_phi(seg, idx_i):
            mats = [tok[1] for tok in seg if tok[0] == "M"]
            m = len(mats)
            first_elim = (
                1 if (m >= 1 and is_L_mat(mats[0], idx_i, self.n) is not None) else 0
            )
            nu = m - first_elim
            inv = 0
            seen_m = 0
            for tok in seg:
                if tok[0] == "M":
                    seen_m += 1
                elif tok[0] == "B":
                    inv += seen_m
            bad = (
                1
                if (
                    len(seg) >= 1
                    and seg[0][0] == "B"
                    and not poly_vars(seg[0][1], self.xs, self.n).issubset({idx_i})
                )
                else 0
            )
            return (nu, self.n - idx_i, len(seg), inv, bad)

        def seg0_phi(seg):
            inv = 0
            seen_m = 0
            for tok in seg:
                if tok[0] == "M":
                    seen_m += 1
                elif tok[0] == "B":
                    inv += seen_m
            return (len(seg), inv)

        phis = tuple(seg_phi(segs[s], indices[s - 1]) for s in range(r, 0, -1))
        return (r,) + phis + (seg0_phi(segs[0]),)

    def one_step(self, w, include_KA=False, include_R2star=False):
        n_tok = len(w)
        results = []

        def wrap(start, end, rep_list):
            acc = {}
            pre = list(w[:start])
            post = list(w[end:])
            for c, mid in rep_list:
                self.add_expr(acc, self.norm_word(pre + mid + post), c)
            return acc

        if include_R2star and self.is_deep_zero_row(w):
            results.append(("R2*", {}))

        for idx in range(n_tok):
            # Rule 1
            if idx + 1 < n_tok and w[idx][0] == "M" and w[idx + 1][0] == "B":
                T = w[idx][1]
                g = w[idx + 1][1]
                gM = subst_poly(g, T, self.xs, self.n)
                results.append(
                    (f"R1@{idx}", wrap(idx, idx + 2, [(Rational(1), [("B", gM), ("M", T)])]))
                )

            # Rule 2 (when include_R2star=True, R2* replaces R2 and subsumes k = 1)
            if (not include_R2star) and idx + 1 < n_tok and w[idx][0] == "M" and w[idx + 1][0] == "A":
                T = w[idx][1]
                i = w[idx + 1][1]
                if all(T[i - 1][c] == 0 for c in range(self.n)):
                    results.append((f"R2@{idx}", {}))

            # Rule 3/4
            if idx + 1 < n_tok and w[idx][0] == "A" and w[idx + 1][0] == "B":
                j = w[idx][1]
                g = w[idx + 1][1]
                p = Poly(g, self.xs[j])
                deg_j = p.degree()
                g_j = self.xs[j] ** deg_j
                g_other = expand(g / g_j)
                if g_other != 1:
                    results.append(
                        (
                            f"R3/4@{idx}",
                            wrap(
                                idx,
                                idx + 2,
                                [(Rational(1), [("B", g_other), ("A", j), ("B", g_j)])],
                            ),
                        )
                    )

            # K[A] commutativity
            if include_KA and idx + 1 < n_tok and w[idx][0] == "A" and w[idx + 1][0] == "A":
                j = w[idx][1]
                i = w[idx + 1][1]
                if j > i:
                    results.append(
                        (f"KA@{idx}", wrap(idx, idx + 2, [(Rational(1), [("A", i), ("A", j)])]))
                    )

            # Rules 5 & 6
            if w[idx][0] == "A":
                j = w[idx][1]
                pos = idx + 1
                g = sp.Integer(1)
                if pos < n_tok and w[pos][0] == "B":
                    if poly_vars(w[pos][1], self.xs, self.n).issubset({j}):
                        g = w[pos][1]
                        pos += 1
                    else:
                        pos = -1
                if pos != -1 and pos < n_tok and w[pos][0] == "M":
                    T = w[pos][1]
                    if is_L_mat(T, j, self.n) is None:
                        nz = [k + 1 for k in range(self.n) if T[k][j - 1] != 0]
                        if not nz:
                            ig = int_poly(j, g, self.xs)
                            results.append(
                                (
                                    f"R6@{idx}",
                                    wrap(idx, pos + 1, [(Rational(1), [("B", ig), ("M", T)])]),
                                )
                            )
                        else:
                            i = nz[0]
                            Mij = T[i - 1][j - 1]
                            l = [T[k - 1][j - 1] / Mij for k in range(i + 1, self.n + 1)]
                            Mtilde = mat_to_tup(
                                tup_to_mat(L_tup(i, [-v for v in l], self.n)) * tup_to_mat(T),
                                self.n,
                            )
                            arg = self.xs[j] - sum(
                                (T[i - 1][r - 1] / Mij) * self.xs[r]
                                for r in range(1, self.n + 1)
                                if r != j
                            )
                            gtilde = expand(g.subs(self.xs[j], arg))
                            p = Poly(gtilde, self.xs[j])
                            rep = []
                            Ej = E_tup(j, self.n)
                            Lil = L_tup(i, l, self.n)
                            for deg, gp in p.terms():
                                gam_i = (self.xs[i] / Mij) ** deg[0]
                                rep.append(
                                    (
                                        Rational(1) / Mij,
                                        [("B", gp), ("M", Mtilde), ("A", i), ("B", gam_i), ("M", Lil)],
                                    )
                                )
                                rep.append(
                                    (
                                        -Rational(1) / Mij,
                                        [
                                            ("B", gp),
                                            ("M", Ej),
                                            ("M", Mtilde),
                                            ("A", i),
                                            ("B", gam_i),
                                            ("M", Lil),
                                        ],
                                    )
                                )
                            results.append((f"R5@{idx}", wrap(idx, pos + 1, rep)))

            # Rules 7, 8, 9 (with maximal line-integrator matching)
            if w[idx][0] == "A":
                j = w[idx][1]
                p1 = idx + 1
                h = sp.Integer(1)
                if p1 < n_tok and w[p1][0] == "B":
                    if poly_vars(w[p1][1], self.xs, self.n).issubset({j}):
                        h = w[p1][1]
                        p1 += 1
                    else:
                        continue
                wvec = [Rational(0)] * (self.n - j)
                has_w = False
                if p1 < n_tok and w[p1][0] == "M":
                    lv = is_L_mat(w[p1][1], j, self.n)
                    if lv is not None:
                        wvec = lv
                        has_w = True
                        p1 += 1
                    else:
                        continue
                if p1 < n_tok and w[p1][0] == "A":
                    i = w[p1][1]
                    p2 = p1 + 1
                    g = sp.Integer(1)
                    if p2 < n_tok and w[p2][0] == "B":
                        if poly_vars(w[p2][1], self.xs, self.n).issubset({i}):
                            g = w[p2][1]
                            p2 += 1
                        else:
                            if i == j and not has_w:
                                ih = int_poly(j, h, self.xs)
                                rep = [
                                    (Rational(1), [("B", ih), ("A", j)]),
                                    (Rational(-1), [("A", j), ("B", ih)]),
                                ]
                                results.append((f"R9@{idx}", wrap(idx, p1 + 1, rep)))
                            continue
                    vvec = [Rational(0)] * (self.n - i)
                    if p2 < n_tok and w[p2][0] == "M":
                        lv2 = is_L_mat(w[p2][1], i, self.n)
                        if lv2 is not None:
                            vvec = lv2
                            p2 += 1
                    if i == j and not has_w:
                        ih = int_poly(j, h, self.xs)
                        rep = [
                            (Rational(1), [("B", ih), ("A", j)]),
                            (Rational(-1), [("A", j), ("B", ih)]),
                        ]
                        results.append((f"R9@{idx}", wrap(idx, p1 + 1, rep)))
                    elif i < j:
                        vp = list(vvec)
                        vj = vvec[j - i - 1]
                        for m in range(j + 1, self.n + 1):
                            vp[m - i - 1] = vvec[m - i - 1] - wvec[m - j - 1] * vj
                        htilde = expand(h.subs(self.xs[j], self.xs[j] - vj * self.xs[i]))
                        p = Poly(htilde, self.xs[j])
                        Ej = E_tup(j, self.n)
                        Livp = L_tup(i, vp, self.n)
                        Ljw = L_tup(j, wvec, self.n)
                        rep = []
                        for deg, etp in p.terms():
                            et = self.xs[j] ** deg[0]
                            etp_g = expand(g * etp)
                            rep.append(
                                (
                                    Rational(1),
                                    [("A", i), ("B", etp_g), ("M", Livp), ("A", j), ("B", et), ("M", Ljw)],
                                )
                            )
                            rep.append(
                                (
                                    Rational(-1),
                                    [
                                        ("M", Ej),
                                        ("A", i),
                                        ("B", etp_g),
                                        ("M", Livp),
                                        ("A", j),
                                        ("B", et),
                                        ("M", Ljw),
                                    ],
                                )
                            )
                        results.append((f"R7@{idx}", wrap(idx, p2, rep)))
                    elif i == j and has_w:
                        ks = [idx2 + i + 1 for idx2, val in enumerate(wvec) if val != 0]
                        k = ks[0]
                        wk = wvec[k - i - 1]
                        wp = [wvec[m - i - 1] / wk for m in range(k + 1, self.n + 1)]
                        wbar = [wk if m == k else Rational(0) for m in range(i + 1, self.n + 1)]
                        vp = list(vvec)
                        vk = vvec[k - i - 1]
                        for m in range(k + 1, self.n + 1):
                            vp[m - i - 1] = vvec[m - i - 1] - wp[m - k - 1] * vk
                        xn1 = symbols("_xn1")
                        arg = (
                            -(vp[k - i - 1] / wk) * self.xs[i]
                            + (Rational(1) / wk) * self.xs[k]
                            - (Rational(1) / wk) * xn1
                        )
                        htilde = expand(h.subs(self.xs[i], arg) / wk)
                        p = Poly(htilde, self.xs[i], self.xs[k], xn1)
                        Lk_inv = L_tup(k, [-u for u in wp], self.n)
                        Lk_wp = L_tup(k, wp, self.n)
                        Li_wb = L_tup(i, wbar, self.n)
                        Li_vp = L_tup(i, vp, self.n)
                        Li_vpw = L_tup(i, [a + b for a, b in zip(vp, wbar)], self.n)
                        rep = []
                        for (di, dk, dn1), c0 in p.terms():
                            chi_p = expand(g * self.xs[i] ** di)
                            chi = self.xs[k] ** dk
                            chi_pp_k = self.xs[k] ** dn1
                            rep.append(
                                (
                                    Rational(c0),
                                    [
                                        ("M", Lk_inv),
                                        ("B", chi_pp_k),
                                        ("M", Li_wb),
                                        ("A", i),
                                        ("B", chi_p),
                                        ("M", Li_vp),
                                        ("A", k),
                                        ("B", chi),
                                        ("M", Lk_wp),
                                    ],
                                )
                            )
                            rep.append(
                                (
                                    -Rational(c0),
                                    [
                                        ("M", Lk_inv),
                                        ("B", chi_pp_k),
                                        ("A", i),
                                        ("B", chi_p),
                                        ("M", Li_vpw),
                                        ("A", k),
                                        ("B", chi),
                                        ("M", Lk_wp),
                                    ],
                                )
                            )
                        results.append((f"R8@{idx}", wrap(idx, p2, rep)))
        return results

    def reduce(self, expr, include_KA=False, include_R2star=False, max_steps=4000, check_psi=False):
        cur = dict(expr)
        rule_apps = 0
        psi_comparisons = 0
        annihilations = 0
        while rule_apps < max_steps:
            changed = False
            for w in sorted(list(cur.keys()), key=str):
                if include_R2star and self.is_deep_zero_row(w):
                    cur.pop(w)
                    changed = True
                    rule_apps += 1
                    annihilations += 1
                    break
                reds = self.one_step(w, include_KA=include_KA, include_R2star=include_R2star)
                if reds:
                    c = cur.pop(w)
                    p0 = self.psi_n(w) if check_psi else None
                    _, rep = reds[0]
                    rule_apps += 1
                    if not rep:
                        annihilations += 1
                    for rw, rc in rep.items():
                        if check_psi:
                            assert self.psi_n(rw) < p0, f"psi_n failed: {w} -> {rw}"
                            psi_comparisons += 1
                        nc = cur.get(rw, Rational(0)) + c * rc
                        if nc == 0:
                            cur.pop(rw, None)
                        else:
                            cur[rw] = nc
                    changed = True
                    break
            if not changed:
                return cur, True, {
                    "rule_apps": rule_apps,
                    "psi_comparisons": psi_comparisons,
                    "annihilations": annihilations,
                }
        return cur, False, {
            "rule_apps": rule_apps,
            "psi_comparisons": psi_comparisons,
            "annihilations": annihilations,
        }


def verify_exact_rational_rank(rw, vol_ints, test_monoms):
    """Exact Gaussian elimination over Q (fractions.Fraction)."""
    pivots = {}
    for w in vol_ints:
        vec = {}
        for tm_i, tm in enumerate(test_monoms):
            res = rw.eval_op({w: Rational(1)}, tm)
            if res == 0:
                continue
            p = Poly(res, *rw.xs[1:])
            for mon, coeff in p.terms():
                rk = (tm_i, mon)
                r = Rational(coeff)
                vec[rk] = Fraction(int(r.p), int(r.q))
        while vec:
            r = min(vec.keys())
            v = vec[r]
            if r in pivots:
                pvec = pivots[r]
                for pr, pv in pvec.items():
                    nv = vec.get(pr, Fraction(0)) - v * pv
                    if nv == 0:
                        vec.pop(pr, None)
                    else:
                        vec[pr] = nv
            else:
                inv = Fraction(1) / v
                pivots[r] = {pr: pv * inv for pr, pv in vec.items()}
                break
        else:
            return len(pivots), False
    return len(pivots), True


def run_all_checks():
    summary = {}

    # 1. Verify Theorem 1 (Disproof of Conjecture 4.12) across n = 2, 3, 4
    disproof_3letter = 0
    disproof_2letter = 0
    for n in [2, 3, 4]:
        rw = Rewriter(n)
        test_f = sp.Integer(1)
        for k in range(1, n + 1):
            test_f += rw.xs[k] ** 2
        if n >= 2:
            test_f += rw.xs[1] * rw.xs[2]
        if n >= 3:
            test_f += rw.xs[1] * rw.xs[2] * rw.xs[3]
        for i in range(1, n):
            for j in range(i + 1, n + 1):
                w3 = (("A", i), ("M", E_tup(j, n)), ("A", j))
                reds = rw.one_step(w3, include_KA=False, include_R2star=False)
                by_rule = {rn.split("@")[0]: ex for rn, ex in reds}
                assert "R2" in by_rule and "R5" in by_rule
                nf_r2, ok1, _ = rw.reduce(by_rule["R2"], include_KA=False, include_R2star=False)
                nf_r5, ok2, _ = rw.reduce(by_rule["R5"], include_KA=False, include_R2star=False)
                assert ok1 and ok2
                assert nf_r2 == {}
                expected_vi = (("M", E_tup(j, n)), ("A", i), ("A", j))
                assert nf_r5 == {expected_vi: Rational(1)}
                assert rw.one_step(expected_vi, include_KA=False, include_R2star=False) == []
                assert rw.one_step(expected_vi, include_KA=True, include_R2star=False) == []
                assert rw.eval_op(nf_r5, test_f) == 0
                assert rw.is_deep_zero_row(expected_vi)
                disproof_3letter += 1

                w2 = (("A", j), ("A", i))
                reds2 = rw.one_step(w2, include_KA=True, include_R2star=False)
                by2 = {rn.split("@")[0]: ex for rn, ex in reds2}
                assert "KA" in by2 and "R7" in by2
                nf_ka, ok3, _ = rw.reduce(by2["KA"], include_KA=True, include_R2star=False)
                nf_r7, ok4, _ = rw.reduce(by2["R7"], include_KA=True, include_R2star=False)
                assert ok3 and ok4
                assert nf_ka == {(("A", i), ("A", j)): Rational(1)}
                assert nf_r7 == {
                    (("A", i), ("A", j)): Rational(1),
                    expected_vi: Rational(-1),
                }
                disproof_2letter += 1

    # Deep zero-row family for r = 2, 3, 4
    rw4 = Rewriter(4)
    deep_witnesses = [
        (
            ("M", mat_to_tup(Matrix([[1, 1, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]), 4)),
            ("A", 1),
            ("M", L_tup(1, [0, 2, 0], 4)),
            ("A", 2),
        ),
        (
            ("M", E_tup(3, 4)),
            ("A", 1),
            ("M", L_tup(1, [1, 0, 0], 4)),
            ("A", 2),
            ("A", 3),
        ),
        (
            ("M", E_tup(4, 4)),
            ("A", 1),
            ("M", L_tup(1, [1, 0, 0], 4)),
            ("A", 2),
            ("M", L_tup(2, [-1, 0], 4)),
            ("A", 3),
            ("A", 4),
        ),
    ]
    test_f4 = rw4.xs[1] * rw4.xs[2] + rw4.xs[3] * rw4.xs[4] + rw4.xs[1] * rw4.xs[3] + 1
    for dw in deep_witnesses:
        assert rw4.one_step(dw, include_KA=True, include_R2star=False) == []
        assert rw4.eval_op({dw: Rational(1)}, test_f4) == 0
        assert rw4.is_deep_zero_row(dw)

    summary["disproof_3letter_pairs"] = disproof_3letter
    summary["disproof_2letter_pairs"] = disproof_2letter
    summary["deep_zero_row_witnesses"] = len(deep_witnesses)

    # 2. Verify transcription typos in Propositions 4.2 and 4.7
    rw3 = Rewriter(3)
    x1, x2, x3 = rw3.xs[1], rw3.xs[2], rw3.xs[3]
    M_p42 = mat_to_tup(Matrix([[0, 2, 0], [1, 3, 0], [0, 0, 1]]), 3)
    f_p42 = x1 * x2
    lhs_p42 = int_poly(2, x2 * subst_poly(f_p42, M_p42, rw3.xs, 3), rw3.xs)
    r5_expr = dict(rw3.one_step((("A", 2), ("B", x2), ("M", M_p42)))[0][1])
    rhs_p42_sound = rw3.eval_op(r5_expr, f_p42)
    assert expand(lhs_p42 - rhs_p42_sound) == 0

    Mtilde_p42 = mat_to_tup(tup_to_mat(L_tup(1, [Rational(-3, 2), 0], 3)) * tup_to_mat(M_p42), 3)
    L1_p42 = L_tup(1, [Rational(3, 2), 0], 3)
    verbatim_expr = {
        (("M", Mtilde_p42), ("A", 1), ("B", x2), ("M", L1_p42)): Rational(1, 4),
        (
            ("M", mat_to_tup(tup_to_mat(Mtilde_p42) * tup_to_mat(E_tup(2, 3)), 3)),
            ("A", 1),
            ("B", x2),
            ("M", L1_p42),
        ): Rational(-1, 4),
    }
    rhs_p42_verbatim = rw3.eval_op(verbatim_expr, f_p42)
    assert expand(lhs_p42 - rhs_p42_verbatim) != 0

    # Also verify Rule 8 (Prop 4.7) sound vs missing 1/w_k factor
    w8 = (("A", 1), ("B", x1), ("M", L_tup(1, [2, 3], 3)), ("A", 1), ("B", x1), ("M", L_tup(1, [1, -1], 3)))
    r8_expr = dict(rw3.one_step(w8)[0][1])
    f_p47 = x1 * x2 + x2 * x3 + 1
    assert expand(rw3.eval_op({w8: Rational(1)}, f_p47) - rw3.eval_op(r8_expr, f_p47)) == 0
    assert expand(rw3.eval_op({w8: Rational(1)}, f_p47) - 2 * rw3.eval_op(r8_expr, f_p47)) != 0

    # 3. Verify Theorem 2(a): Counterexamples to RGG's stated term order in Theorem 4.10
    def rgg_N(M, idx_j):
        cnt = 0
        for r in range(idx_j - 1):
            if M[r][idx_j - 1] != 0:
                cnt += 1
        if M[idx_j - 1][idx_j - 1] != 1:
            cnt += 1
        return cnt

    M_o1 = mat_to_tup(Matrix([[1, 0], [1, 2]]), 2)
    assert is_L_mat(M_o1, 1, 2) is None
    assert rgg_N(M_o1, 1) == 0
    M_o2 = mat_to_tup(Matrix([[1, 1], [1, 0]]), 2)
    assert is_L_mat(M_o2, 1, 2) is None
    assert rgg_N(M_o2, 1) == 0
    T1_mat = T_tup(1, [1], 2)
    assert rgg_N(T1_mat, 1) == 0
    assert rgg_N(T1_mat, 2) == 1
    summary["term_order_counterexamples_verified"] = True

    # 4. Verify Theorem 2(b) & Theorem 3: Strict descent of psi_n + Confluence of R^*_RGG on 721 overlaps
    mats3 = [
        E_tup(1, 3), E_tup(2, 3), E_tup(3, 3),
        mat_to_tup(Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]]), 3),
        mat_to_tup(Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]]), 3),
        mat_to_tup(Matrix([[1, 2, 0], [0, 0, 0], [0, 0, 1]]), 3),
        mat_to_tup(Matrix([[1, 0, 0], [0, 0, 0], [2, 0, 1]]), 3),
        mat_to_tup(Matrix([[0, 0, 0], [1, 2, 0], [0, 1, 1]]), 3),
        mat_to_tup(Matrix([[1, 1, 0], [1, 1, 0], [0, 0, 1]]), 3),
        mat_to_tup(Matrix([[1, 0, 0], [1, 0, 0], [0, 0, 0]]), 3),
        mat_to_tup(Matrix([[1, 1, 1], [0, 1, 1], [0, 0, 1]]), 3),
        mat_to_tup(Matrix([[2, 0, 0], [0, 3, 0], [0, 0, 1]]), 3),
        mat_to_tup(Matrix([[1, 2, 1], [1, 1, 0], [0, 1, 2]]), 3),
        mat_to_tup(Matrix([[0, 1, 1], [0, 0, 1], [0, 0, 0]]), 3),
        mat_to_tup(Matrix([[1, 1, 0], [0, 1, 0], [1, 1, 0]]), 3),
        mat_to_tup(Matrix([[0, 1, 0], [1, 1, 0], [0, 0, 0]]), 3),
    ]

    overlap_words = []
    for M1 in mats3[:10]:
        for M2 in mats3[:10]:
            for j in [1, 2, 3]:
                overlap_words.append([("M", M1), ("A", j), ("M", M2)])
    for M1 in mats3:
        for j in [1, 2, 3]:
            for i in [1, 2, 3]:
                overlap_words.append([("A", j), ("M", M1), ("A", i)])
    for M1 in mats3:
        for j, i in [(2, 1), (3, 1), (3, 2), (1, 1), (2, 2)]:
            toks = [("M", M1), ("A", j)]
            if j == i:
                toks.append(("M", L_tup(j, [1, 0] if j == 1 else [1], 3)))
            toks.append(("A", i))
            if i == 1:
                toks.append(("M", L_tup(1, [1, -1], 3)))
            overlap_words.append(toks)
    for M1 in mats3:
        for j, i in [(2, 1), (3, 2), (1, 1), (2, 2)]:
            toks = [("A", j)]
            if j == i:
                toks.append(("M", L_tup(j, [1, 2] if j == 1 else [2], 3)))
            toks.append(("A", i))
            toks.append(("M", M1))
            overlap_words.append(toks)
    for M1 in mats3:
        for v1 in [[0, 0], [1, 0], [0, 1], [1, 1]]:
            for v2 in [[0], [1]]:
                overlap_words.append(
                    [("M", M1), ("A", 1), ("M", L_tup(1, v1, 3)), ("A", 2), ("M", L_tup(2, v2, 3)), ("A", 3)]
                )
    for k, j, i in [(3, 2, 1), (2, 2, 1), (2, 1, 1), (3, 1, 1), (1, 1, 1)]:
        toks = [("A", k), ("B", rw3.xs[k])]
        if k == j:
            toks.append(("M", L_tup(k, [1, 2] if k == 1 else [1], 3)))
        toks += [("A", j), ("B", rw3.xs[j])]
        if j == i:
            toks.append(("M", L_tup(j, [-1, 3] if j == 1 else [2], 3)))
        toks += [("A", i), ("B", rw3.xs[i])]
        overlap_words.append(toks)

    words_with_multiple_matches = 0
    words_with_distinct_branches = 0
    total_rule_applications = 0
    total_monomial_psi_comparisons = 0
    total_annihilations = 0
    for toks in overlap_words:
        init = {w: c for c, w in rw3.norm_word(toks)}
        if not init:
            continue
        w0 = next(iter(init.keys()))
        reds = rw3.one_step(w0, include_KA=False, include_R2star=True)
        if len(reds) <= 1:
            continue
        words_with_multiple_matches += 1
        distinct_immediate = {frozenset((mw, mc) for mw, mc in ex1.items()) for _, ex1 in reds}
        if len(distinct_immediate) >= 2:
            words_with_distinct_branches += 1
        nfs = []
        p_init = rw3.psi_n(w0)
        for rname, ex1 in reds:
            total_rule_applications += 1
            if not ex1:
                total_annihilations += 1
            else:
                for rw_w in ex1.keys():
                    assert rw3.psi_n(rw_w) < p_init
                    total_monomial_psi_comparisons += 1
            nf, ok, st = rw3.reduce(ex1, include_KA=False, include_R2star=True, check_psi=True)
            assert ok, f"Non-termination on {w0} via {rname}"
            total_rule_applications += st["rule_apps"]
            total_monomial_psi_comparisons += st["psi_comparisons"]
            total_annihilations += st["annihilations"]
            nfs.append(nf)
        for nf in nfs[1:]:
            assert nf == nfs[0], f"Confluence failure with R2* on {w0}"

    summary["overlap_words_tested"] = len(overlap_words)
    summary["words_with_multiple_matches"] = words_with_multiple_matches
    summary["words_with_distinct_branches"] = words_with_distinct_branches
    summary["rule_applications"] = total_rule_applications
    summary["monomial_psi_comparisons"] = total_monomial_psi_comparisons
    summary["annihilation_steps"] = total_annihilations

    # 5. Exact Rational Linear Independence over Q (2D & 3D adversarial suites)
    rw2 = Rewriter(2)

    def m2(a, b, c, d):
        return mat_to_tup(Matrix([[a, b], [c, d]]), 2)

    mats2 = [
        eye_tup(2), E_tup(1, 2), E_tup(2, 2),
        m2(1, 0, -1, 0),
        m2(1, 0, 1, 0),
        m2(1, 1, 0, 1),
        m2(2, 0, 0, 1),
    ]
    vi_2d = []
    for M in mats2:
        vi_2d.append((("M", M),) if M != eye_tup(2) else ())
        if M[0][0] != 0 or M[0][1] != 0:
            for b1 in [sp.Integer(1), rw2.xs[1]]:
                for v in [Rational(0), Rational(1)]:
                    w = []
                    if M != eye_tup(2):
                        w.append(("M", M))
                    w.append(("A", 1))
                    if b1 != 1:
                        w.append(("B", b1))
                    if v != 0:
                        w.append(("M", L_tup(1, [v], 2)))
                    w = tuple(w)
                    if not rw2.is_deep_zero_row(w):
                        vi_2d.append(w)
        if M[0][0] != 0 or M[0][1] != 0:
            for v in [Rational(0), Rational(1), Rational(-1)]:
                for b2 in [sp.Integer(1), rw2.xs[2]]:
                    w = []
                    if M != eye_tup(2):
                        w.append(("M", M))
                    w.append(("A", 1))
                    if v != 0:
                        w.append(("M", L_tup(1, [v], 2)))
                    w.append(("A", 2))
                    if b2 != 1:
                        w.append(("B", b2))
                    w = tuple(w)
                    if not rw2.is_deep_zero_row(w):
                        vi_2d.append(w)
    vi_2d = list(dict.fromkeys(vi_2d))
    monoms_2d = [
        rw2.xs[1] ** a * rw2.xs[2] ** b
        for deg in range(7)
        for a in range(deg + 1)
        for b in [deg - a]
    ]
    rk_2d, ok_2d = verify_exact_rational_rank(rw2, vi_2d, monoms_2d)
    assert ok_2d and rk_2d == len(vi_2d)

    mats3_adv = [
        eye_tup(3), E_tup(2, 3), E_tup(3, 3),
        mat_to_tup(Matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]]), 3),
        mat_to_tup(Matrix([[1, 0, 0], [-1, 0, 0], [0, 0, 1]]), 3),
        mat_to_tup(Matrix([[1, 0, 0], [-1, 0, 0], [1, 0, 0]]), 3),
    ]
    vi_3d = []
    for M in mats3_adv:
        for v1 in [[0, 0], [1, 0], [0, 1], [1, 1]]:
            for v2 in [[0], [1]]:
                w = []
                if M != eye_tup(3):
                    w.append(("M", M))
                w.append(("A", 1))
                if v1 != [0, 0]:
                    w.append(("M", L_tup(1, v1, 3)))
                w.append(("A", 2))
                if v2 != [0]:
                    w.append(("M", L_tup(2, v2, 3)))
                w.append(("A", 3))
                w = tuple(w)
                if not rw3.is_deep_zero_row(w):
                    vi_3d.append(w)
    vi_3d = list(dict.fromkeys(vi_3d))
    monoms_3d = [
        rw3.xs[1] ** a * rw3.xs[2] ** b * rw3.xs[3] ** c
        for deg in range(6)
        for a in range(deg + 1)
        for b in range(deg + 1 - a)
        for c in [deg - a - b]
    ]
    rk_3d, ok_3d = verify_exact_rational_rank(rw3, vi_3d, monoms_3d)
    assert ok_3d and rk_3d == len(vi_3d)

    summary["exact_Q_rank_2d"] = rk_2d
    summary["exact_Q_count_2d"] = len(vi_2d)
    summary["exact_Q_rank_3d"] = rk_3d
    summary["exact_Q_count_3d"] = len(vi_3d)

    # 6. Exact formal-exponential verification on cancellation matrix M = [[1, 0], [-1, 0]], c = 1
    c_val = Rational(1)
    M_canc = m2(1, 0, -1, 0)
    K_canc = (("M", M_canc), ("A", 1), ("M", L_tup(1, [c_val], 2)), ("A", 2))
    xi1, xi2 = symbols("xi1 xi2")

    def divdiff_exp(a, b, deg):
        s = sp.Integer(0)
        for m in range(deg + 1):
            poly_part = sum(a ** j * b ** (m - j) for j in range(m + 1))
            s += poly_part / sp.factorial(m + 1)
        return expand(s)

    a1 = xi1 * rw2.xs[1]
    b1 = -xi2 * rw2.xs[1]
    rhs_num = expand(
        rw2.xs[1] * divdiff_exp(a1, b1, 6) - rw2.xs[1] * divdiff_exp(a1, sp.Integer(0), 6)
    )
    rhs_series = expand(sp.cancel(rhs_num / xi2))
    lhs_series = sp.Integer(0)
    for deg in range(6):
        for p in range(deg + 1):
            q = deg - p
            val = rw2.eval_op({K_canc: Rational(1)}, rw2.xs[1] ** p * rw2.xs[2] ** q)
            lhs_series += val * xi1 ** p * xi2 ** q / (sp.factorial(p) * sp.factorial(q))
    lhs_series = expand(lhs_series)
    diff_poly = Poly(expand(lhs_series - rhs_series), xi1, xi2)
    for (p, q), coeff in diff_poly.terms():
        if p + q <= 5:
            assert coeff == 0, f"Mismatch at xi1^{p} xi2^{q}: {coeff}"
    summary["formal_exponential_cancellation_verified_deg"] = 5

    # Also verify non-vanishing of E_2^* A_1 L_1(1)^* A_2 on x1*x2 (sharpness of R2*!)
    K_sharp = (("M", E_tup(2, 2)), ("A", 1), ("M", L_tup(1, [Rational(1)], 2)), ("A", 2))
    val_sharp = rw2.eval_op({K_sharp: Rational(1)}, rw2.xs[1] * rw2.xs[2])
    assert expand(val_sharp - rw2.xs[1] ** 4 / Rational(8)) == 0
    summary["sharpness_witness_verified"] = True

    return summary


if __name__ == "__main__":
    res = run_all_checks()
    print(json.dumps(res, indent=2))
    print("ALL_ZERO_FLOAT_CHECKS_PASS")
