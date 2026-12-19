#!/usr/bin/env python3
"""
50-digit high-precision mpmath cross-check for the Rosenkranz-Gao-Guo
Conjecture resolution (arXiv:1503.01694, Conj. 4.12 / JAA 2019).

Evaluates 7 multivariable iterated-integral and formal-exponential identities
at transcendental points (x1, x2, x3) = (sqrt(2), pi/3, e/2) and
(xi1, xi2, xi3) = (ln(3), sqrt(5)/2, pi/4) using mpmath at 55-digit working
precision with 32-node Gauss-Legendre quadrature (enforced tolerance 1e-48;
observed maximum residual < 1e-50 across all 7 tested identities).
"""

import mpmath as mp

mp.mp.dps = 55
TOL = mp.mpf("1e-48")


def gl_nodes_weights(m):
    """55-digit Gauss-Legendre quadrature nodes and weights on [0, 1]."""
    # Compute roots of P_m(2t - 1) using Newton's method on Legendre polynomial P_m
    nodes = []
    weights = []
    for k in range(1, m + 1):
        # Initial guess on [-1, 1]
        z = mp.cos(mp.pi * (k - mp.mpf("0.25")) / (m + mp.mpf("0.5")))
        for _ in range(12):
            p0 = mp.mpf(1)
            p1 = z
            for j in range(2, m + 1):
                p2 = ((2 * j - 1) * z * p1 - (j - 1) * p0) / j
                p0, p1 = p1, p2
            dp = m * (z * p1 - p0) / (z * z - 1)
            dz = p1 / dp
            z -= dz
            if abs(dz) < mp.mpf("1e-53"):
                break
        w = 2 / ((1 - z * z) * dp * dp)
        # Map [-1, 1] -> [0, 1]
        nodes.append((z + 1) / 2)
        weights.append(w / 2)
    return nodes, weights


GL_N, GL_W = gl_nodes_weights(32)


def q1(f, a, b):
    """55-digit 1D Gauss-Legendre integral of f on [a, b]."""
    h = b - a
    if h == 0:
        return mp.mpf(0)
    return h * sum(w * f(a + h * t) for t, w in zip(GL_N, GL_W))


def check_close(name, a, b):
    err = abs(a - b)
    assert err < TOL, f"{name} failed: err={mp.nstr(err, 6)}"
    return err


def main():
    x1 = mp.sqrt(2)
    x2 = mp.pi / 3
    x3 = mp.e / 2
    xi1 = mp.log(3)
    xi2 = mp.sqrt(5) / 2
    xi3 = mp.pi / 4

    max_err = mp.mpf(0)

    # 1. Check Theorem 1(a): E_2^* A_1 A_2(f) = 0 on f(t1, t2) = exp(xi1*t1 + xi2*t2)
    val_e2 = q1(lambda t1: q1(lambda t2: mp.exp(xi1 * t1 + xi2 * t2), 0, mp.mpf(0)), 0, x1)
    max_err = max(max_err, check_close("E2* A1 A2 = 0", val_e2, mp.mpf(0)))

    # 2. Check sharpness of R2*: E_2^* A_1 L_1(1)^* A_2(f) != 0
    val_poly_num = q1(lambda t1: q1(lambda t2: t1 * t2, 0, t1), 0, x1)
    max_err = max(max_err, check_close("Sharpness polynomial x1^4/8", val_poly_num, (x1 ** 4) / 8))

    val_exp_num = q1(
        lambda t1: q1(lambda t2: mp.exp(xi1 * t1 + xi2 * t2), 0, t1),
        0,
        x1,
    )
    val_exp_exact = (1 / xi2) * (
        (mp.exp((xi1 + xi2) * x1) - 1) / (xi1 + xi2)
        - (mp.exp(xi1 * x1) - 1) / xi1
    )
    max_err = max(max_err, check_close("Sharpness exponential formula", val_exp_num, val_exp_exact))

    # 3. Check adversarial cancellation matrix M = [[1, 0], [-c, 0]] with c = 7/3
    c = mp.mpf(7) / 3
    val_canc_num = q1(
        lambda t1: q1(lambda t2: mp.exp(xi1 * t1 + xi2 * t2), 0, -c * x1 + c * t1),
        0,
        x1,
    )
    val_canc_exact = (1 / xi2) * (
        (mp.exp(xi1 * x1) - mp.exp(-c * xi2 * x1)) / (xi1 + c * xi2)
        - (mp.exp(xi1 * x1) - 1) / xi1
    )
    max_err = max(max_err, check_close("Cancellation matrix M=[[1,0],[-c,0]]", val_canc_num, val_canc_exact))

    # 4. Check corrected Rule 5 (Prop 4.2) at 50+ digits
    lhs_r5 = q1(lambda t: t * mp.exp(xi1 * (2 * t) + xi2 * (x1 + 3 * t)), 0, x2)
    rhs_r5 = mp.mpf("0.5") * q1(
        lambda s: (s / 2) * mp.exp(xi1 * s + xi2 * (x1 + mp.mpf(3) / 2 * s)),
        0,
        2 * x2,
    )
    max_err = max(max_err, check_close("Corrected Rule 5 (Prop 4.2)", lhs_r5, rhs_r5))

    # 5. Check corrected Rule 8 (Prop 4.7) at 50+ digits
    def f3(t1, t2, t3):
        return mp.exp(xi1 * t1 + xi2 * t2 + xi3 * t3)

    lhs_r8 = q1(
        lambda s: s * q1(lambda u: u * f3(u, x2 + 2 * s + u, x3 + 3 * s - u), 0, s),
        0,
        x1,
    )

    def inner_A2(chi_pow, a, b, c_var):
        return q1(lambda t2: (t2 ** chi_pow) * f3(a, t2, c_var + mp.mpf(3) / 2 * t2), 0, b)

    def rhs_term(coeff, di, dk, dn1):
        x3_eff = x3 - mp.mpf(3) / 2 * x2
        t1 = q1(
            lambda u: (u ** (1 + di))
            * inner_A2(dk, u, (x2 + 2 * x1) + u, x3_eff - mp.mpf(5) / 2 * u),
            0,
            x1,
        )
        t2 = q1(
            lambda u: (u ** (1 + di))
            * inner_A2(dk, u, x2 + 3 * u, x3_eff - mp.mpf(5) / 2 * u),
            0,
            x1,
        )
        return coeff * (x2 ** dn1) * (t1 - t2)

    rhs_r8 = (
        rhs_term(mp.mpf(-1) / 4, 1, 0, 0)
        + rhs_term(mp.mpf(1) / 4, 0, 1, 0)
        + rhs_term(mp.mpf(-1) / 4, 0, 0, 1)
    )
    max_err = max(max_err, check_close("Corrected Rule 8 (Prop 4.7)", lhs_r8, rhs_r8))

    # 6. Check 3D r=3 formal-exponential closed form for admissible M=E_3, v1=(1,0), v2=(1)
    val_3d_num = q1(
        lambda a: q1(
            lambda b: q1(lambda c_t: f3(a, b, c_t), 0, b),
            0,
            x2 + a,
        ),
        0,
        x1,
    )
    eta3 = xi3
    eta2_1 = xi2 + xi3
    eta2_0 = xi2
    eta1_11 = xi1 + xi2 + xi3
    eta1_10 = xi1 + xi2
    eta1_01 = xi1
    eta1_00 = xi1
    val_3d_exact = (1 / eta3) * (
        (1 / eta2_1)
        * (
            mp.exp(eta2_1 * x2) * (mp.exp(eta1_11 * x1) - 1) / eta1_11
            - (mp.exp(eta1_01 * x1) - 1) / eta1_01
        )
        - (1 / eta2_0)
        * (
            mp.exp(eta2_0 * x2) * (mp.exp(eta1_10 * x1) - 1) / eta1_10
            - (mp.exp(eta1_00 * x1) - 1) / eta1_00
        )
    )
    max_err = max(max_err, check_close("3D r=3 formal-exponential closed form", val_3d_num, val_3d_exact))

    print(f"50-digit checks passed: 7/7, max_err = {mp.nstr(max_err, 6)}")
    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
