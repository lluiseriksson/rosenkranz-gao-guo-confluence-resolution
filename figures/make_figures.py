#!/usr/bin/env python3
"""Generate publication-grade vector figures for the Rosenkranz-Gao-Guo resolution paper."""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


def box(ax, x, y, w, h, text, fc="#F7F9FC", ec="#2B4C7E", lw=1.2, fontsize=8.5, weight="normal", tc="#111111"):
    patch = FancyBboxPatch(
        (x - w / 2, y - h / 2),
        w,
        h,
        boxstyle="round,pad=0.06,rounding_size=0.10",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
    )
    ax.add_patch(patch)
    ax.text(x, y, text, ha="center", va="center", fontsize=fontsize, weight=weight, color=tc)


def arrow(ax, x0, y0, x1, y1, label="", lx=0, ly=0, color="#2B4C7E", ls="-", lw=1.2, fontsize=7.5):
    arr = FancyArrowPatch(
        (x0, y0),
        (x1, y1),
        arrowstyle="-|>,head_length=5,head_width=3",
        color=color,
        linestyle=ls,
        linewidth=lw,
    )
    ax.add_patch(arr)
    if label:
        ax.text(
            (x0 + x1) / 2 + lx,
            (y0 + y1) / 2 + ly,
            label,
            ha="center",
            va="center",
            fontsize=fontsize,
            color=color,
        )


def make_fig1(out_path):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    for ax in (ax1, ax2):
        ax.set_xlim(0, 10)
        ax.set_ylim(0, 7.2)
        ax.axis("off")

    # Left panel: 3-letter critical pair A_i E_j^* A_j (independent of K[A])
    ax1.text(5.0, 6.85, r"(a) Minimal 3-letter critical pair $A_i E_j^* A_j$ ($i < j$)",
             ha="center", va="center", fontsize=9.5, weight="bold", color="#1A2B49")
    box(ax1, 5.0, 5.8, 2.8, 0.75, r"$A_i E_j^* A_j$", fc="#EEF3FA", ec="#1A2B49", lw=1.4, fontsize=10, weight="bold")
    box(ax1, 2.1, 3.6, 2.2, 0.75, r"$0$" + "\n(irreducible)", fc="#E8F5E9", ec="#2E7D32", fontsize=8.8)
    box(ax1, 7.5, 4.1, 4.0, 0.80, r"$E_j^* A_i A_j - (E_j E_i)^* A_i A_j$", fc="#FFF8E1", ec="#B26A00", fontsize=8.5)
    box(ax1, 7.5, 2.2, 3.4, 0.85, r"$E_j^* A_i A_j$" + "\n(irreducible in $\\mathcal{R}_{\\mathrm{RGG}}$)", fc="#FFEBEE", ec="#C62828", fontsize=8.5)
    box(ax1, 4.8, 0.65, 4.8, 0.75, r"$0$  (unique normal form in $\mathcal{R}^*_{\mathrm{RGG}}$)", fc="#E3F2FD", ec="#1565C0", lw=1.4, fontsize=8.6, weight="bold")

    arrow(ax1, 4.1, 5.38, 2.5, 4.05, r"Rule 2 ($E_j^* A_j \to 0$)", lx=-0.95, ly=0.25, color="#2E7D32")
    arrow(ax1, 5.9, 5.38, 7.1, 4.55, r"Rule 5 ($A_i E_j^*$)", lx=0.95, ly=0.22, color="#B26A00")
    arrow(ax1, 7.5, 3.65, 7.5, 2.68, r"Rule 2 ($(E_j E_i)^* A_i \to 0$)", lx=1.55, ly=0.0, color="#C62828")
    arrow(ax1, 2.1, 3.18, 3.7, 1.08, r"already NF", lx=-0.75, ly=-0.1, color="#1565C0", ls="--")
    arrow(ax1, 7.2, 1.72, 5.9, 1.08, r"Rule $R_{2^*}$", lx=0.95, ly=-0.1, color="#1565C0", ls="--", lw=1.4)

    # Right panel: 2-letter critical pair A_j A_i (K[A] vs Rule 7)
    ax2.text(5.0, 6.85, r"(b) Commutativity overlap $A_j A_i$ ($i < j$)",
             ha="center", va="center", fontsize=9.5, weight="bold", color="#1A2B49")
    box(ax2, 5.0, 5.8, 2.5, 0.75, r"$A_j A_i$", fc="#EEF3FA", ec="#1A2B49", lw=1.4, fontsize=10, weight="bold")
    box(ax2, 2.1, 3.3, 2.6, 0.85, r"$A_i A_j$" + "\n(irreducible)", fc="#E8F5E9", ec="#2E7D32", fontsize=8.8)
    box(ax2, 7.5, 3.3, 3.8, 0.85, r"$A_i A_j - E_j^* A_i A_j$" + "\n(irreducible in $\\mathcal{R}_{\\mathrm{RGG}}$)", fc="#FFEBEE", ec="#C62828", fontsize=8.5)
    box(ax2, 5.0, 0.85, 5.0, 0.80, r"$A_i A_j$  (derived directly in $\mathcal{R}^*_{\mathrm{RGG}}$)", fc="#E3F2FD", ec="#1565C0", lw=1.4, fontsize=8.6, weight="bold")

    arrow(ax2, 4.2, 5.38, 2.5, 3.78, r"$K[A]$ ordering", lx=-0.9, ly=0.25, color="#2E7D32")
    arrow(ax2, 5.8, 5.38, 7.2, 3.78, r"Rule 7 ($h=g=1$, $v=w=0$)", lx=1.35, ly=0.25, color="#C62828")
    arrow(ax2, 2.4, 2.82, 4.1, 1.30, r"already NF", lx=-0.75, ly=-0.1, color="#1565C0", ls="--")
    arrow(ax2, 7.3, 2.82, 5.9, 1.30, r"Rule $R_{2^*}$ ($E_j^* A_i A_j \to 0$)", lx=1.35, ly=-0.1, color="#1565C0", ls="--", lw=1.4)

    plt.tight_layout(pad=0.6)
    fig.savefig(out_path, format="pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig2(out_path):
    fig, ax = plt.subplots(figsize=(10.2, 3.6))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 4.6)
    ax.axis("off")

    ax.text(6.0, 4.30,
            r"Formal-Exponential Induction Architecture for Linear Independence of $\mathcal{B}_{\mathrm{adm}}$ (All $n \geq 1$, $r \geq 0$)",
            ha="center", va="center", fontsize=9.8, weight="bold", color="#1A2B49")

    box(ax, 1.55, 2.45, 2.6, 1.65,
        r"1. Evaluate on $e^{\xi \cdot x}$" + "\n"
        + r"in $\bigoplus_Q K(x,\xi) E_Q$" + "\n"
        + r"(Lemma 1: $\{E_Q\}$" + "\n"
        + r"lin. indep. over $K(x,\xi)$)",
        fc="#EEF3FA", ec="#1A2B49", fontsize=8.0)

    box(ax, 4.55, 2.45, 2.7, 1.65,
        r"2. Isolate min $i^*$ & $Q_{i^*\bullet} \neq 0$" + "\n"
        + r"$\varepsilon_1 = 1 \Rightarrow Q_{i^*\bullet} = M_{i^*\bullet} \neq 0$" + "\n"
        + r"$\varepsilon_1 = 0 \Rightarrow Q_{i^*\bullet} = 0$" + "\n"
        + r"(no branch mixing!)",
        fc="#E8F5E9", ec="#2E7D32", fontsize=7.9)

    box(ax, 7.60, 2.45, 2.7, 1.65,
        r"3. Partial fractions in $\xi_{i^*}$" + "\n"
        + r"Poles $\xi_{i^*} + \psi(\xi_{>i^*}) = 0$" + "\n"
        + r"recover $Q_0 = Q - \vec{\psi}\,Q_{i^*\bullet}$" + "\n"
        + r"and all $\partial_{x_{i^*}}^q$ coeffs",
        fc="#FFF8E1", ec="#B26A00", fontsize=7.9)

    box(ax, 10.55, 2.45, 2.5, 1.65,
        r"4. Taylor shift $t \mapsto x_{n+1}$" + "\n"
        + r"$\widehat{M} \in \mathcal{M}_{n+1}(K)$ packs" + "\n"
        + r"$(M_{m\bullet}, v^{(1)}_m)$ for $m > i^*$" + "\n"
        + r"$r_{\max} \to r_{\max} - 1$!",
        fc="#E3F2FD", ec="#1565C0", lw=1.4, fontsize=7.9)

    arrow(ax, 2.90, 2.45, 3.15, 2.45, color="#1A2B49", lw=1.4)
    arrow(ax, 5.95, 2.45, 6.20, 2.45, color="#2E7D32", lw=1.4)
    arrow(ax, 9.00, 2.45, 9.25, 2.45, color="#B26A00", lw=1.4)

    box(ax, 6.0, 0.65, 9.8, 0.82,
        r"Admissibility invariant: $M_{i_k\bullet} \neq 0$ or $v^{(1)}_{i_k} \neq 0 \;\Longrightarrow\; \widehat{M}_{i_k\bullet} \neq 0$; "
        r"remaining $s \geq 2$ preserved.  Injective $\alpha \mapsto \widehat{K}_\alpha$ closes induction $\Rightarrow c_\alpha = 0$.",
        fc="#F3E5F5", ec="#6A1B9A", lw=1.2, fontsize=8.1)

    arrow(ax, 10.55, 1.58, 9.5, 1.12, color="#6A1B9A", ls="--")

    plt.tight_layout(pad=0.4)
    fig.savefig(out_path, format="pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    make_fig1(os.path.join(out_dir, "fig1_critical_pairs.pdf"))
    make_fig2(os.path.join(out_dir, "fig2_exponential_induction.pdf"))
    print("FIGURES_GENERATED_OK")


if __name__ == "__main__":
    main()
