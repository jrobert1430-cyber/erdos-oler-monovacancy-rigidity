# Universal Closed-Form Integer Self-Stresses, Strict Collective Jamming of Monovacancy Triangular Packings, and the Adjacent-Divacancy Dichotomy

**Author:** Josh Roberts  
**Manuscript:** [`paper/main.pdf`](paper/main.pdf) ([`paper/main.tex`](paper/main.tex), [`paper/references.bib`](paper/references.bib))  
**License:** Apache-2.0 (code) / CC-BY-4.0 (manuscript prose)

## Overview

The **Erdős–Oler conjecture** (1961) asserts that packing $T_k - 1 = \frac{k(k+1)}{2} - 1$ congruent unit-diameter circles into an equilateral triangle requires the same minimum side length $s = k - 1$ as packing the full triangular lattice $T_k$. While Oler (1961) proved the $T_k$ bound and Melissen (1993) / Payan (1997) settled $k \le 5$ (with recent branch-and-bound computer proofs for $k = 6, 7$), the conjecture remains open for all $k \ge 8$.

This note proves two structural theorems governing the entire Erdős–Oler packing landscape for **all** $k \ge 3$:

1. **Universal Closed-Form Integer Self-Stress & Strict Collective Jamming (Theorem 1):** Every monovacancy packing $T_k \setminus \{v\}$ ($k \ge 3$, every deleted site $v \in T_k$) admits an explicit, closed-form, strictly-positive integer equilibrium self-stress ($\omega_e \in \mathbb{Z}_{\ge 1}$ on every surviving edge, $f_w \in \mathbb{Z}_{\ge 1}$ on every surviving wall contact) obtained from the uniform hydrostatic stress in three elementary cases:
   - *Interior vacancy:* Star-to-Hexagon Rerouting ($\omega_e \in \{1, 2\}$).
   - *Corner vacancy:* Corner Edge-Bypass ($\omega_e \in \{1, 3\}$).
   - *Boundary-edge vacancy:* 6-Bounce Equilateral Billiard Cycle $\Gamma(c_0)$ (or 3-segment Fagnano triangle at midpoints) + Half-Hexagon Rerouting ($\omega_e \in \{1, \dots, 5\}$).
   
   Constructive zero-propagation from the surviving pinned corners proves $\{u : A_v u \ge 0\} = \{0\}$ identically: every $T_k \setminus \{v\}$ is **strictly collectively jammed** (zero infinitesimal motions, zero rattlers, zero first-order shrinking motions) and is a **strict isolated local optimum** in $\mathbb{R}^{2(T_k - 1)}$.

2. **Exact Adjacent-Divacancy Jamming Dichotomy & Rational $T_k - 2$ Certificates (Theorem 2):** In contrast to monovacancies, Z3 exact linear-arithmetic auditing (`QF_LRA`, $k = 4..7$) proves that while *zero* divacancies $T_k \setminus \{v_1, v_2\}$ admit first-order shrinking, a non-trivial unilateral floppy mode exists **if and only if** $\{v_1, v_2\}$ is an adjacent lattice edge — precisely $3 T_{k-1} = \frac{3k(k-1)}{2}$ pairs. This explains geometrically why $T_k - 2$ unlocks finite-amplitude edge buckling into $s < k - 1$, which we certify with exact rational witnesses (`fractions.Fraction`) for $n = 19, 26, 34, 43$ ($k = 6, 7, 8, 9$).

**Explicit Boundary:** Theorem 1 completely eliminates the perturbative neighborhood of every monovacancy lattice for all $k \ge 3$, but does **not** settle the global Erdős–Oler conjecture for $k \ge 8$: ruling out globally distinct non-lattice Delaunay triangulations inside the $O(1/k)$ Oler strip $s \in [s_{\mathrm{Oler}}(T_k - 1), k - 1)$ remains open.

## Independent Verification

Requires Python 3, `sympy`, and (for the Z3 divacancy audit) `z3-solver`:

```bash
# Exact SymPy + Fraction verification (~1.2s):
# - Oler-Delaunay gap series & scaling equivalence
# - All 1,536 closed-form integer self-stresses & zero-propagation across k = 3..20
# - Exact rational shrinking certificates for T_k - 2 (n = 19, 26, 34, 43)
python3 verify.py

# Exact Z3 QF_LRA unilateral rigidity & divacancy dichotomy audit (~5s):
python3 verify_divacancy_z3.py
```

## AI-Assistance Disclosure

In preparing this research note, symbolic exploration, exact verification code, and manuscript, the author used custom locally trained reasoning models and an automated verification harness developed by the author, alongside general-purpose large language model assistants (Gemini and Claude), to assist with literature cross-checking, proof structuring, and verification scripting. Every equilibrium self-stress, constructive zero-propagation check, Oler asymptotic identity, Z3 unilateral rigidity audit, and exact rational packing certificate is deterministically verified by `verify.py` and `verify_divacancy_z3.py`; no LLM or external service is required to run or verify any result.
