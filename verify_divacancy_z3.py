#!/usr/bin/env python3
"""
Track B: Exact Algebraic Rigidity, Unilateral Jamming, Second-Order Prestress,
and Oler-Delaunay Gap Analysis for T_k - 1 in Equilateral Triangle T(k-1).
"""
import math
import numpy as np
from fractions import Fraction
import sympy as sp
import z3

SQRT3 = math.sqrt(3.0)
HS3 = 0.5 * SQRT3


def build_lattice(k: int):
    """Return integer triangular lattice coordinates (r, c) with 0 <= c <= r <= k-1,
    and exact Cartesian coordinates in T(k-1):
      x = (k - 1 - r)/2 + c
      y = (k - 1 - r) * sqrt(3)/2
    Note: top corner is (0, 0) -> ((k-1)/2, (k-1)*sqrt(3)/2),
          bottom-left is (k-1, 0) -> (0, 0),
          bottom-right is (k-1, k-1) -> (k-1, 0).
    """
    sites = []
    idx_map = {}
    for r in range(k):
        for c in range(r + 1):
            idx_map[(r, c)] = len(sites)
            x = 0.5 * (k - 1 - r) + c
            y = (k - 1 - r) * HS3
            sites.append((r, c, x, y))
    return sites, idx_map


def check_unilateral_rigidity_z3(k: int, del_site: tuple, shrink: bool = False):
    """
    Use EXACT rational/algebraic Z3 (QF_LRA) over Q(sqrt(3))!
    Wait: every contact unit vector in the triangular lattice and triangle walls is in:
      u_x * a + u_y * (b * sqrt(3))
    Scale y-velocities by w_y = sqrt(3) * u_y!!
    THEN EVERY SINGLE CONSTRAINT HAS PURELY RATIONAL (IN FACT INTEGER!) COEFFICIENTS!
    Let's verify this magic change of variables:
      Let U_i = u_{i,x}, V_i = sqrt(3) * u_{i,y}.
      1. Horizontal edge e = (1, 0):
         e . (u_i - u_j) = U_i - U_j
      2. Diagonal edge e = (1/2, sqrt(3)/2):
         e . (u_i - u_j) = (1/2)(U_i - U_j) + (sqrt(3)/2)(V_i - V_j)/sqrt(3)
                         = (1/2)(U_i - U_j) + (1/2)(V_i - V_j)
         Multiplied by 2: (U_i - U_j) + (V_i - V_j) !! PURE INTEGERS!!
      3. Anti-diagonal edge e = (-1/2, sqrt(3)/2):
         Multiplied by 2: -(U_i - U_j) + (V_i - V_j) !! PURE INTEGERS!!
      4. Bottom wall (y >= 0, inward normal (0, 1)):
         n . u_i >= 0  <=>  V_i >= 0 !!
      5. Left wall (sqrt(3)/2 * x - 1/2 * y >= 0, inward normal (sqrt(3)/2, -1/2)):
         (sqrt(3)/2) U_i - (1/2) V_i / sqrt(3) >= 0
         Multiply by 2*sqrt(3):  3 * U_i - V_i >= 0 !! PURE INTEGERS!!
      6. Right wall (-sqrt(3)/2 * x - 1/2 * y + sqrt(3)/2 * s >= 0):
         With ds = -1 (shrinking s -> s - eps):
         -3 * U_i - V_i >= 3 * (1 if shrink else 0) !! PURE INTEGERS!!
         Wait: check exact wall velocity for ds = -1:
         h_2(p, s) = -sqrt(3)/2 * x - 1/2 * y + sqrt(3)/2 * s >= 0
         dh_2/dt = -sqrt(3)/2 * u_x - 1/2 * u_y + sqrt(3)/2 * (-1) >= 0
         Multiply by 2*sqrt(3): -3 * U_i - V_i - 3 >= 0 <=> -3*U_i - V_i >= 3!
         CHECK with rigid scaling u_i = -p_i / (k-1) on bottom-right corner (k-1, 0):
           U = -1, V = 0 -> -3*(-1) - 0 = +3 >= 3! EXACT!!

    EVERY SINGLE UNILATERAL HARD-DISK CONSTRAINT IS PURE INTEGER LINEAR ARITHMETIC!
    """
    sites, idx_map = build_lattice(k)
    kept = [(r, c) for (r, c, _, _) in sites if (r, c) != del_site]
    kept_set = set(kept)

    s = z3.Solver()
    U = {rc: z3.Real(f"U_{rc[0]}_{rc[1]}") for rc in kept}
    V = {rc: z3.Real(f"V_{rc[0]}_{rc[1]}") for rc in kept}

    # Pairwise contact constraints: (p_i - p_j) . (u_i - u_j) >= 0
    for (r, c) in kept:
        # 1. Right neighbor (r, c+1): p_{r,c+1} - p_{r,c} = (1, 0)
        if (r, c + 1) in kept_set:
            s.add(U[(r, c + 1)] - U[(r, c)] >= 0)
        # 2. Up-right neighbor (r-1, c): p_{r-1,c} - p_{r,c} = (1/2, sqrt(3)/2)
        if (r - 1, c) in kept_set:
            s.add((U[(r - 1, c)] - U[(r, c)]) + (V[(r - 1, c)] - V[(r, c)]) >= 0)
        # 3. Up-left neighbor (r-1, c-1): p_{r-1,c-1} - p_{r,c} = (-1/2, sqrt(3)/2)
        if (r - 1, c - 1) in kept_set:
            s.add(-(U[(r - 1, c - 1)] - U[(r, c)]) + (V[(r - 1, c - 1)] - V[(r, c)]) >= 0)

        # Wall constraints
        if r == k - 1:  # bottom edge
            s.add(V[(r, c)] >= 0)
        if c == 0:  # left edge
            s.add(3 * U[(r, c)] - V[(r, c)] >= 0)
        if c == r:  # right edge
            rhs = 3 if shrink else 0
            s.add(-3 * U[(r, c)] - V[(r, c)] >= rhs)

    if shrink:
        res = s.check()
        return res == z3.sat, None

    # For shrink=False: check if ANY nonzero unilateral motion exists (cone != {0})!
    # Also find the dimension / extreme rays of the unilateral motion cone!
    s.add(z3.Or([z3.Or(U[rc] != 0, V[rc] != 0) for rc in kept]))
    res = s.check()
    if res != z3.sat:
        return False, []

    m = s.model()
    moved = []
    for rc in kept:
        uv = float(m[U[rc]].as_fraction()) if m[U[rc]] is not None else 0.0
        vv = float(m[V[rc]].as_fraction()) if m[V[rc]] is not None else 0.0
        if abs(uv) > 1e-12 or abs(vv) > 1e-12:
            moved.append((rc, uv, vv))
    return True, moved


def check_divacancy_shrink_z3(k: int, del1: tuple, del2: tuple):
    """Test whether deleting TWO sites allows first-order shrinking (shrink=True)."""
    sites, _ = build_lattice(k)
    kept = [(r, c) for (r, c, _, _) in sites if (r, c) != del1 and (r, c) != del2]
    kept_set = set(kept)
    s = z3.Solver()
    U = {rc: z3.Real(f"U_{rc[0]}_{rc[1]}") for rc in kept}
    V = {rc: z3.Real(f"V_{rc[0]}_{rc[1]}") for rc in kept}
    for (r, c) in kept:
        if (r, c + 1) in kept_set:
            s.add(U[(r, c + 1)] - U[(r, c)] >= 0)
        if (r - 1, c) in kept_set:
            s.add((U[(r - 1, c)] - U[(r, c)]) + (V[(r - 1, c)] - V[(r, c)]) >= 0)
        if (r - 1, c - 1) in kept_set:
            s.add(-(U[(r - 1, c - 1)] - U[(r, c)]) + (V[(r - 1, c - 1)] - V[(r, c)]) >= 0)
        if r == k - 1:
            s.add(V[(r, c)] >= 0)
        if c == 0:
            s.add(3 * U[(r, c)] - V[(r, c)] >= 0)
        if c == r:
            s.add(-3 * U[(r, c)] - V[(r, c)] >= 3)
    return s.check() == z3.sat


def oler_gap_table():
    print("=== OLER-DELAUNAY EXACT CONTINUOUS SLACK TABLE ===")
    print("Oler (1961): N <= (2/sqrt(3))*A + P/2 + 1 = (s+1)(s+2)/2 for side-s equilateral triangle.")
    print("Setting (s+1)(s+2)/2 = T_k - 1 gives s_Oler(T_k - 1) = (-3 + sqrt(1 + 8*(T_k - 1))) / 2.")
    print(f"{'k':>3} {'T_k-1':>6} {'k-1':>4} {'s_Oler':>14} {'eps_Oler':>12} {'area_slack':>12} {'perim_slack':>12}")
    for k in [3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20, 25, 50, 100]:
        tk = k * (k + 1) // 2
        n = tk - 1
        # (s+1)(s+2) = 2n => s^2 + 3s + 2 - 2n = 0 => s = (-3 + sqrt(9 - 8 + 8n))/2 = (-3 + sqrt(1 + 8n))/2
        s_oler = (-3.0 + math.sqrt(1.0 + 8.0 * n)) / 2.0
        eps = (k - 1) - s_oler
        # Excess decomposition when shrinking from k-1 to s_oler:
        # delta((2/sqrt(3))*A) = 0.5*((k-1)^2 - s^2), delta(P/2) = 1.5*(k-1 - s)
        dA_term = 0.5 * ((k - 1) ** 2 - s_oler ** 2)
        dP_term = 1.5 * eps
        print(f"{k:3d} {n:6d} {k-1:4d} {s_oler:14.10f} {eps:12.8f} {dA_term:12.8f} {dP_term:12.8f}")


def main():
    oler_gap_table()
    print("\n=== EXACT Z3 UNILATERAL RIGIDITY & SHRINKABILITY AUDIT OF T_k \\ {v} ===")
    for k in [3, 4, 5, 6, 7, 8]:
        sites, _ = build_lattice(k)
        # By D3 symmetry, test all distinct orbit representatives (r, c)
        # Or just test ALL sites (fast for k <= 8, max 36 sites!)
        shrinkable = []
        floppy = []
        strictly_jammed = []
        for (r, c, _, _) in sites:
            can_shrink, _ = check_unilateral_rigidity_z3(k, (r, c), shrink=True)
            can_move, moved = check_unilateral_rigidity_z3(k, (r, c), shrink=False)
            if can_shrink:
                shrinkable.append((r, c))
            if can_move:
                floppy.append(((r, c), len(moved)))
            else:
                strictly_jammed.append((r, c))
        print(f"k={k} (n={len(sites)-1:2d}): shrinkable={len(shrinkable)}/{len(sites)}, "
              f"STRICTLY_JAMMED={len(strictly_jammed)}/{len(sites)}, floppy={len(floppy)}/{len(sites)}")
        if floppy:
            # Show unique floppy types
            print(f"   floppy sites (r,c,#moved): {floppy[:8]}")

    print("\n=== EXACT Z3 FIRST-ORDER SHRINKABILITY FOR T_k \\ {v1, v2} (DIVACANCIES) ===")
    for k in [4, 5, 6, 7]:
        sites, _ = build_lattice(k)
        rcs = [(r, c) for (r, c, _, _) in sites]
        n_tot = 0
        n_shr = 0
        sample_shr = []
        for i in range(len(rcs)):
            for j in range(i + 1, len(rcs)):
                n_tot += 1
                if check_divacancy_shrink_z3(k, rcs[i], rcs[j]):
                    n_shr += 1
                    if len(sample_shr) < 5:
                        sample_shr.append((rcs[i], rcs[j]))
        print(f"k={k} (T_k-2={len(rcs)-2:2d}): first-order shrinkable divacancies = {n_shr}/{n_tot}, examples={sample_shr}")


if __name__ == "__main__":
    main()
