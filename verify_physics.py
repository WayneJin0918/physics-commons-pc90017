"""Independent physics validation for strip_yield_picc.py (PC-90017 / FCG-OLUL-3).

Verifies without touching any variable-amplitude (VA) experimental lives:
  1. Analytical Muskhelishvili / Newman (1981) Eq. (7) bar-element Green's function
     identity: summing uniform tensile bars across [a, d] cancels the crack-tip
     singularity and reproduces the exact Dugdale (1960) half-CTOD
       v_tip = (2 * alpha * sigma_0 / (pi * E')) * (2 * a * ln(d / a))
     to machine precision (< 1e-10 relative error).
  2. Steady-state constant-amplitude (CA) crack-opening stress ratio S_op / S_max
     computed by our exact active-set strip-yield LCP against Newman (1984,
     Int. J. Fract. 24:R131-R135) published equations across alpha in {1, 2},
     S_max / sigma_0 in {0.15, 0.30}, and R in {-1.0, 0.0, +0.1}.
  3. Constraint-loss boundary check against Newman (1997, NTRS 20040110410, Eq. 2)
     and exact Dugdale through-thickness yielding 2 * rho_Dug = B.
"""
from __future__ import annotations

import math
import sys

import strip_yield_picc as sy


def newman_1984_sop_ratio(R: float, S_ratio: float, alpha: float) -> float:
    """Newman (1984, Int. J. Fract. 24:R131-R135) closed-form CA S_op / S_max."""
    A0 = (0.825 - 0.34 * alpha + 0.05 * alpha * alpha) * (
        math.cos(0.5 * math.pi * S_ratio / alpha) ** (1.0 / alpha)
    )
    A1 = (0.415 - 0.071 * alpha) * S_ratio
    A3 = 2.0 * A0 + A1 - 1.0
    A2 = 1.0 - A0 - A1 - A3
    if R >= 0.0:
        val = A0 + A1 * R + A2 * R * R + A3 * R * R * R
        return max(val, R)
    return A0 + A1 * R


def test_dugdale_green_identity() -> None:
    print("=== 1. Analytical Dugdale / Newman (1981) Eq. (7) Green's Function Check ===")
    a = 0.5
    sigma0 = 62.0
    alpha = 1.0
    S_eq = 20.0
    # Infinite-plate Dugdale d = a * sec(pi * S / (2 * alpha * sigma0))
    d = a / math.cos(0.5 * math.pi * S_eq / (alpha * sigma0))
    d2 = d * d
    sd = math.sqrt(max(d2 - a * a, 0.0))
    inv_d = 1.0 / d

    # In strip_yield_picc.py's units (v * E'/2):
    #   v_remote(x) = 2 * S_eq * sqrt(d^2 - x^2)
    #   v_bar(x)    = sigma_bar * g_bar_kernel(x, b1, b2, d, ...)
    # Exact Dugdale (1960) half-CTOD at x = a in these units:
    #   v_exact(a)  = (4 / pi) * alpha * sigma0 * a * ln(d / a)
    g_val = sy.g_bar_kernel(a, a, d, d, d2, sd, inv_d)
    lhs = 2.0 * S_eq * sd - alpha * sigma0 * g_val
    rhs = (4.0 / math.pi) * alpha * sigma0 * a * math.log(d / a)
    rel_err = abs(lhs - rhs) / abs(rhs)
    print(f"  a={a}, d={d:.8f}, lhs={lhs:.12f}, exact_rhs={rhs:.12f}, rel_err={rel_err:.3e}")
    assert rel_err < 1e-10, f"Dugdale identity failed: rel_err={rel_err}"

    # Also verify partition additivity across Newman's 8 graded PZ elements
    g_sum = 0.0
    for i in range(len(sy.PZ_FRACS) - 1):
        b1 = a + sy.PZ_FRACS[i] * (d - a)
        b2 = a + sy.PZ_FRACS[i + 1] * (d - a)
        g_sum += sy.g_bar_kernel(a, b1, b2, d, d2, sd, inv_d)
    part_err = abs(g_sum - g_val) / abs(g_val)
    print(f"  8-element PZ partition sum rel_err = {part_err:.3e}")
    assert part_err < 1e-12, f"Partition additivity failed: {part_err}"
    print("  PASS\n")


def test_newman_1984_ca_closure() -> None:
    print("=== 2. Steady-State CA S_op / S_max vs Newman (1984) ===")
    W = 100.0  # wide plate matching Newman (1984) infinite-plate limit
    B = 0.1
    a0 = 1.0
    sigma0 = 100.0
    max_diff = 0.0
    cases = [
        (1.0, 0.15, 0.0),
        (1.0, 0.15, 0.1),
        (1.0, 0.30, 0.0),
        (1.0, 0.30, -1.0),
        (2.0, 0.15, 0.0),
        (2.0, 0.15, 0.1),
        (2.0, 0.30, 0.0),
        (2.0, 0.30, -1.0),
    ]
    print(f"  {'alpha':>5} {'S/sig0':>7} {'R':>5} | {'LCP':>8} {'N84':>8} {'|diff|':>8}")
    for alpha, sr, R in cases:
        S_max = sr * sigma0
        S_min = R * S_max
        st = sy.StripYieldState(a0, sigma0, W, B)
        # Fine crack-advance increments (da <= 0.05 * rho, matching Newman 1984 mesh)
        S_op = st.pre_establish_ca_wake(S_max, S_min, alpha, n_pre=60)
        got = S_op / S_max
        ref = newman_1984_sop_ratio(R, sr, alpha)
        diff = abs(got - ref)
        max_diff = max(max_diff, diff)
        print(f"  {alpha:5.1f} {sr:7.2f} {R:5.1f} | {got:8.4f} {ref:8.4f} {diff:8.4f}")
    print(f"  Max |LCP - Newman(1984)| = {max_diff:.4f}")
    assert max_diff < 0.05, f"CA closure deviation too large: {max_diff}"
    print("  PASS\n")


def test_constraint_transition() -> None:
    print("=== 3. Newman (1997) Eq. (2) & Dugdale Through-Thickness Constraint Check ===")
    sigma0 = 62.0  # Al 2024-T3 flow stress (ksi)
    B = 0.09       # sheet thickness (in)
    dK_T = 0.5 * sigma0 * math.sqrt(B)
    dK_PS = math.sqrt(4.0 / math.pi) * sigma0 * math.sqrt(B)
    # Check exact Dugdale plane-stress zone at dK_PS: 2 * rho_Dug = 2 * (pi/8) * (dK_PS/sigma0)^2 = B
    two_rho = 2.0 * (math.pi / 8.0) * (dK_PS / sigma0) ** 2
    assert abs(two_rho - B) < 1e-14
    assert sy.alpha_constraint(dK_T, sigma0, B) == 2.0
    assert sy.alpha_constraint(dK_PS, sigma0, B) == 1.0
    mid = math.sqrt(dK_T * dK_PS)
    assert abs(sy.alpha_constraint(mid, sigma0, B) - 1.5) < 1e-12
    print(f"  Al 2024-T3 (B=0.09 in): (dK_eff)_T = {dK_T:.3f} ksi*sqrt(in) = {dK_T*1.098843:.2f} MPa*sqrt(m)")
    print(f"  Plane-stress completion (2*rho_Dug=B): (dK_eff)_PS = {dK_PS:.3f} ksi*sqrt(in), 2*rho_Dug/B = {two_rho/B:.12f}")
    print("  PASS\n")


if __name__ == "__main__":
    test_dugdale_green_identity()
    test_newman_1984_ca_closure()
    test_constraint_transition()
    print("ALL PHYSICS VALIDATION TESTS PASSED.")
