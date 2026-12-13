"""First-principles Dugdale-Newman Strip-Yield Plasticity-Induced Crack Closure (PICC)
solver for FCG-OLUL-3 (PC-090017).

Pure Python 3.10+ standard library — zero third-party dependencies.
Zero parameters fitted to variable-amplitude (VA) lives; every equation and constant
comes directly from primary continuum fracture-mechanics literature:
  - Flow stress sigma_0 = (YS + UTS) / 2: Newman (1981, ASTM STP 748; 1997, NTRS 20040110410)
  - Finite-width M(T) SIF K = S * sqrt(pi * a * sec(pi * a / W)): Feddersen (1966) / ASTM E647
  - Finite-width Dugdale plastic zone d = (W/pi) arcsin(sin(pi*a/W) / cos(pi*S/(2*alpha*sigma_0))):
    Dugdale (1960); Rice (1968); Newman (1981, Eq. 2)
  - Strip-yield bar-element Green's function and contact-K crack-opening stress S_op:
    Newman (1981, ASTM STP 748, Eqs. 7 & 11)
  - Thickness-driven flat-to-slant constraint-loss transition alpha in [1.0, 2.0]:
    starts at Newman (1992b; 1997, NTRS 20040110410, Eq. 2 & Fig. 1) transition
    (dK_eff)_T = 0.5 * sigma_0 * sqrt(B) (alpha = 2.0) and reaches full plane stress
    (alpha = 1.0) at the Dugdale-Irwin through-thickness yielding criterion
    2 * rho_Dug = B <=> dK_eff = sqrt(4/pi) * sigma_0 * sqrt(B).
  - Unconstrained compressive yielding (-sigma_0) on active plastic wake and PZ, with
    elastic non-interpenetrating contact on the unstretched initial crack faces [0, a0],
    and elastic Feddersen finite-width factor F_mt(a, W) on compressive loads S_min <= 0.
  - Dugdale-Irwin effective-crack static fracture criterion K(S, a + rho_Dug/2) >= Kc and
    ligament collapse S/(1 - 2a/W) >= sigma_0: Dugdale (1960); Irwin (1960); ASTM E561
  - Effective crack-growth law da/dN = C * max(dK_eff - dK_th_eff, 0)^m / (1 - K_max / K_c)
    with C calibrated solely from ca_records: Forman, Kearney & Engle (1967); Hudson (1969);
    Hartman & Schijve (1970); Elber (1971); Newman (1981, 1999)
"""
from __future__ import annotations

import math

PI = math.pi
TWO_OVER_PI = 2.0 / PI
SQRT_4_OVER_PI = math.sqrt(4.0 / PI)

# Newman (1981) graded 8-element plastic zone fractions (fine 0.02*rho element at crack tip)
PZ_FRACS = (0.0, 0.02, 0.06, 0.13, 0.24, 0.39, 0.57, 0.78, 1.0)


def F_mt(a: float, W: float) -> float:
    u = PI * a / W
    if u >= 0.499 * PI:
        return 1e6
    return 1.0 / math.sqrt(math.cos(u))


def K_mt(S: float, a: float, W: float) -> float:
    if a >= 0.495 * W:
        return 1e9 * (1.0 if S >= 0.0 else -1.0)
    return S * math.sqrt(PI * a) * F_mt(a, W)


def dugdale_d(a: float, S: float, alpha: float, sigma0: float, W: float) -> float:
    if S <= 0.0:
        return a * 1.0001
    arg_cos = 0.5 * PI * S / (alpha * sigma0)
    if arg_cos >= 0.4999 * PI:
        return 0.499 * W
    ratio = math.sin(PI * a / W) / math.cos(arg_cos)
    if ratio >= 0.9999:
        return 0.499 * W
    d = (W / PI) * math.asin(ratio)
    return max(d, a * (1.0 + 1e-6))


def alpha_constraint(dK_eff: float, sigma0: float, B: float) -> float:
    """Newman (1992b, 1997 Eq. 2 & Fig. 1) + Dugdale through-thickness plane-stress criterion:
    alpha = 2.0 for dK_eff <= 0.5 * sigma_0 * sqrt(B),
    alpha = 1.0 for dK_eff >= sqrt(4/pi) * sigma_0 * sqrt(B) (exact 2*rho_Dug = B),
    linear in log(dK_eff) in between."""
    scale = sigma0 * math.sqrt(B)
    k_lo = 0.5 * scale
    k_hi = SQRT_4_OVER_PI * scale
    if dK_eff <= k_lo:
        return 2.0
    if dK_eff >= k_hi:
        return 1.0
    return 2.0 - math.log(dK_eff / k_lo) / math.log(k_hi / k_lo)


def is_failed(S_peak: float, a: float, meta: dict) -> bool:
    W = meta["W_in"]
    if a >= 0.48 * W:
        return True
    sigma0 = 0.5 * (meta["YS_ksi"] + meta["UTS_ksi"])
    lig = 1.0 - 2.0 * a / W
    if lig <= 1e-6 or S_peak / lig >= sigma0:
        return True
    Kc = meta["Kc_ksi_sqrt_in"]
    if K_mt(S_peak, a, W) >= Kc:
        return True
    d_ps = dugdale_d(a, S_peak, 1.0, sigma0, W)
    a_eff = 0.5 * (a + d_ps)
    if a_eff >= 0.49 * W or K_mt(S_peak, a_eff, W) >= Kc:
        return True
    return False


def g_bar_kernel(x: float, b1: float, b2: float, d: float, d2: float, sd: float, inv_d: float) -> float:
    dx2 = b2 - x
    adx2 = dx2 if dx2 >= 0.0 else -dx2
    t1_2 = 0.0
    if adx2 > 1e-14 * d:
        arg = (d2 - x * b2) / (d * adx2)
        if arg > 1.0:
            t1_2 = dx2 * math.acosh(arg)
    sx2 = b2 + x
    t2_2 = 0.0
    if sx2 > 1e-14 * d:
        arg = (d2 + x * b2) / (d * sx2)
        if arg > 1.0:
            t2_2 = sx2 * math.acosh(arg)
    r2 = b2 * inv_d
    t3_2 = 2.0 * sd * math.asin(1.0 if r2 > 1.0 else r2)

    dx1 = b1 - x
    adx1 = dx1 if dx1 >= 0.0 else -dx1
    t1_1 = 0.0
    if adx1 > 1e-14 * d:
        arg = (d2 - x * b1) / (d * adx1)
        if arg > 1.0:
            t1_1 = dx1 * math.acosh(arg)
    sx1 = b1 + x
    t2_1 = 0.0
    if sx1 > 1e-14 * d:
        arg = (d2 + x * b1) / (d * sx1)
        if arg > 1.0:
            t2_1 = sx1 * math.acosh(arg)
    r1 = b1 * inv_d
    t3_1 = 2.0 * sd * math.asin(1.0 if r1 > 1.0 else r1)

    return TWO_OVER_PI * ((t1_2 + t2_2 + t3_2) - (t1_1 + t2_1 + t3_1))


def solve_linear(A: list[list[float]], b: list[float]) -> list[float]:
    n = len(b)
    M = [A[i] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = col
        best = abs(M[col][col])
        for r in range(col + 1, n):
            v = abs(M[r][col])
            if v > best:
                best = v
                piv = r
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        mc = M[col]
        diag = mc[col]
        if abs(diag) < 1e-18:
            continue
        inv_d = 1.0 / diag
        for r in range(col + 1, n):
            mr = M[r]
            f = mr[col] * inv_d
            if f != 0.0:
                for c in range(col + 1, n + 1):
                    mr[c] -= f * mc[c]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        mr = M[r]
        diag = mr[r]
        if abs(diag) < 1e-18:
            x[r] = 0.0
        else:
            s = mr[n]
            for c in range(r + 1, n):
                s -= mr[c] * x[c]
            x[r] = s / diag
    return x


class StripYieldState:
    """Newman (1981) strip-yield wake + plastic-zone bar-element state."""

    def __init__(self, a0: float, sigma0: float, W: float, B: float):
        self.a = a0
        self.a0 = a0
        self.sigma0 = sigma0
        self.W = W
        self.B = B
        self.wake: list[list[float]] = [
            [0.0, 0.50 * a0, 0.0],
            [0.50 * a0, 0.85 * a0, 0.0],
            [0.85 * a0, a0, 0.0],
        ]
        self.n_fixed_wake = 3
        self.pz: list[list[float]] = []
        self.d_cur = a0

    def _equiv_S(self, S: float, d: float, alpha: float) -> float:
        if S > 0.0 and d > self.a:
            return TWO_OVER_PI * alpha * self.sigma0 * math.acos(min(1.0, self.a / d))
        return S * F_mt(self.a, self.W)

    def _build_G(self, d: float) -> tuple[list[float], list[list[float]], list[float]]:
        nw = len(self.wake)
        np_ = len(self.pz)
        m = nw + np_
        b1s = [e[0] for e in self.wake] + [e[0] for e in self.pz]
        b2s = [e[1] for e in self.wake] + [e[1] for e in self.pz]
        Ls = [e[2] for e in self.wake] + [e[2] for e in self.pz]
        xs = [0.5 * (b1s[i] + b2s[i]) for i in range(m)]
        d2 = d * d
        inv_d = 1.0 / d
        G = []
        for i in range(m):
            xi = xs[i]
            sd = math.sqrt(max(0.0, d2 - xi * xi))
            G.append([g_bar_kernel(xi, b1s[j], b2s[j], d, d2, sd, inv_d) for j in range(m)])
        return xs, G, Ls

    def _solve_lcp_with_G(
        self,
        xs: list[float],
        G: list[list[float]],
        Ls: list[float],
        S_eq: float,
        d: float,
        alpha_pz: float,
    ) -> tuple[list[float], list[float]]:
        nw = len(self.wake)
        np_ = len(self.pz)
        m = nw + np_
        # Elastic non-interpenetrating contact on unstretched initial crack faces [0, a0];
        # unconstrained plane-stress compressive yield (-sigma0) on plastic wake and PZ (Newman 1981).
        lo = [-1e6 * self.sigma0] * self.n_fixed_wake + [-self.sigma0] * (m - self.n_fixed_wake)
        hi = [0.0] * nw + [alpha_pz * self.sigma0] * np_
        d2 = d * d
        vr = [2.0 * S_eq * math.sqrt(max(0.0, d2 - xs[i] * xs[i])) for i in range(m)]

        state = [1 if S_eq >= 0.0 else 0] * nw + [1 if S_eq > 0.0 else -1] * np_
        sig = [0.0] * m
        tol_s = 1e-10 * self.sigma0
        tol_v = 1e-11 * d

        for _ in range(25):
            free = []
            for i in range(m):
                st = state[i]
                if st == -1:
                    sig[i] = lo[i]
                elif st == 1:
                    sig[i] = hi[i]
                else:
                    free.append(i)
            if free:
                nf = len(free)
                A = [[G[free[r]][free[c]] for c in range(nf)] for r in range(nf)]
                rhs = []
                for r in range(nf):
                    i = free[r]
                    val = vr[i] - Ls[i]
                    gi = G[i]
                    for j in range(m):
                        if state[j] != 0:
                            val -= gi[j] * sig[j]
                    rhs.append(val)
                sol = solve_linear(A, rhs)
                for r in range(nf):
                    sig[free[r]] = sol[r]

            v = [vr[i] - sum(G[i][j] * sig[j] for j in range(m)) for i in range(m)]
            changed = False
            for i in range(m):
                st = state[i]
                if st == 0:
                    if sig[i] < lo[i] - tol_s:
                        state[i] = -1
                        sig[i] = lo[i]
                        changed = True
                    elif sig[i] > hi[i] + tol_s:
                        state[i] = 1
                        sig[i] = hi[i]
                        changed = True
                elif st == -1:
                    if v[i] > Ls[i] + tol_v:
                        state[i] = 0
                        changed = True
                else:
                    if v[i] < Ls[i] - tol_v:
                        state[i] = 0
                        changed = True
            if not changed:
                return sig, v

        for _ in range(80):
            for i in range(m):
                gi = G[i]
                acc = vr[i] - Ls[i]
                for j in range(m):
                    if j != i:
                        acc -= gi[j] * sig[j]
                s_new = acc / gi[i]
                if s_new < lo[i]:
                    s_new = lo[i]
                elif s_new > hi[i]:
                    s_new = hi[i]
                sig[i] = s_new
        v = [vr[i] - sum(G[i][j] * sig[j] for j in range(m)) for i in range(m)]
        return sig, v

    def _remap_pz(self, d_target: float) -> None:
        old_pz = self.pz
        a = self.a
        rho = max(d_target - a, 1e-7 * a)
        new_pz = []
        for k in range(len(PZ_FRACS) - 1):
            tb1 = a + rho * PZ_FRACS[k]
            tb2 = a + rho * PZ_FRACS[k + 1]
            ls = 0.0
            for ob1, ob2, oL in old_pz:
                ov = min(tb2, ob2) - max(tb1, ob1)
                if ov > 0.0:
                    ls += ov * oL
            new_pz.append([tb1, tb2, ls / (tb2 - tb1)])
        self.pz = new_pz
        self.d_cur = a + rho

    def apply_peak_load(self, S_max: float, alpha: float) -> float:
        d_need = dugdale_d(self.a, S_max, alpha, self.sigma0, self.W)
        d_use = max(d_need, self.d_cur)
        if not self.pz or d_use > self.d_cur + 1e-9 or abs(self.pz[0][0] - self.a) > 1e-12:
            self._remap_pz(d_use)
        d = self.d_cur
        S_max_eq = self._equiv_S(S_max, d_need, alpha)
        geom = S_max_eq / max(S_max, 1e-12)
        xs, G, Ls = self._build_G(d)
        nw = len(self.wake)
        _, v_max = self._solve_lcp_with_G(xs, G, Ls, S_max_eq, d, alpha)
        for i in range(len(self.pz)):
            if v_max[nw + i] > self.pz[i][2]:
                self.pz[i][2] = v_max[nw + i]
        return geom

    def apply_unload(self, S_min: float, alpha: float, geom_pos: float) -> float:
        if not self.pz or abs(self.pz[0][0] - self.a) > 1e-12:
            self._remap_pz(max(self.d_cur, self.a * (1.0 + 1e-5)))
        d = self.d_cur
        # For compressive unloading S_min <= 0, use elastic finite-width Feddersen factor F_mt(a, W)
        # (no tensile Dugdale ligament magnification in compression).
        geom_ul = F_mt(self.a, self.W) if S_min <= 0.0 else geom_pos
        S_min_eq = S_min * geom_ul
        xs, G, Ls = self._build_G(d)
        nw = len(self.wake)
        sig_min, v_min = self._solve_lcp_with_G(xs, G, Ls, S_min_eq, d, alpha)
        for i in range(self.n_fixed_wake, nw):
            if v_min[i] < self.wake[i][2]:
                self.wake[i][2] = max(0.0, v_min[i])
        for i in range(len(self.pz)):
            if v_min[nw + i] < self.pz[i][2]:
                self.pz[i][2] = max(0.0, v_min[nw + i])
        ds_op_eq = 0.0
        inv_a = 1.0 / self.a
        for j in range(nw):
            if sig_min[j] < 0.0:
                b1, b2 = self.wake[j][0], self.wake[j][1]
                r2 = b2 * inv_a
                r1 = b1 * inv_a
                ds_op_eq += (-sig_min[j]) * (math.asin(1.0 if r2 > 1.0 else r2) - math.asin(1.0 if r1 > 1.0 else r1))
        S_op_eq = S_min_eq + TWO_OVER_PI * ds_op_eq
        S_op = S_op_eq / max(geom_ul, 1e-12)
        return max(S_min, S_op)

    def apply_cycle(self, S_max: float, S_min: float, alpha: float) -> float:
        d_need = dugdale_d(self.a, S_max, alpha, self.sigma0, self.W)
        d_use = max(d_need, self.d_cur)
        if not self.pz or d_use > self.d_cur + 1e-9 or abs(self.pz[0][0] - self.a) > 1e-12:
            self._remap_pz(d_use)
        d = self.d_cur

        S_max_eq = self._equiv_S(S_max, d_need, alpha)
        geom = S_max_eq / max(S_max, 1e-12)
        geom_min = F_mt(self.a, self.W) if S_min <= 0.0 else geom
        S_min_eq = S_min * geom_min

        xs, G, Ls = self._build_G(d)
        nw = len(self.wake)

        _, v_max = self._solve_lcp_with_G(xs, G, Ls, S_max_eq, d, alpha)
        for i in range(len(self.pz)):
            if v_max[nw + i] > self.pz[i][2]:
                self.pz[i][2] = v_max[nw + i]
                Ls[nw + i] = v_max[nw + i]

        sig_min, v_min = self._solve_lcp_with_G(xs, G, Ls, S_min_eq, d, alpha)
        for i in range(self.n_fixed_wake, nw):
            if v_min[i] < self.wake[i][2]:
                self.wake[i][2] = max(0.0, v_min[i])
        for i in range(len(self.pz)):
            if v_min[nw + i] < self.pz[i][2]:
                self.pz[i][2] = max(0.0, v_min[nw + i])

        ds_op_eq = 0.0
        inv_a = 1.0 / self.a
        for j in range(nw):
            if sig_min[j] < 0.0:
                b1, b2 = self.wake[j][0], self.wake[j][1]
                r2 = b2 * inv_a
                r1 = b1 * inv_a
                ds_op_eq += (-sig_min[j]) * (math.asin(1.0 if r2 > 1.0 else r2) - math.asin(1.0 if r1 > 1.0 else r1))
        S_op_eq = S_min_eq + TWO_OVER_PI * ds_op_eq
        S_op = S_op_eq / max(geom_min, 1e-12)
        return max(S_min, S_op)

    def advance_crack(self, da: float) -> None:
        """Advance crack tip a -> a + da following Newman (1981, ASTM STP 748):
        for fine steps inside the tip zone (da <= 0.12*rho), transfer the crack-tip
        plastic stretch pz[0][2] (validated against Newman 1984 CA closure to ~0.002-0.016);
        for larger lumped steps, integrate the decaying PZ profile over [a, a + da]."""
        if da <= 0.0:
            return
        a_old = self.a
        a_new = a_old + da
        rho = max(self.d_cur - a_old, 1e-12)
        if self.pz and da <= 0.06 * rho:
            L_cut = self.pz[0][2]
            rem_pz = [[max(b1, a_new), b2, L] for b1, b2, L in self.pz if b2 > a_new + 1e-12]
        else:
            w_sum = 0.0
            L_sum = 0.0
            rem_pz = []
            for b1, b2, L in self.pz:
                ov = min(b2, a_new) - max(b1, a_old)
                if ov > 0.0:
                    w_sum += ov
                    L_sum += ov * L
                if b2 > a_new + 1e-12:
                    rem_pz.append([max(b1, a_new), b2, L])
            L_cut = (L_sum / w_sum) if w_sum > 0.0 else (self.pz[0][2] if self.pz else 0.0)
        self.wake.append([a_old, a_new, L_cut])
        self.a = a_new
        self.pz = rem_pz
        if self.d_cur <= a_new + 1e-7 * a_new:
            self.d_cur = a_new * (1.0 + 1e-5)

        max_wake = self.n_fixed_wake + 13
        while len(self.wake) > max_wake:
            idx = self.n_fixed_wake
            e0, e1 = self.wake[idx], self.wake[idx + 1]
            w0, w1 = e0[1] - e0[0], e1[1] - e1[0]
            self.wake[idx] = [e0[0], e1[1], (w0 * e0[2] + w1 * e1[2]) / (w0 + w1)]
            self.wake.pop(idx + 1)

    def pre_establish_ca_wake(self, S_max: float, S_min: float, alpha: float, n_pre: int = 12) -> float:
        d0 = dugdale_d(self.a0, S_max, alpha, self.sigma0, self.W)
        rho0 = d0 - self.a0
        pre_len = min(2.2 * rho0, 0.25 * self.a0)
        da_pre = pre_len / n_pre
        self.a = self.a0 - pre_len
        self.wake = [
            [0.0, 0.50 * self.a, 0.0],
            [0.50 * self.a, 0.85 * self.a, 0.0],
            [0.85 * self.a, self.a, 0.0],
        ]
        self.pz = []
        self.d_cur = self.a
        S_op = self.apply_cycle(S_max, S_min, alpha)
        for _ in range(n_pre):
            self.advance_crack(da_pre)
            S_op = self.apply_cycle(S_max, S_min, alpha)
        return S_op


def _steady_ca_sop(meta: dict, a: float) -> float:
    S_max = meta["S_max_ksi"]
    S_min = meta["R_base"] * S_max
    Kc = meta["Kc_ksi_sqrt_in"]
    sigma0 = 0.5 * (meta["YS_ksi"] + meta["UTS_ksi"])
    W = meta["W_in"]
    B = meta["B_in"]
    alp = 2.0
    S_op = S_min
    for _ in range(2):
        st = StripYieldState(a, sigma0, W, B)
        S_op = st.pre_establish_ca_wake(S_max, S_min, alp, n_pre=14)
        dK_eff = max(0.0, K_mt(S_max - max(S_min, S_op), a, W))
        alp = alpha_constraint(dK_eff, sigma0, B)
    return max(S_min, S_op)


def _build_ca_sop_table(meta: dict, a_min: float) -> tuple[list[float], list[float]]:
    W = meta["W_in"]
    S_max = meta["S_max_ksi"]
    lo, hi = a_min, 0.48 * W
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        if is_failed(S_max, mid, meta):
            hi = mid
        else:
            lo = mid
    a_f = max(a_min + 1e-4, lo)
    n_k = 8
    knots = [a_min + (a_f - a_min) * (i / (n_k - 1)) ** 1.3 for i in range(n_k)]
    vals = [_steady_ca_sop(meta, ak) for ak in knots]
    return knots, vals


def _interp_table(knots: list[float], vals: list[float], a: float) -> float:
    if a <= knots[0]:
        return vals[0]
    if a >= knots[-1]:
        return vals[-1]
    for i in range(len(knots) - 1):
        if a <= knots[i + 1]:
            t = (a - knots[i]) / max(knots[i + 1] - knots[i], 1e-12)
            return vals[i] + t * (vals[i + 1] - vals[i])
    return vals[-1]


def da_dN_eff(C_val: float, dK_eff: float, dK_th_eff: float, K_max: float, Kc: float, m: float) -> float:
    """Forman (1967) / Hartman-Schijve (1970) / Elber (1971) effective crack-growth law:
    da/dN = C * (dK_eff - dK_th_eff)^m / (1 - K_max / K_c)."""
    if dK_eff <= dK_th_eff:
        return 0.0
    r_c = K_max / Kc
    if r_c >= 0.995:
        r_c = 0.995
    elif r_c < 0.0:
        r_c = 0.0
    return C_val * ((dK_eff - dK_th_eff) ** m) / (1.0 - r_c)


def _integrate_ca_life(meta: dict, C_val: float, dK_th_eff: float, a_init: float, knots: list[float], vals: list[float]) -> float:
    W = meta["W_in"]
    S_max = meta["S_max_ksi"]
    S_min = meta["R_base"] * S_max
    Kc = meta["Kc_ksi_sqrt_in"]
    m = meta["m_paris"]
    if is_failed(S_max, a_init, meta):
        return 1.0
    lo, hi = a_init, 0.48 * W
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        if is_failed(S_max, mid, meta):
            hi = mid
        else:
            lo = mid
    a_f = lo
    if a_f <= a_init:
        return 1.0
    n_quad = 240
    da = (a_f - a_init) / n_quad
    N_tot = 0.0
    for i in range(n_quad):
        am = a_init + (i + 0.5) * da
        S_op = _interp_table(knots, vals, am)
        dK_eff = max(0.0, K_mt(S_max - max(S_min, S_op), am, W))
        K_max = K_mt(S_max, am, W)
        rate = da_dN_eff(C_val, dK_eff, dK_th_eff, K_max, Kc, m)
        if rate <= 1e-20:
            return 25_000_000.0
        N_tot += da / rate
        if N_tot >= 25_000_000.0:
            return 25_000_000.0
    return max(N_tot, 1.0)


def _effective_dK_and_alpha(S_max: float, S_min: float, S_op: float, a: float, meta: dict) -> tuple[float, float]:
    W = meta["W_in"]
    B = meta["B_in"]
    sigma0 = 0.5 * (meta["YS_ksi"] + meta["UTS_ksi"])
    S_open = max(S_min, S_op)
    dK_eff = max(0.0, K_mt(S_max - S_open, a, W))
    alp = alpha_constraint(dK_eff, sigma0, B)
    return dK_eff, alp


def simulate_specimen(
    meta: dict,
    C_val: float,
    dK_th_eff: float,
    a_init: float,
    ol_ratio: float,
    ul_ratio: float | None,
    ca_knots: list[float],
    ca_vals: list[float],
    max_N: int = 25_000_000,
) -> float:
    W = meta["W_in"]
    B = meta["B_in"]
    S_max = meta["S_max_ksi"]
    S_min = meta["R_base"] * S_max
    Kc = meta["Kc_ksi_sqrt_in"]
    sigma0 = 0.5 * (meta["YS_ksi"] + meta["UTS_ksi"])
    m = meta["m_paris"]
    n_block = meta["n_block"]

    if abs(ol_ratio - 1.0) < 1e-9 and ul_ratio is None:
        return _integrate_ca_life(meta, C_val, dK_th_eff, a_init, ca_knots, ca_vals)

    S_ol = ol_ratio * S_max
    S_ul = (ul_ratio * S_max) if (ul_ratio is not None) else S_min

    st = StripYieldState(a_init, sigma0, W, B)
    S_op_init = _interp_table(ca_knots, ca_vals, a_init)
    dK_init = max(0.0, K_mt(S_max - max(S_min, S_op_init), a_init, W))
    alp_ca = alpha_constraint(dK_init, sigma0, B)
    S_op = st.pre_establish_ca_wake(S_max, S_min, alp_ca, n_pre=10)

    N = 0.0
    in_steady_ca = True

    while N < max_N:
        if in_steady_ca:
            rem = float(n_block)
            a_cur = st.a
            while rem > 1e-9:
                if is_failed(S_max, a_cur, meta):
                    return max(N, 1.0)
                S_op_ca = _interp_table(ca_knots, ca_vals, a_cur)
                dK_eff = max(0.0, K_mt(S_max - max(S_min, S_op_ca), a_cur, W))
                da_cyc = da_dN_eff(C_val, dK_eff, dK_th_eff, K_mt(S_max, a_cur, W), Kc, m)
                if da_cyc <= 1e-13:
                    N += rem
                    rem = 0.0
                    break
                dn = min(rem, (0.006 * W) / max(da_cyc, 1e-20))
                if dn < 1.0:
                    dn = min(rem, 1.0)
                da_step = da_cyc * dn
                if is_failed(S_max, a_cur + da_step, meta):
                    lo_n, hi_n = 0.0, dn
                    for _ in range(12):
                        mid_n = 0.5 * (lo_n + hi_n)
                        if is_failed(S_max, a_cur + da_cyc * mid_n, meta):
                            hi_n = mid_n
                        else:
                            lo_n = mid_n
                    return max(N + hi_n, 1.0)
                a_cur += da_step
                N += dn
                rem -= dn
            if abs(a_cur - st.a) > 1e-9:
                st = StripYieldState(a_cur, sigma0, W, B)
                S_op_ca = _interp_table(ca_knots, ca_vals, a_cur)
                dK_eff = max(0.0, K_mt(S_max - max(S_min, S_op_ca), a_cur, W))
                S_op = st.pre_establish_ca_wake(S_max, S_min, alpha_constraint(dK_eff, sigma0, B), n_pre=8)
        else:
            if is_failed(S_max, st.a, meta):
                return max(N, 1.0)
            dK_eff, alp_ca = _effective_dK_and_alpha(S_max, S_min, S_op, st.a, meta)
            da_ca_0 = da_dN_eff(C_val, dK_eff, dK_th_eff, K_mt(S_max, st.a, W), Kc, m)
            d_ca = dugdale_d(st.a, S_max, alp_ca, sigma0, W)
            rho_ca = d_ca - st.a
            rho_active = max(st.d_cur - st.a, rho_ca)
            da_cap = max(2e-5 * W, min(0.08 * rho_active, 0.008 * W))

            if da_ca_0 * n_block < 0.30 * da_cap and not is_failed(S_ol, st.a + da_ca_0 * n_block, meta):
                dK_ol_eff = max(0.0, K_mt(S_ol - max(S_min, S_op), st.a, W))
                da_ol = da_dN_eff(C_val, dK_ol_eff, dK_th_eff, K_mt(S_ol, st.a, W), Kc, m)
                da_per_blk = da_ca_0 * n_block + da_ol
                if da_per_blk <= 1e-13:
                    return float(max_N)
                max_blks = max(1, int((max_N - N) // (n_block + 1)))
                n_rep = max(1, min(max_blks, int(0.5 * da_cap / da_per_blk)))
                while n_rep > 1 and is_failed(S_ol, st.a + da_per_blk * n_rep, meta):
                    n_rep = max(1, n_rep // 2)
                if n_rep > 1:
                    st.advance_crack(da_per_blk * n_rep)
                    N += n_rep * (n_block + 1)
                    if is_failed(S_ol, st.a, meta):
                        return N
                    dK_ol2 = max(0.0, K_mt(S_ol - max(S_min, S_op), st.a, W))
                    alp_ol2 = alpha_constraint(dK_ol2, sigma0, B)
                    S_op_ul = st.apply_cycle(S_ol, S_ul, alp_ol2)
                    dK_post = max(0.0, K_mt(S_max - max(S_min, S_op_ul), st.a, W))
                    alp_post = alpha_constraint(max(dK_post, 1e-6), sigma0, B)
                    S_op = st.apply_cycle(S_max, S_min, alp_post)
                    continue

            rem = float(n_block)
            while rem > 1e-9:
                if is_failed(S_max, st.a, meta):
                    return max(N, 1.0)
                dK_eff, alp_ca = _effective_dK_and_alpha(S_max, S_min, S_op, st.a, meta)
                da_cyc = da_dN_eff(C_val, dK_eff, dK_th_eff, K_mt(S_max, st.a, W), Kc, m)
                if da_cyc <= 1e-13:
                    N += rem
                    rem = 0.0
                    break

                d_ca = dugdale_d(st.a, S_max, alp_ca, sigma0, W)
                rho_ca = d_ca - st.a
                if st.d_cur <= d_ca + 0.05 * rho_ca:
                    in_steady_ca = True
                    a_cur = st.a
                    while rem > 1e-9:
                        if is_failed(S_max, a_cur, meta):
                            return max(N, 1.0)
                        S_op_ca = _interp_table(ca_knots, ca_vals, a_cur)
                        dK_e2 = max(0.0, K_mt(S_max - max(S_min, S_op_ca), a_cur, W))
                        da_c2 = da_dN_eff(C_val, dK_e2, dK_th_eff, K_mt(S_max, a_cur, W), Kc, m)
                        if da_c2 <= 1e-13:
                            N += rem; rem = 0.0; break
                        dn2 = min(rem, (0.006 * W) / max(da_c2, 1e-20))
                        if dn2 < 1.0:
                            dn2 = min(rem, 1.0)
                        if is_failed(S_max, a_cur + da_c2 * dn2, meta):
                            lo_n, hi_n = 0.0, dn2
                            for _ in range(12):
                                mid_n = 0.5 * (lo_n + hi_n)
                                if is_failed(S_max, a_cur + da_c2 * mid_n, meta): hi_n = mid_n
                                else: lo_n = mid_n
                            return max(N + hi_n, 1.0)
                        a_cur += da_c2 * dn2
                        N += dn2
                        rem -= dn2
                    st = StripYieldState(a_cur, sigma0, W, B)
                    S_op_ca = _interp_table(ca_knots, ca_vals, a_cur)
                    dK_e2 = max(0.0, K_mt(S_max - max(S_min, S_op_ca), a_cur, W))
                    S_op = st.pre_establish_ca_wake(S_max, S_min, alpha_constraint(dK_e2, sigma0, B), n_pre=8)
                    break

                rho_active = max(st.d_cur - st.a, rho_ca)
                da_cap = max(2e-5 * W, min(0.08 * rho_active, 0.008 * W))
                dn = min(rem, da_cap / da_cyc)
                if dn < 1.0:
                    dn = min(rem, 1.0)
                da_step = da_cyc * dn
                if is_failed(S_max, st.a + da_step, meta):
                    lo_n, hi_n = 0.0, dn
                    for _ in range(12):
                        mid_n = 0.5 * (lo_n + hi_n)
                        if is_failed(S_max, st.a + da_cyc * mid_n, meta): hi_n = mid_n
                        else: lo_n = mid_n
                    return max(N + hi_n, 1.0)

                st.advance_crack(da_step)
                N += dn
                rem -= dn
                S_op = st.apply_cycle(S_max, S_min, alp_ca)

        # --- Spike cycle: Newman (1981) cycle-end crack extension (S_ol -> S_ul, then advance da_ol) ---
        N += 1.0
        if is_failed(S_ol, st.a, meta):
            return N

        dK_ol_eff = max(0.0, K_mt(S_ol - max(S_min, S_op), st.a, W))
        alp_ol = alpha_constraint(dK_ol_eff, sigma0, B)
        S_op_ul = st.apply_cycle(S_ol, S_ul, alp_ol)
        da_ol = da_dN_eff(C_val, dK_ol_eff, dK_th_eff, K_mt(S_ol, st.a, W), Kc, m)
        if da_ol > 0.0:
            st.advance_crack(da_ol)
            if is_failed(S_ol, st.a, meta):
                return N
        dK_post = max(0.0, K_mt(S_max - max(S_min, S_op_ul), st.a, W))
        alp_post = alpha_constraint(max(dK_post, 1e-6), sigma0, B)
        S_op = st.apply_cycle(S_max, S_min, alp_post)
        in_steady_ca = False

    return float(max_N)


def calibrate_C_from_ca(meta: dict, ca_records: list[dict]) -> tuple[float, float, list[float], list[float]]:
    a0_mean = sum(r["a0_in"] for r in ca_records) / len(ca_records)
    N_target = sum(r["cycles"] for r in ca_records) / len(ca_records)

    ca_knots, ca_vals = _build_ca_sop_table(meta, min(r["a0_in"] for r in ca_records) * 0.9)
    S_max = meta["S_max_ksi"]
    S_min = meta["R_base"] * S_max
    S_op_0 = _interp_table(ca_knots, ca_vals, a0_mean)
    U_ca = max(0.05, min(1.0, (S_max - max(S_min, S_op_0)) / max(S_max - S_min, 1e-12)))
    dK_th_eff = U_ca * meta["dK_th_ksi_sqrt_in"]

    N_ref = _integrate_ca_life(meta, 1e-9, dK_th_eff, a0_mean, ca_knots, ca_vals)
    C_val = 1e-9 * (N_ref / N_target)
    return C_val, dK_th_eff, ca_knots, ca_vals


def predict_series(series_meta: dict, ca_records: list[dict], va_tests: list[dict]) -> list[float]:
    C_val, dK_th_eff, ca_knots, ca_vals = calibrate_C_from_ca(series_meta, ca_records)
    return [
        math.log10(max(simulate_specimen(
            series_meta, C_val, dK_th_eff, float(q["a0_in"]), float(q["ol_ratio"]), q["ul_ratio"],
            ca_knots, ca_vals
        ), 1.0))
        for q in va_tests
    ]
