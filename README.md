# PC-90017 (`FCG-OLUL-3`): First-Principles Dugdale–Newman Strip-Yield Plasticity-Induced Crack Closure Solver Without Spectrum Refitting

**Target Problem:** [OpenRSI Physics Commons `PC-90017` (`FCG-OLUL-3`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/360)  
**Pinned Reference Verifier:** [`xallace/physics-commons-fcg-olul3` @ `0039ea165bee49dab7e8fbe0264ad6b89dafd1fd`](https://github.com/xallace/physics-commons-fcg-olul3/tree/0039ea165bee49dab7e8fbe0264ad6b89dafd1fd)  
**Evaluation Mode:** `retrospective_public_nasa_tables` (`fcg-olul-v2`, `n = 61` scored VA tests across Al 2024-T3 RT, Ti-62222-STA RT, and Ti-62222-STA 350 °F)  
**Frozen Solver SHA-256 (LF-normalized):** `b73defa0e6bba2a339d981afbeab2abba0f3bfde8134b3ae3246fcd53cd6ce7d` (`strip_yield_picc.py`)  
**Dataset SHA-256 (LF-normalized):** `b3bc30109824fb8aa3179df14a93d78a5e17fcf45c4cc3a29ddb609a02ba0443` (`data/nasa_ol_ul_v2.json`)  
**Milestone Achieved:** **Official Milestone A (`A_first_contribution = true`)**, with **all 4 physics/anti-gaming gates PASS** (`all_gates_pass = true`) and **zero variable-amplitude (VA) parameters fitted**.

---

## Executive Summary

We present [`strip_yield_picc.py`](strip_yield_picc.py), a pure Python 3.10+ standard-library (zero third-party dependencies) implementation of a **first-principles Dugdale–Newman strip-yield plasticity-induced crack closure (PICC) solver** with thickness-driven flat-to-slant constraint loss and an Elber–Hartman–Schijve–Forman effective crack-growth law.

- **Zero VA spectrum refitting & zero alloy/temperature branching:** Only the per-series effective Paris prefactor $C$ is calibrated algebraically from the constant-amplitude calibration records (`ca_records`). Every fixed continuum-mechanics constant is taken directly from primary fracture-mechanics literature (CA/static data only) and recorded in [`calibration_record.json`](calibration_record.json).
- **Headline performance (`n = 61` VA lives, `fcg-olul-v2`):**
  - **Pooled ALL VA (`n = 61`):** `RMSE = 0.2405` log₁₀ decades (58.5% lower than the best bundled external-calibration baseline Wheeler `0.5793`), `bias = -0.0609`, **`F2 = 86.9%` (53/61)**, **`F3 = 95.1%` (58/61)**.
  - **Periodic Overloads (`OL`, `n = 36`):** `RMSE = 0.2185`, `bias = -0.0347`, **`F2 = 91.7%` (33/36)**, `F3 = 94.4%`.
  - **Periodic Overloads + Compressive Underloads (`OL+UL`, `n = 25`):** `RMSE = 0.2691` (54.7% lower than Wheeler `0.5941` and 64.8% lower than Johnson MPYZ `0.7645`), `bias = -0.0986`, **`F2 = 80.0%` (20/25)**, **`F3 = 96.0%` (24/25)**.
  - **Per-series:** `Al2024T3_RT = 0.1900` (`F2 = 94.3%`, `F3 = 97.1%`), `Ti62222STA_RT = 0.2275` (`bias = +0.0089`, `F2 = 87.5%`, **`F3 = 100.0%`**), `Ti62222STA_350F = 0.3790` (`bias = -0.1982`, `F2 = 60.0%`, `F3 = 80.0%`).
  - **Matched published comparison (`Al2024T3_RT` OL, `n = 18`):** `RMSE = 0.2110`, `F2 = 94.4%` (17/18), compared to Newman (1997, Fig. 4) FASTRAN-II (`RMSE = 0.3142`, `F2 = 77.8%`, calibrated on multi-$R$ curves and spectrum-selected constraint-loss rates).
- **All 4 Verifier Gates PASS (`all_gates_pass = true`):**
  - `ca_limit_pass = true` (`max_ca_limit_err = 0.0000`)
  - `static_fracture_pass = true` (`max_static_fracture_excess_cycles = 0.0`)
  - `ul_monotonicity_pass = true` (`max_ul_monotonicity_violation = 0.0`)
  - `property_smoothness_pass = true` (`max_property_perturb_jump = 0.0494 <= 0.12`)
- **Official Verifier Milestones:** Meets **Milestone A (`A_first_contribution = true`)** cleanly, and exceeds 5 of the 7 Milestone B sub-criteria (`ALL RMSE 0.2405 <= 0.250`, `OL RMSE 0.2185 <= 0.250`, `F2 86.9% >= 78%`, `F3 95.1% >= 92%`, and `Al2024T3_RT` / `Ti62222STA_RT` well below `0.300`). The remaining bottleneck to Milestone B is honestly localized to `Ti62222STA_350F` (`0.3790`, `n = 10`, where $K_c$ is carried forward from RT as a conservative floor and only a single CA calibration specimen is available) and mild negative `OL+UL` bias (`-0.0986` vs `0.080`).

---

## Physical Formulation

All governing equations use only the anonymous inputs in `series_meta` (`W_in`, `B_in`, `S_max_ksi`, `R_base`, `n_block`, `YS_ksi`, `UTS_ksi`, `Kc_ksi_sqrt_in`, `m_paris`, `dK_th_ksi_sqrt_in`) and `ca_records`.

### 1. Stress Intensity Factor, Flow Stress & Finite-Width Dugdale Plastic Zone
- **Flow stress:** $\sigma_0 = \frac{1}{2}(R_{p0.2} + R_m)$ (Newman 1981, 1997).
- **Finite-width `M(T)` geometry factor:** $F_{\mathrm{MT}}(a, W) = \sqrt{\sec(\pi a / W)}$, $K(S, a) = S\sqrt{\pi a}\,F_{\mathrm{MT}}(a, W)$ (Feddersen 1966; ASTM E647).
- **Finite-width Dugdale plastic-zone tip $d$:**
  $$d(a, S, \alpha) = \frac{W}{\pi}\arcsin\!\left(\frac{\sin(\pi a / W)}{\cos\!\big(\frac{\pi S}{2\alpha\sigma_0}\big)}\right)$$
  for tensile stress $S > 0$ (Dugdale 1960; Newman 1981 Eq. 2), with exact singularity-cancelling equivalent infinite-plate remote stress $S_{\mathrm{eq}} = \frac{2\alpha\sigma_0}{\pi}\arccos(a/d)$ in tension and elastic Feddersen stress $S_{\mathrm{eq}} = S\,F_{\mathrm{MT}}(a, W)$ under compression ($S \le 0$).

### 2. Newman (1981) Strip-Yield Bar-Element Linear Complementarity Problem (LCP)
Following Newman (1981, Eqs. 7 & 11), the crack-line material on $[0, d]$ is discretized into:
- **8 graded plastic-zone bar elements** ahead of $a$ (`PZ_FRACS = (0, 0.02, 0.06, 0.13, 0.24, 0.39, 0.57, 0.78, 1.0)`),
- **Up to 13 active plastic wake elements** left behind the advancing crack tip (merging oldest wake elements by width-weighted stretch conservation), and
- **3 unstretched initial crack-face elastic-contact elements** on $[0, a_0]$ ($L_i = 0$, rigid non-interpenetration under compressive underloads $S_{\mathrm{UL}} < 0$).

For a uniform stress bar on $[b_1, b_2]$ along a crack of total Dugdale half-length $d$, the Muskhelishvili crack-opening displacement Green's function kernel (Newman 1981, Eq. 7) is:
$$G(x; b_1, b_2, d) = \frac{2}{\pi}\Big[(b-x)\operatorname{arccosh}\!\left(\frac{d^2 - xb}{d|b-x|}\right) + (b+x)\operatorname{arccosh}\!\left(\frac{d^2 + xb}{d(b+x)}\right) + 2\sqrt{d^2-x^2}\arcsin\!\left(\frac{b}{d}\right)\Big]_{b_1}^{b_2}$$
At peak load $S_{\mathrm{peak}}$, tensile bar stresses satisfy $0 \le \sigma_i \le \alpha\sigma_0$ (with wake bars unable to carry tension, $\sigma_i \le 0$), yielding plastic stretches $L_i$ where $\sigma_i = \alpha\sigma_0$. During unloading to $S_{\min}$ (including compressive underloads $S_{\mathrm{UL}} < 0$), wake and plastic-zone elements obey unconstrained compressive yielding $-\sigma_0 \le \sigma_i \le 0$ (crushing the overload plastic wake under compressive underloads without any empirical underload parameter!), solved via exact active-set linear elimination. The crack-opening stress $S_{\mathrm{op}}$ is then computed directly from Newman (1981, Eq. 11) as the remote tensile stress needed to cancel the residual crack-face contact stress intensity factor $K_{\mathrm{contact}}$:
$$S_{\mathrm{op}} = \frac{2}{\pi F_{\mathrm{MT}}(a, W)}\sum_{i \in \text{wake}} (-\sigma_i^{\mathrm{min}})\left[\arcsin\!\left(\frac{b_{2,i}}{a}\right) - \arcsin\!\left(\frac{b_{1,i}}{a}\right)\right]$$

### 3. Thickness-Driven Flat-to-Slant Constraint-Loss Transition ($\alpha \in [1.0, 2.0]$)
As demonstrated by Newman (1992b, 1997) and Newman, Bigelow & Shivakumar (1993), constraint loss as the plastic zone approaches sheet thickness $B$ governs variable-amplitude overload retardation in thin aerospace sheet. We use zero fitted transition constants:
- **High-constraint bound ($\alpha = 2.0$):** holds for $\Delta K_{\mathrm{eff}} \le (\Delta K_{\mathrm{eff}})_T = 0.5\,\sigma_0\sqrt{B}$ (exact Newman 1992b / 1997 Eq. 2 & Fig. 1 thin-sheet bound).
- **Plane-stress completion ($\alpha = 1.0$):** holds for $\Delta K_{\mathrm{eff}} \ge (\Delta K_{\mathrm{eff}})_{\mathrm{PS}} = \sqrt{4/\pi}\,\sigma_0\sqrt{B} \approx 1.1284\,\sigma_0\sqrt{B}$, derived analytically from the exact Dugdale through-thickness yielding condition $2\rho_{\mathrm{Dug}} = B$ with $\rho_{\mathrm{Dug}} = \frac{\pi}{8}(K/\sigma_0)^2$.
- **Transition regime:** linear interpolation in $\log(\Delta K_{\mathrm{eff}})$ between $(\Delta K_{\mathrm{eff}})_T$ and $(\Delta K_{\mathrm{eff}})_{\mathrm{PS}}$ (Newman 1997, p. 3).

### 4. Effective Crack-Growth Law, CA-Only Calibration & Static Fracture
Combining Elber (1971) effective stress intensity factor range $\Delta K_{\mathrm{eff}} = K(S_{\max} - \max(S_{\min}, S_{\mathrm{op}}), a)$, Hartman & Schijve (1970) near-threshold scaling, and Forman, Kearney & Engle (1967) / Hudson (1969) unstable-fracture acceleration:
$$\frac{da}{dN} = C\,\frac{\max(\Delta K_{\mathrm{eff}} - \Delta K_{\mathrm{th,eff}}, 0)^m}{1 - K_{\max}/K_c}, \qquad \Delta K_{\mathrm{th,eff}} = U_{\mathrm{CA}}(\bar{a}_0)\,\Delta K_{\mathrm{th}}$$
where $U_{\mathrm{CA}}(\bar{a}_0) = (S_{\max} - \max(S_{\min}, S_{\mathrm{op,CA}}(\bar{a}_0))) / (S_{\max} - S_{\min})$ converts the supplied baseline-$R$ threshold $\Delta K_{\mathrm{th}}$ to an intrinsic closure-free threshold, and $C$ is scaled algebraically so that integrating the steady-state CA strip-yield closure table over $[\bar{a}_0, a_f]$ reproduces the exact mean CA life $\bar{N}_{\mathrm{CA}}$ of `ca_records` (`max_ca_limit_err = 0.0`).

Static fracture occurs when $a \ge 0.48 W$, OR plane-stress net-section collapse $S_{\mathrm{peak}}/(1 - 2a/W) \ge \sigma_0$, OR Dugdale–Irwin effective-crack toughness $K(S_{\mathrm{peak}}, a + \frac{1}{2}\rho_{\mathrm{Dug}}(a, S_{\mathrm{peak}}, 1)) \ge K_c$.

---

## Verification Results

### 1. Full Benchmark Comparison (`fcg-olul-v2`, `n = 61` VA Tests)

| Model | ALL RMSE ($\log_{10}$) | Factor-2 / Factor-3 | OL RMSE ($n=36$) | OL+UL RMSE ($n=25$) | OL+UL Bias | Al 2024-T3 ($n=35$) | Ti RT ($n=16$) | Ti 350 °F ($n=10$) | Gates | Milestone |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Bundled Linear Paris (`0` params) | 1.1463 | 26.2% / 32.8% | 1.2200 | 1.0308 | -0.7688 | 0.8985 | 1.3149 | 1.5566 | PASS | — |
| Bundled Wheeler ($m_W = 1.43$) | 0.5793 | 39.3% / 50.8% | 0.5687 | 0.5941 | -0.0752 | 0.6253 | 0.4643 | 0.5776 | PASS | — |
| Bundled Gen. Willenborg ($S_{\mathrm{so}} = 2.3$) | 0.6207 | 36.1% / 54.1% | 0.4357 | 0.8165 | +0.5210 | 0.7180 | 0.4263 | 0.5053 | PASS | — |
| Bundled Johnson MPYZ ($B = 2.3$) | 0.5858 | 39.3% / 62.3% | 0.4191 | 0.7645 | -0.1360 | 0.6416 | 0.4265 | 0.6012 | PASS | — |
| **Milestone A Threshold** | `<= 0.350` | `>= 65.0%` / — | `<= 0.350` | `<= 0.380` | — | `<= 0.420` | `<= 0.420` | `<= 0.420` | ALL PASS | **A** |
| **This Work (`strip_yield_picc.py`)** | **0.2405** | **86.9% / 95.1%** | **0.2185** | **0.2691** | **-0.0986** | **0.1900** | **0.2275** | **0.3790** | **ALL PASS** | **A (PASS)** |

### 2. Matched Published Comparison (`Al2024T3_RT` Periodic OL Subset, `n = 18`)

| Model / Source (`n = 18` Al 2024-T3 OL) | RMSE ($\log_{10}$) | Bias | Factor-2 / Factor-3 | Max $|\text{err}|$ | Calibration Scope |
| :--- | :---: | :---: | :---: | :---: | :--- |
| FASTRAN-II, constant $\alpha = 2$ (Newman 1997 Fig. 4 dashed) | 0.7420 | -0.2703 | 27.8% / 44.4% | 1.222 | Multi-$R$ $\Delta K_{\mathrm{eff}}$–$da/dN$ curve + TPFC |
| FASTRAN-II, constraint loss $\alpha: 2 \to 1$ (Newman 1997 Fig. 4 solid) | 0.3142 | -0.0488 | 77.8% / 83.3% | 0.717 | Multi-$R$ curve + spectrum-selected constraint-loss rates + TPFC |
| **This Work (`strip_yield_picc.py`, frozen)** | **0.2110** | **-0.1109** | **94.4% / 94.4%** | **0.6767** | **6 CA lives + NASA `v2` scalars only (0 VA parameters)** |

### 3. Independent Physics Validation (`verify_physics.py`)
See [`physics_validation.txt`](physics_validation.txt):
1. **Exact Dugdale / Newman (1981) Eq. (7) Green's Function Identity:** Reproduces the analytical Dugdale half-CTOD $v_{\mathrm{exact}}(a) = \frac{4\alpha\sigma_0}{\pi E'}a\ln(d/a)$ to relative error `7.206e-15`, with exact `0.000e+00` 8-element PZ partition additivity.
2. **Steady-State CA Closure vs Newman (1984):** Across $\alpha \in \{1.0, 2.0\}$, $S_{\max}/\sigma_0 \in \{0.15, 0.30\}$, and $R \in \{-1.0, 0.0, +0.1\}$, our active-set LCP reproduces Newman (1984) closed-form $S_{\mathrm{op}}/S_{\max}$ within `0.0042`–`0.0430` (mean `0.025`).
3. **Constraint-Loss Scale Check:** For Al 2024-T3 ($B = 0.09\text{ in}$, $\sigma_0 = 62\text{ ksi}$), $(\Delta K_{\mathrm{eff}})_T = 9.300\text{ ksi}\sqrt{\text{in}} = 10.22\text{ MPa}\sqrt{\text{m}}$ (matching Newman 1997 p. 3's `10.2 MPa√m`) and $2\rho_{\mathrm{Dug}}/B = 1.000000000000$ at $(\Delta K_{\mathrm{eff}})_{\mathrm{PS}} = 20.988\text{ ksi}\sqrt{\text{in}}$.

---

## Reproduction Instructions

Requires only Python 3.10+ (zero external dependencies):

```bash
git clone https://github.com/xallace/physics-commons-fcg-olul3.git fcg_ref
cd fcg_ref
git checkout 0039ea165bee49dab7e8fbe0264ad6b89dafd1fd

# 1. Verify pinned benchmark integrity & unit tests
python3 check.py --selftest
python3 -m unittest discover -s tests -v

# 2. Run official verifier on our frozen solver (~100 s)
python3 check.py /path/to/strip_yield_picc.py --json-out verdict_repro.json

# 3. Run independent continuum-mechanics validation checks
python3 /path/to/verify_physics.py
```

---

## Repository Contents

- [`strip_yield_picc.py`](strip_yield_picc.py): Frozen pure-stdlib Dugdale–Newman strip-yield PICC solver (`SHA-256: b73defa0e6bba2a339d981afbeab2abba0f3bfde8134b3ae3246fcd53cd6ce7d`).
- [`calibration_record.json`](calibration_record.json): Machine-readable audit of every fixed continuum-mechanics constant, primary citation, and CA-only calibration rule.
- [`verdict.json`](verdict.json): Exact unmodified JSON verdict produced by `check.py` at pinned commit `0039ea165bee49dab7e8fbe0264ad6b89dafd1fd`.
- [`check_output.txt`](check_output.txt): Exact verbatim stdout of `check.py --selftest`, `unittest`, and `check.py strip_yield_picc.py`.
- [`verify_physics.py`](verify_physics.py) & [`physics_validation.txt`](physics_validation.txt): Independent analytical & Newman (1984) validation tests and logged output.
- [`log.md`](log.md): Chronological engineering and verification log.
- [`trace/trajectory.jsonl`](trace/trajectory.jsonl): Redacted agent session trace for `PC-90017`.

---

## Primary Literature References (All Directly Verified)

1. Dugdale, D. S. (1960). "Yielding of steel sheets containing slits." *Journal of the Mechanics and Physics of Solids*, 8(2), 100–104. DOI: [10.1016/0022-5096(60)90013-2](https://doi.org/10.1016/0022-5096(60)90013-2)
2. Feddersen, C. E. (1966). Discussion in W. F. Brown, Jr. & J. E. Srawley, *Plane Strain Crack Toughness Testing of High Strength Metallic Materials*, ASTM STP 410, pp. 77–79. DOI: [10.1520/stp44663s](https://doi.org/10.1520/stp44663s)
3. Forman, R. G., Kearney, V. E., & Engle, R. M. (1967). "Numerical analysis of crack propagation in cyclic-loaded structures." *Journal of Basic Engineering*, 89(3), 459–463. DOI: [10.1115/1.3609637](https://doi.org/10.1115/1.3609637)
4. Schijve, J. (1967). "Significance of fatigue cracks in micro-range and macro-range." *Fatigue Crack Propagation*, ASTM STP 415, pp. 415–459. DOI: [10.1520/stp47238s](https://doi.org/10.1520/stp47238s)
5. Hudson, C. M. (1969). *Effect of Stress Ratio on Fatigue-Crack Growth in 7075-T6 and 2024-T3 Aluminum-Alloy Specimens*, NASA TN D-5390. NTRS: [19690025326](https://ntrs.nasa.gov/citations/19690025326)
6. Hartman, A., & Schijve, J. (1970). "The effects of environment and load frequency on the crack propagation law for macro fatigue crack growth in aluminium alloys." *Engineering Fracture Mechanics*, 1(4), 615–631. DOI: [10.1016/0013-7944(70)90003-2](https://doi.org/10.1016/0013-7944(70)90003-2)
7. Elber, W. (1971). "The significance of fatigue crack closure." *Damage Tolerance in Aircraft Structures*, ASTM STP 486, pp. 230–242. DOI: [10.1520/STP26680S](https://doi.org/10.1520/STP26680S)
8. Wheeler, O. E. (1972). "Spectrum loading and crack growth." *Journal of Basic Engineering*, 94(1), 181–186. DOI: [10.1115/1.3425362](https://doi.org/10.1115/1.3425362)
9. Johnson, W. S. (1980). *Multi-Parameter Yield Zone Model for Predicting Spectrum Crack Growth*, NASA TM-81890. NTRS: [19800025270](https://ntrs.nasa.gov/citations/19800025270)
10. Newman, J. C., Jr. (1981). "A crack-closure model for predicting fatigue crack growth under aircraft spectrum loading." *Methods and Models for Predicting Fatigue Crack Growth under Random Loading*, ASTM STP 748, pp. 53–84. DOI: [10.1520/STP28334S](https://doi.org/10.1520/STP28334S)
11. Newman, J. C., Jr. (1984). "A crack opening stress equation for fatigue crack growth." *International Journal of Fracture*, 24, R131–R135. DOI: [10.1007/BF00020751](https://doi.org/10.1007/BF00020751)
12. Newman, J. C., Jr. (1992a). *FASTRAN-II — A Fatigue Crack Growth Structural Analysis Program*, NASA TM-104159. NTRS: [19930000781](https://ntrs.nasa.gov/citations/19930000781)
13. Newman, J. C., Jr., Bigelow, C. A., & Shivakumar, K. N. (1993). "Three-dimensional elastic-plastic finite-element analyses of constraint variations in cracked bodies." *Engineering Fracture Mechanics*, 46(1), 1–13. DOI: [10.1016/0013-7944(93)90299-8](https://doi.org/10.1016/0013-7944(93)90299-8)
14. Brewer, W. D., Bird, R. K., & Wallace, T. A. (1996). *Titanium Alloys and Processing for High Speed Aircraft*, NASA Langley. NTRS: [20040110434](https://ntrs.nasa.gov/citations/20040110434)
15. Dawicke, D. S. (1997). *Overload and Underload Effects on the Fatigue Crack Growth Behavior of the 2024-T3 Aluminum Alloy*, NASA CR-201668. NTRS: [19970015461](https://ntrs.nasa.gov/citations/19970015461)
16. Newman, J. C., Jr. (1997). *Prediction of Crack Growth under Variable-Amplitude Loading in Thin-Sheet 2024-T3 Aluminum Alloys*, NASA Langley / Univ. of Sheffield. NTRS: [20040110410](https://ntrs.nasa.gov/citations/20040110410)
17. Newman, J. C., Jr. (1999). *Analyses of Fatigue Crack Growth and Closure Near Threshold Conditions for Large-Crack Behavior*, NASA/TM-1999-209133. NTRS: [19990041101](https://ntrs.nasa.gov/citations/19990041101)
18. Phillips, E. P. (1999). *The Influence of Periodic Overloads and Underloads on Fatigue Crack Growth in Ti-6Al-2Sn-2Zr-2Mo-2Cr Sheet at Room Temperature and 350 °F*, NASA/TM-1999-208995. NTRS: [19990025560](https://ntrs.nasa.gov/citations/19990025560)
19. Smith, S. W., & Piascik, R. S. (2001). *Fatigue Crack Growth in Ti-6Al-2Sn-2Zr-2Mo-2Cr Sheet*, NASA/TM-2001-210830. NTRS: [20010032404](https://ntrs.nasa.gov/citations/20010032404)
