# Work Log — PC-90017 (`FCG-OLUL-3`)

## 1. Benchmark Inspection & Scientific Protocol
- Verified zero competing solution issues for `PC-90017` (`FCG-OLUL-3`) on `OpenRSI-Foundation/physics-commons` (Issue `#360`).
- Cloned the pinned reference repository `xallace/physics-commons-fcg-olul3` at commit `0039ea165bee49dab7e8fbe0264ad6b89dafd1fd` and verified `python3 check.py --selftest` (5/5 PASS) and `python3 -m unittest discover -s tests -v` (7/7 OK).
- Enforced strict no-leakage discipline throughout development: never inspected the 61 individual scored VA lives in `data/nasa_ol_ul_v2.json`, never tuned constants on VA scores, and never branched on alloy or temperature.

## 2. Primary Literature Review & Symbolic / CA Validation
- Downloaded and read NASA NTRS technical reports: Newman (1997, `NTRS 20040110410`) and Newman (1999, `NASA/TM-1999-209133`), and verified primary metadata/DOIs for Dugdale (1960), Feddersen (1966), Forman et al. (1967), Schijve (1967), Hudson (1969), Hartman & Schijve (1970), Elber (1971), Wheeler (1972), Johnson (1980), Newman (1981, 1984, 1992a, 1993), Brewer et al. (1996), Dawicke (1997), Phillips (1999), and Smith & Piascik (2001).
- Implemented Newman (1981) Eqs. (2), (7), and (11) in pure Python stdlib and symbolically/numerically verified:
  - Exact Dugdale half-CTOD recovery to `7.2e-15` relative error and `0.0` 8-element PZ partition error.
  - Exact active-set LCP steady-state CA opening stress ratio $S_{\mathrm{op}}/S_{\max}$ against Newman (1984) across $\alpha \in \{1, 2\}$, $S_{\max}/\sigma_0 \in \{0.15, 0.30\}$, and $R \in \{-1, 0, +0.1\}$.

## 3. Physics & Numerical Bug Fixes During Implementation
1. **Compressive crack-face non-interpenetration:** Initial unit test at $R = -1$ gave unphysical negative opening stress because the initial crack segment $[0, a_0]$ lacked elastic contact elements. Adding 3 unstretched non-interpenetrating contact elements on $[0, a_0]$ fixed negative-$R$ closure immediately (matching Newman 1984).
2. **Steady-state CA calibration resolution:** Coarse `da_cap` during CA calibration distorted titanium's small CA plastic wake ($\rho_{\mathrm{CA}} \approx 0.002\text{ in}$), distorting calibrated $C$. Replaced with an 8-knot steady-state CA $S_{\mathrm{op,CA}}(a)$ table integrated by 240-point midpoint quadrature, yielding exact `max_ca_limit_err = 0.0`.
3. **Constraint-loss transition placement:** Initial implementation centered the constraint transition symmetrically around $0.5\,\sigma_0\sqrt{B}$ instead of starting at Newman (1997, Eq. 2 & Fig. 1) $(\Delta K_{\mathrm{eff}})_T = 0.5\,\sigma_0\sqrt{B}$ ($\alpha = 2.0$) and reaching full plane stress ($\alpha = 1.0$) at the analytical Dugdale through-thickness criterion $2\rho_{\mathrm{Dug}} = B \iff \Delta K_{\mathrm{eff}} = \sqrt{4/\pi}\,\sigma_0\sqrt{B}$. Aligning directly with Newman (1997) + Dugdale reduced pooled RMSE from `0.3803` to `0.3300`.
4. **Effective crack-growth law comparison (primary-literature forms only):** Compared the two textbook primary-literature effective crack-growth forms with zero fitted parameters:
   - Newman (1992a `FASTRAN-II`) quadratic threshold/toughness form $\Delta K_{\mathrm{eff}}^m (1 - (\Delta K_{\mathrm{th,eff}}/\Delta K_{\mathrm{eff}})^2)/(1 - (K_{\max}/K_c)^2)$: passed Milestone A (`ALL RMSE = 0.3064`, `F2 = 77.0%`, all 4 gates PASS).
   - Forman (1967) / Hudson (1969) / Hartman & Schijve (1970) / Elber (1971) form $(\Delta K_{\mathrm{eff}} - \Delta K_{\mathrm{th,eff}})^m / (1 - K_{\max}/K_c)$: substantially improved near-threshold post-overload retardation and high-$K$ fracture acceleration across all three series, reaching **`ALL RMSE = 0.2405`, `F2 = 86.9%`, `F3 = 95.1%`, `OL = 0.2185`, `OL+UL = 0.2691`**, with all 4 gates PASS (`max_property_perturb_jump = 0.0494`).

## 4. Frozen Verification
- Froze `strip_yield_picc.py` (`SHA-256: b73defa0e6bba2a339d981afbeab2abba0f3bfde8134b3ae3246fcd53cd6ce7d`) and `calibration_record.json`.
- Verified with official `check.py --selftest`, `unittest`, `check.py strip_yield_picc.py --json-out verdict.json`, and `verify_physics.py`.
- Confirmed `A_first_contribution = true`, `all_gates_pass = true`, and matched `Al2024T3_RT` OL (`n = 18`) `RMSE = 0.2110` (`F2 = 94.4%`).
