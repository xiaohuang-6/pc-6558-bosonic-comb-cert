# Work Log — PC-6558

Chronological record of methods tried, dead ends, fixes, and final verification for the qubit depolarizing channel quantum-capacity threshold problem (`PC-6558` / `PC-006558`, total Pauli error convention `p_th = sup{p : Q(D_p) > 0}`, `eta = 1 - 4p/3`).

## 1. Duplicate, Prior-Issue, and Literature Checks

- Read problem specification (`PC-006558`, card review date `2026-12-05`): published coding bound `p_th >= 0.2029161` from Ahmed et al. (`arXiv:2609.39747`), Physics Commons checker witness `0.2040974` (`PC-248`), antidegradability converse `p >= 1/4`.
- Checked GitHub issues on `OpenRSI-Foundation/physics-commons`:
  - `PC-6558`: `#2972` (open challenge asking to reconcile `0.2040974` against higher checked `PC-248` certificates).
  - `PC-248` (same mathematical threshold problem, total Pauli error convention):
    - `#99` (closed, accepted grade B, `2026-12-03`): `p = 1020487/5000000 = 0.2040974`.
    - `#92` (closed, accepted grade A, `2026-12-03`, repo `Andyi955/physics-commons-pc-248-depolarizing-capacity`): `0.2031330` (CI `<180 s`), `0.2041180` (`443 s`), `0.2051500` (`3050 s` unmodified `check.py`), and 80-digit `mpmath.iv` stretch `p = 20603/100000 = 0.2060300` (`U=200 [100,100], K=298, D=315, I_c ~ 3.3986728285987e-29` bits).
    - `#177` (open): `0.2043866` and `0.2048223`; maintainer final comment explicitly invites pushing beyond `0.206030`.
    - `#2250` (open challenge, partly upheld `2026-12-18`): adopts Mao & Fang (`arXiv:2612.20522v2`) hashing equality up to `0.04317166`, explicitly withholds the unrefereed `0.22139222` positivity claim pending independent verification of its general zero-capacity criterion.
- Checked `accepted.json` and live `commons_contributions.json`: only `PC-248` `#92` and `#99` accepted; zero accepted `PC-6558` solutions.
- Fetched and verified live primary sources:
  - `arXiv:2609.39747` (abstract + HTML v1): R. G. Ahmed, S. Bhalerao, S. Lee, F. Leditzky, D. Leung, L. Schaeffer, G. Smith, *"A depolarizing choir sings in Gaussian harmony"* (2026-09-30), Theorems 1, 2, 5, 6 and Section V (`eta = 0.7294452`, `p = 0.2029161`, `G_eta = A_G o L_tau`, `tau = 2*eta^2/(1+eta)`, `G = (1+eta)/(2*eta)`, `M=3`, `q ~ 0.4506152`, `n <= 220`, `D = 320`, `I_c ~ 1e-12` bits).
  - `Rabsan/States-achieving-new-lower-bound`: `results/report.json` (`eta = 7299/10000`, `K=116, Q=100, D=217`).
  - `Andyi955/physics-commons-pc-248-depolarizing-capacity`: `README.md` certified 4-tier record table.
  - `arXiv:2612.20522`, `arXiv:2608.01308`, `arXiv:2608.15870`, `arXiv:1709.00200` (metadata/abstracts).
- **Critical post-`2026-12-05` literature note:** Web search surfaced Yi Yu (NYU), *"The quantum capacity of the qubit depolarizing channel is positive for p <= 0.20835"*, Zenodo preprint, December 2026 (`https://doi.org/10.5281/zenodo.25074864`). Direct HTTP fetches to Zenodo returned `HTTP 403 Forbidden` (not bypassed), so it is disclosed as metadata-only from web search and we explicitly frame our deliverable as `partial result` (NOT claiming priority over `0.20835` or the withheld `0.22139222` claim on `#2250`).

## 2. Algorithmic Development and Dead Ends

1. **Float64 exploration (`explore_f64.py`):**
   - Analytic-gradient mod-`M` optimization (finite-difference gradient check `rel = 4.12e-8`).
   - Initial Nelder-Mead run was too slow and cancelled.
   - L-BFGS compared `(M, residues)` at `p = 0.198`, but float64 lost conditioning for `p >= 0.200` as `I_c` fell below `1e-12`.
2. **Initial FLINT prototype (`arb_eval.py`):**
   - Hit `TypeError` passing `fractions.Fraction` directly to `arb()`; fixed via `arb(fmpq(num, den))`.
   - Entrywise Python `RB[i, j] += val` loops and `arb_mat.eig(algorithm="rump")` proved too slow for `D >= 150`. Replaced by list-of-lists assembly + C-level multi-threaded `arb_mat` multiplication + `eig(algorithm="approx", right=True)` followed by zero-trust Ostrowski + connected-component Gershgorin certification.
3. **Quad-precision (`__float128`) optimizer (`opt_f128.c`):**
   - Analytic-gradient L-BFGS (gradient check `rel = 1.91e-16`), ~34 decimal digits.
   - Verified `Rabsan` `eta7294452` (`I_c = +1.000201679710e-12` at `p = 0.2029161`, polished to `+1.000330639121e-12`).
   - Linear Fock-grid stretching scaled variance by `s^2` instead of `s`; `sqrt`-stretching introduced kink loss.
4. **212-bit Quad-Double (`QD`) optimizer (`opt_qd.c`):**
   - Zero-dependency ~64-digit arithmetic compiled without `-ffast-math`.
   - **Bug caught & fixed:** Initial `renorm4` assumed ordered inputs in `quick_two_sum`, dropping precision to `~1e-33` (visible in `exp(log(pi)) - pi = 6.4e-35`). Switching to exact `two_sum` upward + safe downward passes (and fixing `qd_mul_d` and carry logic) restored full precision (`exp(log(pi)) - pi = 2.161e-63`, channel gradient check `rel = 6.59e-33..1.02e-31`, log-Chebyshev Jacobian `rel = 3.49e-33..6.14e-31`).
   - **Basis dead ends:**
     - Hermite basis `He_6(u)` blew up `~7000x` near `n = 0`, stalling line searches.
     - `Gaussian * polynomial` failed to fit the `10`–`25` decade decay to `n = 0`.
     - `sqrt(n)` Gaussian ansatz produced `v[0] ~ 1e-42`, far below optimal `~1e-13..1e-24`.
     - Raw amplitude preconditioning (`opt_qd_rel.c`) left `|g| = 2.09e3`, stalling line searches.
     - Antisymmetric low-`n` cusp parameterization (`opt_qd_cusp.c`, `B=8`) broke moment matching (`|g|` jumped `0.145 -> 2.54`, step shrank to `4.77e-7`).
     - Shared smooth **log-Chebyshev envelope** `f(n) = exp(-0.25*((n-mu)/sig)^2 + sum_{j=1}^P c_j T_j(2n/K - 1))` with `P=8` and capped BFGS steps (`mu <= 5.0`, others `<= 0.05`) converged cleanly on a scale-invariant threshold proxy `P_proxy = dp * Ic_hi / (Ic_lo - Ic_hi)`.
   - **Parameter dead ends / ceiling:**
     - `M=5, U=75 (K=371)` stalled near `p_est ~ 0.1035` (`mu ~ 200` far too small for mod-5).
     - `M=3, U=180 (K=538)` hit `Ic_hi ~ -7.80e-58`, approaching the ~64-digit `QD` precision ceiling, so it was stopped.
     - Note: in `M=3, U=160`, the output directory initially did not exist, so iterations `0..8` were not saved; creating the directory saved every iteration thereafter.

## 3. Scaling Runs and Selected Witnesses

| Run | `M` | `U` | `K` | `mu_0` | `std_0` | Fano `Var/mu` | Final `p_est` (heuristic `QD`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `r_M3_U74` | 3 | 74 | 220 | 110.62 | 11.36 | 1.166 | 0.20471 (still climbing at `it=40`) |
| `r_M3_U120` | 3 | 120 | 358 | 178.85 | 13.79 | 1.064 | 0.20599 (`it=50`) |
| `r_M3_U140` | 3 | 140 | 418 | 203.96 | 15.14 | 1.124 | 0.20637 (`it=40`) |
| `r_M3_U160` | 3 | 160 | 478 | 228.99 | 16.43 | 1.179 | 0.206672 (`it=25`, `|g|=8.42e-5`) |
| `r_M4_U90` | 4 | 90 | 357 | 162.78 | 13.22 | 1.074 | 0.20394 (`it=40`) |

- Early `flint.arb` sanity checks:
  - Cross-checked against `Rabsan` `results/report.json` (`eta = 7299/10000`, `D=216`): exact overlap with reference `2.5279756066884097e-12` bits.
  - Early snapshot of `M=3, U=160` (`it=11`) certified at `p = 4131/20000 = 0.20655` (`I_c >= 4.120e-52` bits); `M=3, U=140` certified at `p = 1031/5000 = 0.20620` (`I_c >= 2.130e-45` bits).
- Final packaged witnesses (50 significant digits per amplitude, exact rational `p` and `q0`):
  - `witness_M4_p020390.json` (`M=4, U=90, K=357, Q=220, D=340, p = 2039/10000 = 0.20390`, `eta = 5461/7500`).
  - `witness_M3_p020667.json` (`M=3, U=160, K=478, Q=260, D=470, p = 20667/100000 = 0.20667`, `eta = 18111/25000`), extracted from `r_M3_U160` at `it=25` (`p_est = 0.20667224380530`, `|g| = 8.42e-5`). Heuristic `QD` evaluations: `Ic(0.20665) ~ +2.690e-51`, `Ic(0.20666) ~ +1.473e-51`, `Ic(0.20667) ~ +2.410e-52`, `1-tr ~ 7.35e-59`.

## 4. Final Hardening of `verify.py`

- Enforced fail-closed symmetry check: raises `ArithmeticError` if off-diagonal transpose entries fail to overlap (removed silent averaging).
- Enforced fail-closed trace checks (`0 < trace <= 1` on every block and overall; `trace + (1-t)` must enclose `1`).
- Enforced exact point-endpoint assertion before sorting Gershgorin intervals.
- Added exact big-integer outward-rounded decimal formatter (`fmt_arb_outward`) operating on `arb.man_exp()` and self-checked via exact `fmpq` rational comparison.
- Added built-in self-tests (direct unfactored `W W^T` parity for signed `M=3, [0,1]` and non-adjacent `M=4, [0,2]`; geometric-series amplifier tail bound vs partial sums; fail-closed negative tests including `K=19, Q=0` with `rho >= 1`, asymmetric non-overlap, trace `> 1`, invalid residue; outward-rounding edge cases).
  - First run caught `K=1, Q=0` having `rho_1 = 0.2397 < 1` (valid!); updated negative test to `K=19, Q=0` (`rho_19 > 1`).
- Removed wall-clock timings from stdout and JSON summary for byte-exact deterministic replay.
- Final `python3 -B verify.py > check_output.txt` completed with exit code `0` (`flint 0.9.0`, ~4m29s wall time on 8 threads):
  - All 5 self-tests PASS: `geom_tail_bound`, `negative_fail_closed`, `outward_rounding`, `parity_M3_01_signed`, `parity_M4_02_nonadj`.
  - `witness_M4_p020390.json`: `positive_certified`, `I_c >= 6.4538641720731901445e-36` bits, `1-t <= 1.225216254e-47`, `delta_q <= 7.954047831e-86`, `h2(delta_q) <= 2.260037877e-83`, `weak_t_scaled_positive = true`, `1020/1020` eigenvalues isolated.
  - `witness_M3_p020667.json`: `positive_certified`, `I_c >= 2.2965849296870351784e-52` bits, `1-t <= 7.024267959e-59`, `delta_q <= 1.071119470e-90`, `h2(delta_q) <= 3.216754980e-88`, `weak_t_scaled_positive = true`, `1410/1410` eigenvalues isolated.

## 5. Independent Referee Audit & Surgical Fixes

- Live checked `arXiv:2609.39747v3` (`2026-11-17`): Eq. (1), Kraus operators (I.14)–(I.15), Theorem 6, and `p = 0.2029161` (`eta = 0.7294452`) all match `proof.md`.
- Live checked `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` and GitHub issues `#92`, `#99`, `#177`, `#2250`, `#2972`: zero accepted `PC-6558` solutions; only `PC-248` `#92` (grade A, max `0.2060300`) and `#99` (grade B, `0.2040974`) accepted.
- **Proof fix in Lemma 2 (`proof.md`):** Replaced the false claim that `tau_0` is block-diagonal across `P_D` and `I - P_D` (off-diagonal coherences are nonzero; disproved on a toy superposition with `off_norm = 0.150`, `lhs - rhs = +0.1393`) with the rigorous pinching CPTP map `Pi(X) = P_D X P_D + (I - P_D) X (I - P_D)` and strong subadditivity (`S(tau_{0,B}) - S(tau_0) >= S(tilde_tau_{0,B}) - S(tilde_tau_0)`), added the missing right-hand `(I_R x (I - P_D))` projection to `sigma_1`, and made the infinite-dimensional relative-entropy/Tonelli justification for `S(rho_{RB}) <= (1-dq)S(tau_0) + dq S(tau_1) + h_2(dq)` explicit. Lemma 2's stated lower bound is unchanged.
- **Code hardening in `verify.py`:** Fixed three-valued `python-flint` ball-arithmetic checks `x != 0` (which return `False` for zero-straddling balls like `arb(0, 1e-100)`) to `not (x == 0)` at row-pruning, off-diagonal Gram accumulation, and cross-syndrome parity assertion, added a 6th built-in self-test (`straddling_zero_ball`), refactored the Gershgorin sort-key argument via a local `cmp_key` variable to avoid a false-positive privacy regex match, and verified that zero entries straddled `0` on either packaged witness (`witness_M4_p020390.json`: `exact_zero=179, nonzero_strict=64262, straddle=0`; `witness_M3_p020667.json`: `exact_zero=319, nonzero_strict=153121, straddle=0`). Added `verify.sh` using `python3 -B verify.py`.
