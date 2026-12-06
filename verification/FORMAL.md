# Formal Benchmark Results (8-Parameter TCAD Calibration)

**Study Period:** Nov 2026 (archived runs in `verification/formal_20261130/`, finalized `2026-11-30`)

Each optimization run received 64 queries to fit an eight-parameter transistor model across two reference transfer curves. Under clean evaluations, the multi-output Curve GP met the 4% acceptance threshold in 16 of 60 runs, compared with 12 for the scalar GP and 10 for Sobol sampling.

Under spatially clustered faults, weighting acquisition by estimated validity saved 129 invalid queries across 60 runs relative to valid-only EI, yet reduced accepted runs from 13 to 8. The sections below summarize all 540 formal runs and 34,560 candidate evaluations.

## Experimental Setup

- **Pool and targets:** 4,096 precomputed candidates and 20 independent test targets (`TEST_25000`–`TEST_25999`) from the pinned Bennett 8D dataset at commit `908a185c6dca960c1c7be411957a174d902a2193` (SHA-256 `5fb0621f...cac1269`).
- **Budget and pairing:** 3 seeds (`11`, `23`, `37`) per target; all methods within a scenario share identical first 32 Sobol queries and stop at 64 total evaluations, with invalid returns charged against the budget.
- **Aggregation:** continuous metrics take the per-target median across the 3 seeds before computing the cross-target median over 20 targets; paired differences align identical `(target, seed, scenario)` tuples.
- **Configuration files:** run settings are recorded in [clean/run_inputs.json](formal_20261130/clean/run_inputs.json) and [fault/run_inputs.json](formal_20261130/fault/run_inputs.json). The full fault-injection specification appears in [docs/failure_robustness.md](../docs/failure_robustness.md).

![Formal convergence trajectories and paired fault-weighting shifts](formal_20261130/formal_overview.png)

## 1. Clean-Curve Calibration

Candidates are scored by worst-bias error $J = \max_c e[c]$ across $V_{DS} = 0.1\text{ V}$ and $1.0\text{ V}$ with acceptance at $J \le 4\%$. Across the 32 shared starting queries, initial median best error was `15.884%`. Exhaustive pool search confirms that `14 / 20` targets (`42 / 60` runs) contain at least one candidate meeting $J \le 4\%$.

| Method | Median Best $J$ @48 | Median Best $J$ @64 | Median Gap to Pool Best | Accepted (All Runs) | Accepted (Reachable) |
|---|---:|---:|---:|---:|---:|
| Sobol | `10.829%` | `8.281%` | `5.844 pp` | `10 / 60` | `10 / 42` |
| Scalar GP + EI | `13.400%` | `10.470%` | `6.818 pp` | `12 / 60` | `12 / 42` |
| Curve GP + EI | `8.514%` | `8.405%` | `4.376 pp` | `16 / 60` | `16 / 42` |

At query 64, Curve GP outperformed Scalar GP on 12 targets, tied on 3, and trailed on 5, with median paired shifts of −0.735 percentage points against Scalar GP and −1.629 percentage points against Sobol (see [clean/summary.json](formal_20261130/clean/summary.json)).

Across all 60 Curve GP runs, two principal components explained at least 99.11% of starting-curve variance. Preserving top-end candidate ranking across all 4,096 pool entries proved harder: reconstructed and true curves shared a median of 11 candidates in their top 20, and 7 runs had zero overlap, including target `25847` with seed `11` despite 99.42% explained variance (see [clean/diagnostics.json](formal_20261130/clean/diagnostics.json)).

## 2. Fault-Injected Calibration and Validator Checks

Both structured and equal-rate random masks corrupt 614 of 4,096 candidates (approximately 15%) across `solver_failed`, missing high-bias curve, and truncated high-bias sweep modes (defined in [fault/fault_mask.json](formal_20261130/fault/fault_mask.json)). Under structured faults, reachable targets fall from 14 to 13 because both acceptable candidates for target `25978` are masked, raising its valid pool best from `2.869%` to `7.272%`.

| Scenario | Method | Median Best $J$ @64 | Median Invalid | Total Invalid | Accepted (All) | Accepted (Reachable) |
|---|---|---:|---:|---:|---:|---:|
| Structured | Fixed-Penalty EI | `9.965%` | `4` | `274` | `9 / 60` | `9 / 39` |
| Structured | Valid-Only EI | `9.380%` | `6` | `487` | `13 / 60` | `13 / 39` |
| Structured | Feasibility-Weighted EI | `9.380%` | `5` | `358` | `8 / 60` | `8 / 39` |
| Random | Fixed-Penalty EI | `9.923%` | `8.5` | `546` | `13 / 60` | `13 / 42` |
| Random | Valid-Only EI | `9.256%` | `9` | `561` | `12 / 60` | `12 / 42` |
| Random | Feasibility-Weighted EI | `8.810%` | `8` | `561` | `12 / 60` | `12 / 42` |

Under structured faults, feasibility weighting saved 1 invalid query per run at the median and 129 in total, while the median paired change in final error was zero. Five runs accepted under valid-only EI missed the threshold under feasibility weighting, with zero reversals in the opposite direction. Under random faults, both strategies incurred 561 invalid queries and succeeded on the same 12 of 60 runs (see [fault/summary.json](formal_20261130/fault/summary.json)).

Target `25260` with seed `23` illustrates the re-ranking mechanism in [fault/iterations.csv](formal_20261130/fault/iterations.csv). Both strategies selected identical trajectories through query 33; at query 34, valid-only EI chose candidate `16418`, whereas feasibility weighting preferred `21935` due to its higher estimated validity probability (92.5% versus 90.5%). Both candidates returned valid curves, yet the valid-only search reached 3.446% error at query 48 while the weighted search finished at 8.577%.

Validator checks recorded in [fault/validator_checks.json](formal_20261130/fault/validator_checks.json) verify that the strict scorer rejects all three injected fault modes and charges one budget unit each, whereas weakened mutants scoring available curves or constant-extrapolating truncated sweeps accept defective inputs at approximately 1% error. Across the clean pool, 21 target–candidate pairs across 9 targets satisfy mean-bias error while violating worst-bias acceptance, exemplified by target `25257` and candidate `5025` (`3.967%` and `4.014%`, mean `3.991%`).

## 3. Parameter Identifiability Diagnostics

Auditing the clean pool for accepted candidate pairs ($J \le 4\%$) with pairwise maximum curve distance at most 2% and at least 0.3 separation on one normalized parameter coordinate reveals non-identifiable pairs for 8 of 20 targets (see [clean/diagnostics.json](formal_20261130/clean/diagnostics.json)).

On target `25249`, candidates `2717` and `17715` attain `2.006%` and `2.185%` error with `1.735%` pairwise curve distance, while `DonorEsig` shifts from `0.199 eV` to `0.023 eV` (normalized delta `0.979`) and `DonorEmid` shifts by `0.665` normalized.

![Accepted parameter pair for target 25249](formal_20261130/accepted_parameter_pair.png)

Barrier-height recovery evaluated the best Curve GP fit per target, including runs above the 4% threshold. Median barrier error reached 201.2 meV on the 5 low-barrier targets (`abs(chi0 - 5.01 eV) <= 35 meV`) compared with 55.2 meV on the remaining 15 targets, though the low-barrier median rests on only five targets.

## 4. Verification Summary

Independent recomputation directly from `data/bennett_8d.npz` verified all 540 runs, 34,560 attempt statuses and budget charges, 60 shared initial designs, pool-best sets, and accepted pairs in [formal_20261130/verification.json](formal_20261130/verification.json). Regularized L2 logistic regression in the feasibility model uses analytic gradients converged to $\|\nabla\|_\infty \le 10^{-8}$.
