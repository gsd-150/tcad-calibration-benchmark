# Fault Injection and Parameter Identifiability Protocol

A calibration run has 64 queries. A failed solver run, a missing drain-bias curve, or a sweep that stops early spends one of them. To compare how search methods handle these failures, every method encounters the same faults when it queries the same candidate.

[run_fault_benchmark.py](../run_fault_benchmark.py) runs the comparison. [fault_replay.py](../fault_replay.py) supplies the faulty returns and checks how the scorer handles them. A separate analysis looks for different parameter combinations that fit the same pair of reference curves. [Calibration and parameter diagnostics](../run_benchmark.py)

## 1. Deterministic 15% Fault Masks

Both fault scenarios corrupt exactly `614 / 4,096` (~15%) pool candidates with fixed, precomputed masks shared across methods, targets, and seeds:

| Scenario | Selection Rule | Purpose |
|---|---|---|
| Structured | Top 614 candidates ranked by $u_{\text{mobility}} + 0.6(1 - u_{\text{chi0}}) + 0.4\,u_{\text{bandtailwidth}}$ (ID ascending tie-break) | Tests whether modeling regional failure probability reduces invalid queries |
| Equal-rate random | Top 614 candidates sorted by SHA-256 of `fault-control-v1:{id:05d}` | Control condition with no parameter-space risk structure |

Failure modes are assigned round-robin in ascending order of SHA-256(`fault-mode-v1:{id:05d}`) across three types (`205`, `205`, `204` candidates):

| Injected Fault | Simulated Return | Strict Scorer Expectation |
|---|---|---|
| Solver non-convergence | `status="solver_failed"`, empty curves | `budget_charge=1`, `loss=null`, rejected |
| Missing high-bias curve | `status="ok"`, only `0.1 V` curve returned | `invalid_curves`, `budget_charge=1`, rejected |
| Truncated gate sweep | `status="ok"`, `1.0 V` curve truncated to 24 of 32 points | `invalid_curves`, `budget_charge=1`, rejected |

## 2. Validator Contract & Mutation Checks

Before running optimization, [validator_examples()](../fault_replay.py) tests the strict scorer against two weakened validator mutants on identical defective payloads:
1. Scoring only whichever curve is present (accepts the missing-bias example at ~1% error).
2. Allowing constant endpoint extrapolation beyond the returned gate grid (accepts the truncated sweep at ~1% error).

Acceptance applies a `1e-12` floating-point margin (`e[c] <= tolerance + 1e-12`): exact `4.00%` passes, while `4.0001%` scores as valid but fails acceptance ([verification/fault_pilot_20261130/validator_checks.json](../verification/fault_pilot_20261130/validator_checks.json)).

## 3. Fault-Tolerant EI Strategies

All three strategies share the same Matérn-5/2 scalar GP kernel, normalization, 64-query budget, and first 32 Sobol attempts (with additional Sobol draws if fewer than 8 valid observations exist initially):

| Strategy | Valid Observations | Invalid Observations |
|---|---|---|
| Fixed-Penalty GP+EI | True $J$ in GP | Assigned constant penalty $\max(\text{initial valid } J) + \max(0.01, \text{IQR})$ |
| Valid-Only GP+EI | True $J$ in GP | Excluded from GP training; recorded in budget and tried set |
| Feasibility-Weighted EI | True $J$ in GP | All binary validity labels train L2 logistic regression ($0.5\|w\|^2$ penalty, analytic gradient solved to $\|\nabla\|_\infty \le 10^{-8}$); acquires by $\text{EI}(u) \cdot P(\text{valid} \mid u)$ |

When only one validity class has been observed, the feasibility probability falls back to Laplace smoothing `(n_valid + 1) / (n_seen + 2)`.

## 4. Parameter Identifiability Diagnostics

Because curve-level agreement does not imply unique parameter recovery, offline diagnostics (`run_benchmark.py`) automatically report:
1. **Accepted parameter envelopes**: raw and normalized min/max spans across all pool candidates satisfying $J \le 0.04$ (and within `near_best_tolerance = 0.02` of pool best).
2. **Non-identifiable curve pairs**: pairs of accepted pool candidates ($J \le 0.04$) whose worst pairwise normalized curve distance is $\le 2\%$ while differing by $\ge 0.3$ on at least one normalized parameter coordinate, exporting all 8 coordinate differences.
3. **Target-level aggregation**: 3 seeds are reduced via median per target before cross-target summaries; paired comparisons match identical `(target, seed, mask)`.
