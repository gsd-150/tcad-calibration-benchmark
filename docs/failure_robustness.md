# Fault Injection and Parameter Identifiability Protocol

A calibration run has 64 queries. A failed solver run, a missing drain-bias curve, or a sweep that stops early spends one of them. To compare how search methods handle these failures, every method encounters the same faults when it queries the same candidate.

[run_fault_benchmark.py](../run_fault_benchmark.py) runs the comparison. [fault_replay.py](../fault_replay.py) supplies the faulty returns and checks how the scorer handles them. A separate analysis looks for different parameter combinations that fit the same pair of reference curves. [Calibration and parameter diagnostics](../run_benchmark.py)

## 1. Deterministic 15% Fault Masks

Both scenarios mark exactly 614 of the 4,096 candidates, about 15%. Once chosen, those candidates stay fixed across methods, targets, and random seeds. The scenarios differ in where the failures occur.

| Scenario | Selection Rule | Purpose |
|---|---|---|
| Structured | Top 614 candidates ranked by $u_{\text{mobility}} + 0.6(1 - u_{\text{chi0}}) + 0.4\,u_{\text{bandtailwidth}}$ (ID ascending tie-break) | Tests whether modeling regional failure probability reduces invalid queries |
| Equal-rate random | Top 614 candidates sorted by SHA-256 of `fault-control-v1:{id:05d}` | Control condition with no parameter-space risk structure |

To assign fault types, sort the affected candidates by the SHA-256 hash of `fault-mode-v1:{id:05d}` and cycle through the three rows below. This gives 205 solver failures, 205 missing curves, and 204 truncated sweeps.

| Injected Fault | Simulated Return | Strict Scorer Expectation |
|---|---|---|
| Solver non-convergence | `status="solver_failed"`, empty curves | `budget_charge=1`, `loss=null`, rejected |
| Missing high-bias curve | `status="ok"`, only `0.1 V` curve returned | `invalid_curves`, `budget_charge=1`, rejected |
| Truncated gate sweep | `status="ok"`, `1.0 V` curve truncated to 24 of 32 points | `invalid_curves`, `budget_charge=1`, rejected |

## 2. Validator Contract & Mutation Checks

Two small changes to the validator show why completeness matters. Scoring just the curve that came back lets a missing-bias example pass with about 1% error. Extending the last current value beyond the end of a truncated sweep also produces an apparent error of about 1%. The strict scorer rejects both inputs. [Validator examples](../fault_replay.py)

A complete result can still miss the accuracy target. The test accepts 4.00% and rejects 4.0001%, with a floating-point allowance of `1e-12` in `e[c] <= tolerance + 1e-12`. [Recorded checks](../verification/fault_pilot_20261130/validator_checks.json)

## 3. Fault-Tolerant EI Strategies

All three methods use the same Matérn-5/2 scalar GP kernel and normalization. Each starts with 32 Sobol attempts out of a budget of 64. If fewer than eight starting observations are valid, the search draws more Sobol samples. The methods differ in what they learn from a failed query.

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
