# Fault Injection and Parameter Identifiability Protocol

**Study Period:** Nov 2026 (`tcad-calibration-benchmark`)

Each calibration run is allocated 64 queries, and every solver failure, missing drain-bias curve, or truncated sweep consumes one query from that budget. Deterministic fault masks ensure that all optimization strategies encounter identical failure returns whenever they query the same candidate.

Fault-injected comparisons execute via [run_fault_benchmark.py](../run_fault_benchmark.py), while [fault_replay.py](../fault_replay.py) supplies simulated fault payloads and validator boundary checks. Offline parameter-identifiability diagnostics are computed in [run_benchmark.py](../run_benchmark.py).

## 1. Deterministic 15% Fault Masks

Both fault scenarios mark exactly 614 of the 4,096 pool candidates (approximately 15%), held constant across methods, targets, and seeds. The two scenarios differ only in whether failures cluster in parameter space or distribute uniformly.

| Scenario | Selection Rule | Purpose |
|---|---|---|
| Structured | Top 614 candidates ranked by $u_{\text{mobility}} + 0.6(1 - u_{\text{chi0}}) + 0.4\,u_{\text{bandtailwidth}}$ (ID ascending tie-break) | Tests whether modeling regional failure probability reduces invalid queries |
| Equal-rate random | Top 614 candidates sorted by SHA-256 of `fault-control-v1:{id:05d}` | Control condition with no parameter-space risk structure |

Failure modes are assigned by sorting the 614 flagged candidates by the SHA-256 digest of `fault-mode-v1:{id:05d}` and cycling through the three failure types below, yielding 205 solver failures, 205 missing curves, and 204 truncated sweeps.

| Injected Fault | Simulated Return | Strict Scorer Expectation |
|---|---|---|
| Solver non-convergence | `status="solver_failed"`, empty curves | `budget_charge=1`, `loss=null`, rejected |
| Missing high-bias curve | `status="ok"`, only `0.1 V` curve returned | `invalid_curves`, `budget_charge=1`, rejected |
| Truncated gate sweep | `status="ok"`, `1.0 V` curve truncated to 24 of 32 points | `invalid_curves`, `budget_charge=1`, rejected |

## 2. Validator Contract and Mutation Checks

Two weakened validator mutants in [fault_replay.py](../fault_replay.py) confirm why completeness checks are load-bearing: scoring only the returned bias curve admits a missing-bias payload at approximately 1% apparent error, and constant-extrapolating a truncated sweep likewise admits an incomplete curve at approximately 1% error. The strict scorer rejects both inputs.

Completeness alone does not guarantee acceptance. Boundary checks in [validator_checks.json](../verification/fault_pilot_20261130/validator_checks.json) verify that the threshold rule `e[c] <= tolerance + 1e-12` accepts 4.00% error while rejecting 4.0001%.

## 3. Fault-Tolerant Acquisition Strategies

All three strategies share the same Matérn-5/2 scalar GP kernel, normalization, and 32-query Sobol initial design out of 64 total evaluations; if fewer than 8 initial queries return valid curves, additional Sobol queries are drawn until 8 valid observations exist. The strategies differ solely in how invalid evaluations enter surrogate modeling and acquisition scoring.

| Strategy | Valid Observations | Invalid Observations |
|---|---|---|
| Fixed-Penalty GP+EI | True $J$ in GP | Assigned constant penalty $\max(\text{initial valid } J) + \max(0.01, \text{IQR})$ |
| Valid-Only GP+EI | True $J$ in GP | Excluded from GP training; recorded in budget and tried set |
| Feasibility-Weighted EI | True $J$ in GP | All binary validity labels train L2 logistic regression ($0.5\|w\|^2$ penalty, analytic gradient solved to $\|\nabla\|_\infty \le 10^{-8}$); acquires by $\text{EI}(u) \cdot P(\text{valid} \mid u)$ |

Whenever only one validity class has been observed, the feasibility probability falls back to Laplace smoothing `(n_valid + 1) / (n_seen + 2)`.

## 4. Parameter Identifiability Diagnostics

Because close curve agreement does not guarantee unique parameter recovery, offline diagnostics in `run_benchmark.py` report three summaries:

1. **Accepted parameter envelopes:** raw and normalized minimum-to-maximum spans across all pool candidates satisfying $J \le 0.04$, plus candidates within `near_best_tolerance = 0.02` of pool best.
2. **Non-identifiable curve pairs:** pairs of accepted candidates ($J \le 0.04$) whose worst pairwise normalized curve distance is at most 2% while differing by at least 0.3 on one or more normalized parameter coordinates, with all 8 coordinate deltas exported.
3. **Target-level aggregation:** 3 random seeds are reduced by per-target median prior to cross-target summaries, while paired comparisons align identical `(target, seed, mask)` tuples.
