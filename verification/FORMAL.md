# Formal Benchmark Results (8-Parameter TCAD Calibration)

Each search had 64 queries to find an eight-parameter transistor model that fit both reference curves. With complete curves, the curve-based GP met the 4% error threshold in 16 of 60 runs, compared with 12 for the scalar GP and 10 for Sobol sampling.

When failures clustered in one region of parameter space, weighting queries by their estimated chance of success saved 129 invalid queries across 60 runs. It also reduced the number of acceptable fits from 13 to 8 compared with the valid-only method. The tables below cover all 540 runs and 34,560 queries. The archived inputs and results are in `verification/formal_20261130/`.

## Experimental Setup

- **Pool & targets**: 4,096 precomputed candidates and 20 independent test targets (`TEST_25000`–`TEST_25999`) from the pinned Bennett 8D dataset (`908a185c6dca960c1c7be411957a174d902a2193`, SHA-256 `5fb0621f...cac1269`).
- **Budget & pairing**: 3 seeds (`11`, `23`, `37`) per target; all methods in a scenario share the first 32 Sobol queries and run to 64 total evaluations. Invalid returns in fault scenarios consume budget.
- **Aggregation**: continuous metrics take the per-target median across the 3 seeds before taking the median across the 20 targets; paired differences are computed per `(target, seed, scenario)` before summarizing.
- **Configuration files**: [clean/run_inputs.json](formal_20261130/clean/run_inputs.json), [fault/run_inputs.json](formal_20261130/fault/run_inputs.json), [docs/failure_robustness.md](../docs/failure_robustness.md).

![Formal convergence trajectories and paired fault-weighting shifts](formal_20261130/formal_overview.png)

## 1. Clean-Curve Calibration

Each candidate is scored by $J = \max_c e[c]$ across the $V_{DS} = 0.1\text{ V}$ and $1.0\text{ V}$ transfer curves, with acceptance at $J \le 4\%$. Initial best median error after the 32 shared Sobol queries is `15.884%`. Exhaustive pool enumeration finds at least one $J \le 4\%$ candidate for `14 / 20` targets (`42 / 60` runs).

| Method | Median Best $J$ @48 | Median Best $J$ @64 | Median Gap to Pool Best | Accepted (All Runs) | Accepted (Reachable) |
|---|---:|---:|---:|---:|---:|
| Sobol | `10.829%` | `8.281%` | `5.844 pp` | `10 / 60` | `10 / 42` |
| Scalar GP + EI | `13.400%` | `10.470%` | `6.818 pp` | `12 / 60` | `12 / 42` |
| Curve GP + EI | `8.514%` | `8.405%` | `4.376 pp` | `16 / 60` | `16 / 42` |

After 64 queries, Curve GP had lower error than Scalar GP on 12 targets, the same error on three, and higher error on five. The median paired change was −0.735 percentage points against Scalar GP and −1.629 against Sobol. [Clean-run summary](formal_20261130/clean/summary.json)

In all 60 Curve GP runs, two principal components explained at least 99.11% of the variance in the starting curves. Ranking the 4,096 candidates was harder. The reconstructed and original curves had a median of 11 candidates in common in their top 20. In seven runs the lists had none in common, including target `25847` with seed `11`, where the components explained 99.42% of the variance. [Ranking diagnostics](formal_20261130/clean/diagnostics.json)

## 2. Fault-Injected Calibration and Validator Checks

Both the structured and equal-rate random masks corrupt `614 / 4,096` (~15%) candidates across three failure modes: `solver_failed`, missing high-bias curve, and truncated high-bias sweep ([fault/fault_mask.json](formal_20261130/fault/fault_mask.json)). Reachable targets drop from `14` to `13` under structured faults (both acceptable candidates for target `25978` are masked, lifting its valid pool best from `2.869%` to `7.272%`).

| Scenario | Method | Median Best $J$ @64 | Median Invalid | Total Invalid | Accepted (All) | Accepted (Reachable) |
|---|---|---:|---:|---:|---:|---:|
| Structured | Fixed-Penalty EI | `9.965%` | `4` | `274` | `9 / 60` | `9 / 39` |
| Structured | Valid-Only EI | `9.380%` | `6` | `487` | `13 / 60` | `13 / 39` |
| Structured | Feasibility-Weighted EI | `9.380%` | `5` | `358` | `8 / 60` | `8 / 39` |
| Random | Fixed-Penalty EI | `9.923%` | `8.5` | `546` | `13 / 60` | `13 / 42` |
| Random | Valid-Only EI | `9.256%` | `9` | `561` | `12 / 60` | `12 / 42` |
| Random | Feasibility-Weighted EI | `8.810%` | `8` | `561` | `12 / 60` | `12 / 42` |

With clustered faults, feasibility weighting saved one invalid query per run at the median and 129 in total. The median paired change in final error was zero. Five runs that passed with valid-only EI missed the threshold with weighting, and none changed in the other direction. With random faults, both methods made 561 invalid queries and passed on the same 12 of 60 runs. [Fault summary](formal_20261130/fault/summary.json)

On target `25260` with seed `23`, the two methods made the same first 33 queries. At query 34, valid-only EI picked `16418`. Weighting favored `21935`, whose estimated chance of returning a valid curve was 92.5%, against 90.5% for `16418`. Both curves were valid. The first search reached 3.446% error at query 48. The weighted search finished at 8.577%. [Query history](formal_20261130/fault/iterations.csv)

- **Validator contracts ([fault/validator_checks.json](formal_20261130/fault/validator_checks.json))**: the strict scorer rejects all three injected fault types and charges 1 budget unit each; weakened validator mutants (scoring only available curves or constant-extrapolating truncated sweeps) silently accept defective inputs at `~1%` error. Across the clean pool, `21` target–candidate pairs across 9 targets pass mean-bias error while failing worst-bias acceptance (e.g., target `25257`, candidate `5025`: `3.967%` and `4.014%`, mean `3.991%`).

## 3. Parameter Identifiability Diagnostics

Searching the clean pool for candidate pairs that both satisfy $J \le 4\%$, have pairwise max curve distance $\le 2\%$, and differ by $\ge 0.3$ on at least one normalized parameter identifies pairs for `8 / 20` targets ([clean/diagnostics.json](formal_20261130/clean/diagnostics.json)).

For target `25249`, candidates `2717` and `17715` achieve `2.006%` and `2.185%` error with `1.735%` curve distance, while `DonorEsig` is `0.199 eV` vs. `0.023 eV` (normalized delta `0.979`) and `DonorEmid` has normalized delta `0.665`.

![Accepted parameter pair for target 25249](formal_20261130/accepted_parameter_pair.png)

For each target, the barrier analysis used the best curve fit found by Curve GP, including fits that missed the acceptance threshold. Median barrier error was 201.2 meV on the five low-barrier targets and 55.2 meV on the other 15. The low-barrier group uses `abs(chi0 - 5.01 eV) <= 35 meV`, so the first median rests on just five targets.

## 4. Verification Summary

Independent recomputation from `data/bennett_8d.npz` checked all 540 runs, 34,560 attempt statuses/budgets, 60 shared initial designs, pool-best sets, and accepted pairs ([formal_20261130/verification.json](formal_20261130/verification.json)). Regularized L2 logistic regression in the feasibility model uses analytic gradients solved to $\|\nabla\|_\infty \le 10^{-8}$.
