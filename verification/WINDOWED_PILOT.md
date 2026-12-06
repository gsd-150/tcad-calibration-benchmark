# Dual-Scale Windowed Scoring Pilot

**Study Period:** Nov 2026 (archived pilot in `verification/windowed_pilot_20261130/`, finalized `2026-11-30`)

Strong whole-curve agreement can conceal large relative errors in the subthreshold regime. On development target `10820`, candidate `527` attained 1.729% whole-curve error while exceeding 0.37 decades of subthreshold error at both drain biases, more than double the 0.15-decade tolerance enforced here.

This pilot evaluates on-state and subthreshold windows separately and requires a candidate to pass both regimes at both drain biases. The two-target optimization pilot and an exploratory pool audit across the 20 formal test targets are reported separately below.

## Scoring Policy

At each drain bias, the scorer evaluates two voltage windows defined in [transfer_window_policy.bennett.json](../examples/transfer_window_policy.bennett.json). The on-state window spans 11 gate points from 31.0 to 49.9 V under a 4% linear relative RMSE limit, while the subthreshold window spans 5 gate points from −5.9 to 2.0 V under a 0.15-decade $\log_{10}$ tolerance with a `1e-10` reference current floor.

Each window error is normalized by its tolerance and aggregated via worst-case ratio $J = \max_k (\text{error}_k / \text{tolerance}_k)$, with acceptance at $J \le 1$.

## 64-Query Pilot Results (Dev Targets `10820` & `16872`, Seed `11`)

Sobol sampling and scalar GP+EI share the first 32 queries and run to 64 total evaluations; traces and summaries are archived in [iterations.csv](windowed_pilot_20261130/iterations.csv) and [summary.json](windowed_pilot_20261130/summary.json).

| Target | Method | Best Candidate | Best $J$ | Accepted Count | First Accepted Step |
|---|---|---:|---:|---:|---|
| `10820` | Sobol | `2638` | `2.981` | `0` | — |
| `10820` | Scalar GP + EI | `14019` | `0.650` | `2` | Step 38 |
| `16872` | Sobol | `13635` | `3.373` | `0` | — |
| `16872` | Scalar GP + EI | `8209` | `2.350` | `0` | — |

- On target `10820`, candidate `14019` attained `2.60%` and `2.53%` on-state error alongside `0.023` and `0.020` decade subthreshold error.
- On target `16872`, candidate `8209` satisfied both on-state windows yet violated subthreshold tolerance at `0.353` and `0.346` decades.

## Candidates Rejected by the Subthreshold Window

Exhaustive pool audit across all 4,096 candidates:

| Target | Whole-Curve `<= 4%` | Dual-Scale 4-Window Pass | Passed Whole-Curve & On-State, Failed Subthreshold |
|---|---:|---:|---:|
| `10820` | `16` | `6` | `12` |
| `16872` | `7` | `0` | `7` |

On target `10820`, candidate `527` achieved `1.729%` worst whole-curve error and `0.997%` / `1.024%` on-state error, yet failed the subthreshold windows at `0.378` and `0.402` decades. Across both targets, `368` pool candidates exhibited sign reversals at frozen reference points and were rejected (`loss = null`).

## Exploratory Pool Check on the 20 Formal Test Targets

Eight of the 20 formal test targets contained fewer than four valid reference points inside the 0.1 V subthreshold window and could not be scored under this policy. Among the remaining 12 targets, 10 had at least one candidate within 4% whole-curve error, spanning 62 target–candidate pairs; 5 had at least one candidate satisfying all four windows across 12 pairs; and only 2 targets contained candidates meeting both criteria simultaneously across 3 pairs.

On target `25249`, both whole-curve fits exceeded the 0.15-decade subthreshold bound at 0.1 V, recording `0.178` decades for candidate `2717` and `1.626` decades for candidate `17715`.

Target `25985` still retained two distinct fits after enforcing both criteria: candidates `23112` and `20494` achieved whole-curve errors of `2.127%` and `3.154%` with `1.968%` pairwise curve distance, while `DonorEmid` differed between `0.135` and `0.071 eV` (`0.357` normalized).

## Reproduction

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
python -m unittest tests/test_windowed_scoring.py -v
python run_windowed_pilot.py --out .\runs\windowed_pilot
```
