# Dual-Scale Windowed Scoring Pilot

A candidate can fit a transistor’s overall transfer curve and still miss the current at low gate voltages. On development target `10820`, for example, candidate `527` had only 1.729% whole-curve error. Its subthreshold error exceeded 0.37 decades at both drain biases, well above the 0.15-decade tolerance used here.

This pilot scores the on-state and subthreshold regions separately, then checks whether a candidate passes in both regions at both biases. The two-target search results and the exploratory check on the larger pool are reported separately below. The archived run is in `verification/windowed_pilot_20261130/`.

## Scoring Policy

At each drain bias the scorer checks two parts of the curve. In the on-state region (11 gate points from 31.0 to 49.9 V), linear relative RMSE must be at most 4%. At low gate voltages (five points from −5.9 to 2.0 V), the tolerance is 0.15 decades on a $\log_{10}$ scale, with a reference current floor of `1e-10`.

Divide each error by its tolerance and take the largest of the four ratios, $J = \max_k (\text{error}_k / \text{tolerance}_k)$. A candidate passes when $J \le 1$. [Scoring policy](../examples/transfer_window_policy.bennett.json)

## 64-Query Pilot Results (Dev Targets `10820` & `16872`, Seed `11`)

Sobol and scalar GP+EI share the first 32 queries and run to 64 total evaluations ([windowed_pilot_20261130/iterations.csv](windowed_pilot_20261130/iterations.csv), [summary.json](windowed_pilot_20261130/summary.json)):

| Target | Method | Best Candidate | Best $J$ | Accepted Count | First Accepted Step |
|---|---|---:|---:|---:|---|
| `10820` | Sobol | `2638` | `2.981` | `0` | — |
| `10820` | Scalar GP + EI | `14019` | `0.650` | `2` | Step 38 |
| `16872` | Sobol | `13635` | `3.373` | `0` | — |
| `16872` | Scalar GP + EI | `8209` | `2.350` | `0` | — |

- For `10820`, candidate `14019` achieves `2.60%` / `2.53%` on-state error and `0.023` / `0.020` decade subthreshold error.
- For `16872`, candidate `8209` passes both on-state windows but fails subthreshold accuracy at `0.353` and `0.346` decades.

## Candidates Rejected by the Subthreshold Window

Exhaustive pool audit across all 4,096 candidates:

| Target | Whole-Curve `<= 4%` | Dual-Scale 4-Window Pass | Passed Whole-Curve & On-State, Failed Subthreshold |
|---|---:|---:|---:|
| `10820` | `16` | `6` | `12` |
| `16872` | `7` | `0` | `7` |

Example: candidate `527` on target `10820` achieves `1.729%` worst whole-curve error and `0.997%` / `1.024%` on-state errors, yet fails subthreshold windows at `0.378` and `0.402` decades. Across both targets, `368` pool candidates exhibit sign reversals at frozen reference points and are rejected (`loss = null`).

## Exploratory Pool Check on the 20 Formal Test Targets

Eight of the 20 targets had fewer than four valid reference points in the 0.1 V subthreshold window and could not be scored under this policy. Of the remaining 12, ten had at least one candidate within 4% on the whole curve (62 target–candidate pairs). Five had a candidate that passed all four windows (12 pairs). Only two targets had candidates that met both rules (three pairs).

On target `25249`, both whole-curve fits missed the 0.15-decade subthreshold limit at 0.1 V. The errors were 0.178 decades for `2717` and 1.626 for `17715`.

Target `25985` still had two fits after both checks. Candidates `23112` and `20494` had whole-curve errors of 2.127% and 3.154%, and their curves differed by 1.968%. Their `DonorEmid` values were 0.135 and 0.071 eV, a difference of 0.357 on the normalized scale.

## Reproduction

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
python -m unittest tests/test_windowed_scoring.py -v
python run_windowed_pilot.py --out .\runs\windowed_pilot
```
