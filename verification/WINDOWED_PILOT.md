# Dual-Scale Windowed Scoring Pilot

A candidate can fit a transistor’s overall transfer curve and still miss the current at low gate voltages. On development target `10820`, for example, candidate `527` had only 1.729% whole-curve error. Its subthreshold error exceeded 0.37 decades at both drain biases, well above the 0.15-decade tolerance used here.

This pilot scores the on-state and subthreshold regions separately, then checks whether a candidate passes in both regions at both biases. The two-target search results and the exploratory check on the larger pool are reported separately below. The archived run is in `verification/windowed_pilot_20261130/`.

## Scoring Policy

Defined in [examples/transfer_window_policy.bennett.json](../examples/transfer_window_policy.bennett.json):
- **On-state window**: 11 gate points in `31.0 - 49.9 V`, linear relative RMSE threshold `4%`.
- **Subthreshold window**: 5 low-gate points in `-5.9 - 2.0 V`, $\log_{10}$ RMSE threshold `0.15` decade (reference valid current floor `1e-10`).
- **Composite score**: $J = \max_k (\text{error}_k / \text{tolerance}_k)$ over all 4 bias-window pairs; acceptance requires $J \le 1.0$.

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

Applying the same demonstration window policy across the 20 formal test targets (`4,096` candidates):
- `8 / 20` targets fail pre-check with fewer than 4 valid reference points in the `0.1 V` subthreshold window.
- Among the `12` pre-check-passing targets: `10` have at least one whole-curve `<= 4%` candidate (`62` pairs), `5` have a dual-scale passing candidate (`12` pairs), and `2` have candidates passing both (`3` pairs).
- Target `25249`'s previously accepted whole-curve pair (`2717` and `17715`) both exceed the `0.15` decade `0.1 V` subthreshold threshold (`0.178` and `1.626` decades).
- Target `25985` retains one pair passing both rules (`23112` and `20494`: whole-curve errors `2.127%` and `3.154%`, curve distance `1.968%`, `DonorEmid` `0.135 eV` vs. `0.071 eV`, normalized delta `0.357`).

## Reproduction

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
python -m unittest tests/test_windowed_scoring.py -v
python run_windowed_pilot.py --out .\runs\windowed_pilot
```
