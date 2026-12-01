# 8-Parameter TCAD Calibration Benchmark

Offline benchmark for comparing equal-budget sampling strategies, fault-tolerant Bayesian optimization, dual-scale transfer-curve scoring, and parameter identifiability on precomputed 8-parameter transistor transfer curves.

Given two reference $I_D$–$V_G$ curves ($V_{DS} = 0.1\text{ V}$ and $1.0\text{ V}$) and a fixed query budget (32 shared initial samples + 32 sequential proposals), the benchmark evaluates:

1. **Clean-Curve Calibration (`run_benchmark.py`)**: Sobol sampling vs. scalar-loss GP+EI vs. PCA multi-output curve GP+EI across 20 test targets x 3 random seeds (180 runs).
2. **Fault-Injected Calibration (`run_fault_benchmark.py`, `fault_replay.py`)**: fixed-penalty GP+EI vs. valid-only GP+EI vs. feasibility-weighted EI under 15% structured and equal-rate random faults across 20 targets x 3 seeds (360 runs).
3. **Dual-Scale Windowed Scoring (`score_evaluation.py`, `run_windowed_pilot.py`)**: enforcing separate linear on-state relative RMSE (`<= 4%`) and subthreshold $\log_{10}$ RMSE (`<= 0.15` decade) windows alongside strict curve contract checks.

> Data note: all experiments operate offline on precomputed Sentaurus curves derived from the public Bennett 8D dataset (pinned commit `908a185c6dca960c1c7be411957a174d902a2193`, MIT license in [data/LICENSE.bennett.txt](data/LICENSE.bennett.txt)). Live TCAD scheduling is outside the scope of this offline benchmark.

## Key Results (540 Formal Runs, 34,560 Evaluations)

### 1. Clean-Curve Calibration (`verification/formal_20261130/clean/`)

Each query is scored by the worst-case normalized curve RMSE across both drain biases, $J = \max_c e[c]$, with acceptance threshold $J \le 4\%$. Of the 20 test targets, 14 have at least one pool candidate achieving $J \le 4\%$ (42 reachable runs out of 60 per method). Initial best median $J$ after the 32 shared Sobol queries is `15.884%`:

| Method | Median Best $J$ @48 | Median Best $J$ @64 | Median Gap to Pool Best | Accepted (All Runs) | Accepted (Reachable) |
|---|---:|---:|---:|---:|---:|
| Sobol | `10.829%` | `8.281%` | `5.844 pp` | `10 / 60` | `10 / 42` |
| Scalar GP + EI | `13.400%` | `10.470%` | `6.818 pp` | `12 / 60` | `12 / 42` |
| Curve GP + EI (PCA + MOGP) | `8.514%` | `8.405%` | `4.376 pp` | `16 / 60` | `16 / 42` |

- Paired median $J_{64}$ difference for Curve GP vs. Scalar GP is `-0.735 pp` (lower on 12 targets, tied on 3, higher on 5); vs. Sobol it is `-1.629 pp`.
- **Non-identifiable accepted pairs**: `8 / 20` test targets have candidate pairs in the 4,096-point pool that both pass $J \le 4\%$ with curve-to-curve distance $\le 2\%$ while differing by at least `0.3` in normalized parameter space (e.g., target `25249`: candidates `2717` and `17715` score `2.006%` and `2.185%` with `1.735%` curve distance, yet `DonorEsig` differs by `0.176 eV`, normalized delta `0.979`).
- **Mean-error masking**: `21` pool target–candidate pairs pass mean bias error (`<= 4%`) while failing worst-bias acceptance (e.g., target `25257`, candidate `5025`: `3.967%` at 0.1 V and `4.014%` at 1.0 V, mean `3.991%`).

![Formal convergence and fault-weighted trade-offs](verification/formal_20261130/formal_overview.png)

### 2. Fault-Injected Calibration (`verification/formal_20261130/fault/`)

Fixed 15% fault masks (`614 / 4,096` candidates) inject solver failures, missing drain-bias curves, and truncated gate sweeps; all invalid returns consume budget and are rejected by the strict validator:

| Mask | Method | Median Best $J$ @64 | Median Invalid Queries | Total Invalid Queries | Accepted (All) | Accepted (Reachable) |
|---|---|---:|---:|---:|---:|---:|
| Structured | Fixed-Penalty EI | `9.965%` | `4` | `274` | `9 / 60` | `9 / 39` |
| Structured | Valid-Only EI | `9.380%` | `6` | `487` | `13 / 60` | `13 / 39` |
| Structured | Feasibility-Weighted EI | `9.380%` | `5` | `358` | `8 / 60` | `8 / 39` |
| Random | Fixed-Penalty EI | `9.923%` | `8.5` | `546` | `13 / 60` | `13 / 42` |
| Random | Valid-Only EI | `9.256%` | `9` | `561` | `12 / 60` | `12 / 42` |
| Random | Feasibility-Weighted EI | `8.810%` | `8` | `561` | `12 / 60` | `12 / 42` |

Under structured faults, feasibility-weighted EI avoids `129` invalid queries relative to valid-only EI across 60 runs, but lowers acceptance from `13/60` to `8/60` because predicted feasibility probabilities can reorder valid candidates near the decision boundary. Full analysis is in [verification/FORMAL.md](verification/FORMAL.md) and [docs/failure_robustness.md](docs/failure_robustness.md).

### 3. Dual-Scale Windowed Pilot (`verification/WINDOWED_PILOT.md`)

On the two development targets (`10820`, `16872`), enforcing separate on-state linear (`<= 4%`) and subthreshold $\log_{10}$ (`<= 0.15` decade) windows rejects `12 / 16` (`10820`) and `7 / 7` (`16872`) pool candidates that passed whole-curve linear RMSE `<= 4%`. For example, candidate `527` on target `10820` achieves `1.729%` whole-curve RMSE and `~1.0%` on-state RMSE, but `0.378` and `0.402` decade error in the subthreshold windows.

## Dataset and Parameters

[data/bennett_8d.npz](data/bennett_8d.npz) (~2.28 MB, manifest in [data/bennett_8d.json](data/bennett_8d.json)) stores **4,096 pool candidates, 6 development targets, and 20 test targets**, each with 8 parameters and two 32-point aligned $I_D$–$V_G$ curves ($V_{DS} = 0.1\text{ V}, 1.0\text{ V}$; $V_G \in [-5.9, 49.9]\text{ V}$).

| Parameter | Description | Unit | Approx. Range | Search Scale |
|---|---|---|---|---|
| `mobility` | Carrier mobility | `cm^2/(V*s)` | `1 - 35` | Linear |
| `chi0` | Electron affinity | `eV` | `4.5 - 5.0` | Linear |
| `DOSpeak` | Effective density of states | `cm^-3` | `5e18 - 1.5e20` | `log10` |
| `DonorConc` | Peak Gaussian donor density | `cm^-2/eV` | `3e12 - 3e13` | `log10` |
| `DonorEmid` | Donor trap center energy | `eV` | `0.02 - 0.20` | Linear |
| `DonorEsig` | Donor trap energy width | `eV` | `0.02 - 0.20` | Linear |
| `bandtailconc` | Peak exponential acceptor density | `cm^-3/eV` | `1e19 - 6e20` | `log10` |
| `bandtailwidth` | Acceptor bandtail energy width | `eV` | `0.05 - 0.30` | Linear |

## Quick Start

Tested on Python 3.14 (`numpy`, `scipy`, `matplotlib`).

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

Run unit tests (17 tests covering scoring contracts, fault replay, and windowed dual-scale boundaries) and a fast smoke run:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
python -m unittest discover -s tests -v
python run_benchmark.py --profile smoke --out .\runs\smoke
python plot_results.py .\runs\smoke
```

Reproduce the full formal benchmark (clean + fault + summary figures) or the dual-scale windowed pilot:

```powershell
python run_benchmark.py --profile formal --out .\runs\formal\clean
python run_fault_benchmark.py --profile formal --out .\runs\formal\fault
python plot_formal_results.py .\runs\formal
python run_windowed_pilot.py --out .\runs\windowed_pilot
```

Standalone curve scoring CLI (whole-curve or dual-scale windowed policy):

```powershell
python score_evaluation.py --reference examples/reference.json --result examples/evaluation.json --scale-floor 1e-12 --tolerance 0.04
python score_evaluation.py --reference verification/windowed_pilot_20261130/reference_10820.json --policy examples/transfer_window_policy.bennett.json
```

Rebuild `data/bennett_8d.npz` from the pinned upstream archive (`908a185c6dca960c1c7be411957a174d902a2193`):

```powershell
python prepare_data.py --archive path\to\bennett.zip --output .\runs\rebuilt\bennett_8d.npz
```

## Repository Structure

```text
tcad-calibration-benchmark/
├── config.json                         # Dataset path, profiles, tolerance, GP/PCA settings
├── curves.py, score_evaluation.py      # Curve alignment, strict validation, linear & dual-scale scorers
├── optimizers.py                       # Sobol, scalar Matérn-5/2 GP+EI, PCA multi-output GP+EI
├── run_benchmark.py                    # Equal-budget clean-curve runner and offline diagnostics
├── fault_replay.py, run_fault_benchmark.py # Deterministic 15% fault masks, L2 logistic feasibility, EI variants
├── run_windowed_pilot.py               # Dual-scale on-state + subthreshold pilot runner
├── calibration_analysis.py             # Target-level aggregation and paired comparisons
├── plot_results.py, plot_formal_results.py # Trajectory, curve, and formal overview plots
├── prepare_data.py                     # Deterministic NPZ builder from pinned upstream archive
├── data/                               # Precomputed bennett_8d.npz, metadata JSON, MIT license
├── examples/                           # Parameter table, synthetic JSON templates, windowed scoring policy
├── docs/failure_robustness.md          # Fault-injection and identifiability diagnostic protocol
├── verification/                       # Archived pilot, formal, and windowed pilot runs and reports
└── tests/                              # Unit tests (calibration, fault replay, windowed scoring)
```

## Limitations

- All candidate evaluations come from a discrete 4,096-point precomputed pool rather than a live TCAD solver; finite pool coverage bounds best achievable error (`14/20` clean targets reachable at `4%`).
- Injected fault masks test contract enforcement and surrogate sensitivity under controlled spatial vs. random failure patterns; live solver convergence rates and wall-clock trade-offs depend on the actual deck and mesh.
- The 5:15 low- vs. high-barrier target stratification (`abs(chi0 - 5.01 eV) <= 35 meV`) is a fixed benchmark design choice with small per-stratum counts.
