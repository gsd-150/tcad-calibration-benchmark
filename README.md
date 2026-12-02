# 8-Parameter TCAD Calibration Benchmark

Given two transistor transfer curves at different drain biases, how closely can a search method fit both in 64 tries? Each method starts with the same 32 samples and gets 32 more queries to choose among precomputed combinations of eight device parameters.

The first experiment compares Sobol sampling with two Bayesian search methods. The second introduces failed runs, missing curves, and incomplete sweeps. Each failed query still uses one of the 64 tries. A smaller experiment scores the on-state and subthreshold regions separately to see where a good overall fit can hide a poor one.

All runs use precomputed Sentaurus curves from the Bennett 8D dataset at commit `908a185c6dca960c1c7be411957a174d902a2193`. You can reproduce the comparisons offline. [Dataset license](data/LICENSE.bennett.txt)

## Key Results (540 Formal Runs, 34,560 Evaluations)

### 1. Clean-Curve Calibration (`verification/formal_20261130/clean/`)

Each candidate gets a score at both drain biases. The larger of the two normalized errors determines the result, $J = \max_c e[c]$. A candidate passes if both errors are at most 4%. Only 14 of the 20 targets had any passing candidate in the pool, so at most 42 of the 60 runs per method could succeed. After the 32 shared starting queries, the median best error was 15.884%.

| Method | Median Best $J$ @48 | Median Best $J$ @64 | Median Gap to Pool Best | Accepted (All Runs) | Accepted (Reachable) |
|---|---:|---:|---:|---:|---:|
| Sobol | `10.829%` | `8.281%` | `5.844 pp` | `10 / 60` | `10 / 42` |
| Scalar GP + EI | `13.400%` | `10.470%` | `6.818 pp` | `12 / 60` | `12 / 42` |
| Curve GP + EI (PCA + MOGP) | `8.514%` | `8.405%` | `4.376 pp` | `16 / 60` | `16 / 42` |

After 64 queries, Curve GP had lower error than Scalar GP on 12 targets, tied on three, and had higher error on five. The median paired difference was −0.735 percentage points against Scalar GP and −1.629 against Sobol.

A good fit could leave the parameters ambiguous. For eight of the 20 targets, two candidates passed the 4% threshold and their curves differed by at most 2%, yet at least one normalized parameter differed by 0.3 or more. On target `25249`, candidates `2717` and `17715` had errors of 2.006% and 2.185%. Their curves differed by 1.735%, while their `DonorEsig` values differed by 0.176 eV (0.979 on the normalized scale).

Averaging the errors at the two biases would have admitted 21 extra target–candidate pairs. For example, candidate `5025` scored 3.967% at 0.1 V and 4.014% at 1.0 V for target `25257`. The mean of 3.991% hides the miss at 1.0 V.

![Formal convergence and fault-weighted trade-offs](verification/formal_20261130/formal_overview.png)

### 2. Fault-Injected Calibration (`verification/formal_20261130/fault/`)

Each fault scenario marks 614 of the 4,096 candidates (about 15%). Querying one of them produces a solver failure, a missing drain-bias curve, or a sweep that stops early. The attempt counts toward the budget in all three cases.

| Mask | Method | Median Best $J$ @64 | Median Invalid Queries | Total Invalid Queries | Accepted (All) | Accepted (Reachable) |
|---|---|---:|---:|---:|---:|---:|
| Structured | Fixed-Penalty EI | `9.965%` | `4` | `274` | `9 / 60` | `9 / 39` |
| Structured | Valid-Only EI | `9.380%` | `6` | `487` | `13 / 60` | `13 / 39` |
| Structured | Feasibility-Weighted EI | `9.380%` | `5` | `358` | `8 / 60` | `8 / 39` |
| Random | Fixed-Penalty EI | `9.923%` | `8.5` | `546` | `13 / 60` | `13 / 42` |
| Random | Valid-Only EI | `9.256%` | `9` | `561` | `12 / 60` | `12 / 42` |
| Random | Feasibility-Weighted EI | `8.810%` | `8` | `561` | `12 / 60` | `12 / 42` |

When faults clustered in one region, weighting candidates by their estimated chance of success saved 129 invalid queries over 60 runs. Fewer runs reached the 4% threshold, though: 8 of 60 with weighting and 13 of 60 with valid-only EI. Weighting can change the order of two candidates even when both return valid curves. [Results by run](verification/FORMAL.md) · [Fault protocol](docs/failure_robustness.md)

### 3. Dual-Scale Windowed Pilot (`verification/WINDOWED_PILOT.md`)

Candidate `527` is a good example of what the whole-curve score can miss. On target `10820`, its error was 1.729% overall and about 1% in the on-state region. At low gate voltages, the errors at the two drain biases were 0.378 and 0.402 decades, both above the 0.15-decade limit. The separate regional checks ruled out 12 of 16 whole-curve fits on `10820` and all seven on `16872`. The on-state limit was 4% in both cases.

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
