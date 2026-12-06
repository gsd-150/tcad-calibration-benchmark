# 8-Parameter TCAD Calibration Benchmark

**Study Period:** Nov 2026 (formal clean-curve, fault-injected, and dual-scale windowed benchmarks archived `2026-11-30`)

This benchmark evaluates equal-budget device-parameter calibration across two transistor transfer curves ($V_{DS} = 0.1\text{ V}$ and $1.0\text{ V}$) under a 64-evaluation budget. Each optimizer begins from an identical set of 32 Sobol starting queries and selects 32 additional candidates from a precomputed pool spanning eight physical device parameters.

The benchmark covers three questions: first, whether curve-level multi-output Gaussian process surrogates outperform scalar surrogates and Sobol sampling on clean curves; second, how fault-tolerant acquisition policies behave when solver failures, missing biases, or truncated sweeps consume evaluation budget; and third, whether separate on-state and subthreshold scoring reveals subthreshold misses hidden by whole-curve metrics.

All evaluations replay precomputed Sentaurus transfer curves from the pinned Bennett 8D dataset at commit `908a185c6dca960c1c7be411957a174d902a2193`, enabling deterministic offline reproduction ([dataset license](data/LICENSE.bennett.txt)).

## Key Results (540 Formal Runs, 34,560 Evaluations)

### 1. Clean-Curve Calibration (`verification/formal_20261130/clean/`)

Each candidate is scored at both drain biases under the worst-bias normalized error $J = \max_c e[c]$, with acceptance requiring both errors to be at most 4%. Because exhaustive search shows that only 14 of the 20 test targets possess an acceptable candidate in the pool, at most 42 of the 60 runs per method are reachable. Across the 32 shared starting queries, the initial median best error was 15.884%.

| Method | Median Best $J$ @48 | Median Best $J$ @64 | Median Gap to Pool Best | Accepted (All Runs) | Accepted (Reachable) |
|---|---:|---:|---:|---:|---:|
| Sobol | `10.829%` | `8.281%` | `5.844 pp` | `10 / 60` | `10 / 42` |
| Scalar GP + EI | `13.400%` | `10.470%` | `6.818 pp` | `12 / 60` | `12 / 42` |
| Curve GP + EI (PCA + MOGP) | `8.514%` | `8.405%` | `4.376 pp` | `16 / 60` | `16 / 42` |

After 64 queries, Curve GP achieved lower final error than Scalar GP on 12 targets, tied on 3, and had higher error on 5; median paired shifts were −0.735 percentage points against Scalar GP and −1.629 percentage points against Sobol.

Curve agreement did not imply unique parameter identification. For 8 of the 20 targets, at least one pair of accepted candidates stayed within 2% pairwise curve distance while differing by 0.3 or more on at least one normalized parameter coordinate. On target `25249`, candidates `2717` and `17715` scored 2.006% and 2.185% with a 1.735% curve distance, yet their `DonorEsig` values differed by 0.176 eV (`0.979` normalized).

Replacing worst-bias acceptance with mean-bias averaging would have admitted 21 additional target–candidate pairs. On target `25257`, for instance, candidate `5025` achieved 3.967% error at 0.1 V and 4.014% at 1.0 V; the mean of 3.991% masks the violation at 1.0 V.

![Formal convergence and fault-weighted trade-offs](verification/formal_20261130/formal_overview.png)

### 2. Fault-Injected Calibration (`verification/formal_20261130/fault/`)

Each fault mask flags 614 of the 4,096 pool candidates (approximately 15%), simulating solver non-convergence, missing high-bias curves, or truncated gate sweeps. Every invalid query consumes one evaluation unit from the 64-query budget.

| Mask | Method | Median Best $J$ @64 | Median Invalid Queries | Total Invalid Queries | Accepted (All) | Accepted (Reachable) |
|---|---|---:|---:|---:|---:|---:|
| Structured | Fixed-Penalty EI | `9.965%` | `4` | `274` | `9 / 60` | `9 / 39` |
| Structured | Valid-Only EI | `9.380%` | `6` | `487` | `13 / 60` | `13 / 39` |
| Structured | Feasibility-Weighted EI | `9.380%` | `5` | `358` | `8 / 60` | `8 / 39` |
| Random | Fixed-Penalty EI | `9.923%` | `8.5` | `546` | `13 / 60` | `13 / 42` |
| Random | Valid-Only EI | `9.256%` | `9` | `561` | `12 / 60` | `12 / 42` |
| Random | Feasibility-Weighted EI | `8.810%` | `8` | `561` | `12 / 60` | `12 / 42` |

Under spatially structured faults, feasibility-weighted EI avoided 129 invalid queries across 60 runs relative to valid-only EI, yet reached the 4% threshold on fewer runs (`8/60` versus `13/60`) because feasibility weighting can re-rank valid candidates. Full run diagnostics and protocol details appear in [verification/FORMAL.md](verification/FORMAL.md) and [docs/failure_robustness.md](docs/failure_robustness.md).

### 3. Dual-Scale Windowed Pilot (`verification/WINDOWED_PILOT.md`)

On development target `10820`, candidate `527` achieved 1.729% whole-curve error and roughly 1% on-state error, yet missed the 0.15-decade subthreshold tolerance at both drain biases (`0.378` and `0.402` decades). Enforcing separate 4% on-state and 0.15-decade subthreshold windows eliminated 12 of 16 whole-curve fits on target `10820` and all 7 on target `16872`.

## Dataset and Parameters

The archive [data/bennett_8d.npz](data/bennett_8d.npz), occupying approximately 2.28 MB with metadata in [data/bennett_8d.json](data/bennett_8d.json), stores 4,096 pool candidates, 6 development targets, and 20 test targets. Each entry contains 8 physical parameters and two aligned 32-point $I_D$–$V_G$ transfer curves at $V_{DS} = 0.1\text{ V}$ and $1.0\text{ V}$ over $V_G \in [-5.9, 49.9]\text{ V}$.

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

Tested on Python 3.14 with `numpy`, `scipy`, and `matplotlib`.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

Run the 17 unit tests covering scoring contracts, fault replay, and dual-scale windowed boundaries, followed by a fast smoke run:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
python -m unittest discover -s tests -v
python run_benchmark.py --profile smoke --out .\runs\smoke
python plot_results.py .\runs\smoke
```

Reproduce the full formal benchmark and the dual-scale windowed pilot:

```powershell
python run_benchmark.py --profile formal --out .\runs\formal\clean
python run_fault_benchmark.py --profile formal --out .\runs\formal\fault
python plot_formal_results.py .\runs\formal
python run_windowed_pilot.py --out .\runs\windowed_pilot
```

Invoke the standalone curve scoring CLI for whole-curve or dual-scale policies:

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

- Candidate queries sample a discrete 4,096-point precomputed pool rather than a live TCAD solver; finite coverage bounds achievable error, with 14 of 20 clean targets reachable within 4%.
- Deterministic fault masks isolate contract enforcement and surrogate sensitivity under controlled spatial and random failure patterns; live solver convergence and wall-clock trade-offs depend on the target deck and mesh.
- The 5:15 low- versus high-barrier target split (`abs(chi0 - 5.01 eV) <= 35 meV`) is a fixed benchmark stratification with small per-stratum counts.
