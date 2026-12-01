"""Build the fixed public benchmark subset from Bennett's pinned data."""

import argparse
import hashlib
import io
import json
import subprocess
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np

from curves import align_curve


SOURCE_REPO = "https://github.com/RKABennett/deep-learning-for-transistor-parameter-extraction"
SOURCE_COMMIT = "908a185c6dca960c1c7be411957a174d902a2193"
PARAMETERS = ("mobility", "chi0", "DOSpeak", "DonorConc", "DonorEmid", "DonorEsig", "bandtailconc", "bandtailwidth")
LOG_PARAMETERS = {"DOSpeak", "DonorConc", "bandtailconc"}
DRAIN_BIASES = (0.1, 1.0)
GATE_GRID = np.linspace(-5.9, 49.9, 32)
POOL_SIZE = 4096
SEED = 20261130
NICKEL_WORK_FUNCTION_EV = 5.01


def read_parameters(content):
    fields = dict(line.strip().split("=", 1) for line in content.decode("utf-8-sig").splitlines() if line.strip())
    values = np.array([float(fields[name]) for name in PARAMETERS])
    if len(fields) != len(PARAMETERS) or not np.isfinite(values).all():
        raise ValueError("Unexpected parameter fields or values.")
    return values


def read_curves(read_file, folder):
    curves = []
    for bias in DRAIN_BIASES:
        source = read_file(f"{folder}/IdVg_Vds={bias:.1f}.csv")
        voltage, current = np.loadtxt(io.BytesIO(source), delimiter=",", skiprows=1, unpack=True)
        curves.append(align_curve(voltage, current, GATE_GRID))
    return np.stack(curves)


def normalize_parameters(values, lower, upper, log_mask):
    values = np.array(values, dtype=float, copy=True)
    lower = np.array(lower, dtype=float, copy=True)
    upper = np.array(upper, dtype=float, copy=True)
    if np.any(values[..., log_mask] <= 0) or np.any(lower[log_mask] <= 0):
        raise ValueError("Log-scaled parameters must be positive.")
    values[..., log_mask] = np.log10(values[..., log_mask])
    lower[log_mask] = np.log10(lower[log_mask])
    upper[log_mask] = np.log10(upper[log_mask])
    if np.any(upper <= lower):
        raise ValueError("Every search interval must have nonzero width.")
    return (values - lower) / (upper - lower)


def barrier_ev(theta):
    return np.abs(np.asarray(theta)[..., PARAMETERS.index("chi0")] - NICKEL_WORK_FUNCTION_EV)


def source_folder(number):
    prefix = "TEST_" if number >= 25000 else ""
    return f"data/raw/{prefix}{number:05d}"


def prepare(read_file, output, source_input):
    rng = np.random.default_rng(SEED)
    selected, exclusions, seen = [], Counter(), set()
    rows = np.stack([read_parameters(read_file(f"{source_folder(number)}/variables.csv")) for number in range(26000)])
    training = rows[:25000]
    lower, upper = training.min(axis=0), training.max(axis=0)

    def take(ids, count, split):
        picked = 0
        for number in rng.permutation(ids):
            theta = rows[number]
            key = tuple(theta)
            if key in seen:
                exclusions["duplicate_parameter_vector"] += 1
                continue
            try:
                curves = read_curves(read_file, source_folder(number))
            except ValueError:
                exclusions["incomplete_or_invalid_curve"] += 1
                continue
            except (KeyError, FileNotFoundError) as exc:
                raise ValueError(f"Missing source curve for case {number:05d}. Use the full archive or expand the checkout.") from exc
            seen.add(key)
            selected.append((int(number), split, theta, curves))
            picked += 1
            if picked == count:
                return
        raise ValueError(f"Only {picked} valid rows available for {split}.")

    # Reserve the development cases before drawing the optimization pool.
    take(np.arange(25000), 6, "dev")
    take(np.arange(25000), POOL_SIZE, "pool")
    test_ids = np.arange(25000, 26000)
    near = barrier_ev(rows[test_ids]) <= 0.035
    take(test_ids[near], 5, "test")
    take(test_ids[~near], 15, "test")
    upstream_license = read_file("LICENSE")

    ids, splits, theta, current = zip(*selected)
    theta = np.stack(theta)
    log_mask = np.array([name in LOG_PARAMETERS for name in PARAMETERS])
    normalize_parameters(theta, lower, upper, log_mask)
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        output, ids=np.array(ids), split=np.array(splits), theta=theta, current=np.stack(current),
        gate_v=GATE_GRID, drain_v=np.array(DRAIN_BIASES), parameter_names=np.array(PARAMETERS),
        lower=lower, upper=upper, log_mask=log_mask, source_commit=np.array(SOURCE_COMMIT),
    )
    with output.open("rb") as stream:
        dataset_hash = hashlib.file_digest(stream, "sha256").hexdigest()
    manifest = {
        "repository": SOURCE_REPO,
        "commit": SOURCE_COMMIT,
        "source_input": source_input,
        "dataset_sha256": dataset_hash,
        "seed": SEED,
        "source_rows": len(rows),
        "parameter_names": PARAMETERS,
        "parameter_transform": {name: "log10" if name in LOG_PARAMETERS else "linear" for name in PARAMETERS},
        "train_envelope_lower": lower.tolist(),
        "train_envelope_upper": upper.tolist(),
        "row_ids": {key: [i for i, s in zip(ids, splits) if s == key] for key in ("pool", "dev", "test")},
        "test_strata": {"barrier_at_most_0.035_eV": 5, "barrier_above_0.035_eV": 15},
        "barrier_definition": "abs(chi0 - 5.01 eV), nominal magnitude, Bennett Supplementary Section 1",
        "excluded_while_sampling": dict(exclusions),
        "gate_grid_V": GATE_GRID.tolist(),
        "drain_bias_V": DRAIN_BIASES,
        "current_scale": "original released CSV y values",
    }
    output.with_suffix(".json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    output.with_name("LICENSE.bennett.txt").write_bytes(upstream_license)
    print(f"Wrote {output} with {len(ids)} cases. Dataset SHA-256: {dataset_hash}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive", type=Path)
    source.add_argument("--checkout", type=Path)
    parser.add_argument("--output", type=Path, default=Path("data/bennett_8d.npz"))
    args = parser.parse_args()
    if args.archive:
        with args.archive.open("rb") as stream:
            source_hash = hashlib.file_digest(stream, "sha256").hexdigest()
        root = f"deep-learning-for-transistor-parameter-extraction-{SOURCE_COMMIT}"
        with zipfile.ZipFile(args.archive) as archive:
            prepare(lambda path: archive.read(f"{root}/{path}"), args.output, {"archive_sha256": source_hash})
    else:
        prefix = ["git", "-C", str(args.checkout)]
        commit = subprocess.check_output(prefix + ["rev-parse", "HEAD"], text=True).strip()
        if commit != SOURCE_COMMIT:
            raise ValueError(f"Use the public checkout at commit {SOURCE_COMMIT}.")
        subprocess.run(prefix + ["diff", "--quiet", "HEAD", "--", "data/raw", "LICENSE"], check=True)
        prepare(lambda path: (args.checkout / path).read_bytes(), args.output, {"git_checkout": commit})
