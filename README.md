# PC-12165: Microphysical Friction and Bubble-Wall Speeds — Kinetic Theorems, Corrected RTA Solver, and Archive Audit

This repository presents a **partial result** toward [`PC-12165`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-012165) (*Microphysical friction and bubble-wall speeds in strong thermal transitions*).

## Contents

- [`proof.md`](proof.md): Self-contained proofs of Theorems 1–4 covering the wall-frame Liouville operator and conserved $(E, p_\perp)$ characteristic formulation, the exact free-streaming Bödeker–Moore `1→1` ballistic limit (including thermal-mass suppression and non-monotonic reflection overshoot), the relativistic diffusive limit and straight-line $\ln(\tau/L)$ grazing-incidence divergence theorem, and a complete forensic audit of the bundled `solve.cpp` solver and all 4 archived production shards (`8,192` realizations).
- [`candidate.json`](candidate.json): Structured summary of all theorems, outward-rounded `python-flint` `arb` intervals, corrected solver benchmarks, and archive audit statistics.
- [`solve.cpp`](solve.cpp): Verbatim copy of the bundled C++17/OpenMP solver (`4,632` B).
- [`data/`](data/): Lossless deterministic GNU `gzip -9 -n` archive of all 4 production shards (`results_0.json.gz`–`results_3.json.gz`) and SHA-256 [`manifest.json`](data/manifest.json).
- [`verify.py`](verify.py) & [`verify.sh`](verify.sh): Pure Python 3 standard-library verifier (no third-party packages required) reproducing the archived shards, checking Theorems 1–4 analytically and numerically (including a self-contained bent-trajectory $(E, p_\perp)$-conserving RTA Boltzmann solver), executing 14 deterministic tamper tests, and running a privacy/hygiene scan across all plain and decompressed files.
- [`check_output.txt`](check_output.txt): Deterministic output captured from `verify.sh`.
- [`log.md`](log.md): Chronological work log.

## Reproduction

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

No external Python packages or compilers are needed to run `verify.sh`. The script produces byte-identical output on repeated runs and leaves zero `.pyc` / `__pycache__` artifacts.

## Scope

`PC-12165` remains **open**: these results characterize and repair the single-species relaxation-time Boltzmann kinetic model and quantify its exact limits, but do not compute full microscopic $2\to 2$ collision matrices, all-orders $1\to N$ transition-radiation resummation, coupled self-consistent scalar-fluid wall profiles, or wall acceleration at the collision radius in a specified particle-physics model.
