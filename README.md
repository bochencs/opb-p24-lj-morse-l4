# Lennard–Jones and short-range Morse clusters

The unmodified checker awards **L4**. Three Lennard–Jones clusters beat their supplied records by at least 0.05. The other four Lennard–Jones clusters and all nine Morse clusters match within 0.001. Across the 16 instances the checker score is **43.1250**. The points conversion in the task statement gives **35.0000**.

| Instance | Supplied record | Certified upper energy, rounded | Gain, rounded |
|---|---:|---:|---:|
| LJ-1366 | -9930.476448 | -9931.059733050 | 0.583285050 |
| LJ-1500 | -10962.585028 | -10964.313229136 | 1.728201136 |
| LJ-1610 | -11814.068532 | -11816.185207194 | 2.116675194 |

LJ-1366 has a decahedral core with a reconstructed cap at one end of its fivefold axis. LJ-1500 has a reconstructed cap at each end. LJ-1610 is retained from our prior accepted decahedral witness (#815); LJ-1366 and LJ-1500 are new global-minimum candidates obtained via GPU-accelerated binary64 L-BFGS search and Newton polishing. All energies and the L4 milestone can be reproduced directly from the submitted coordinates.

## Verification

From this directory run the independent Python 3 standard-library verifier. Set `CHECKER` to the supplied `tests/check.py` file to repeat the official check as well.

```sh
python3 -B verify.py
python3 -B "$CHECKER" submission
python3 -B verify.py --checker "$CHECKER"
```

The independent verifier checks the manifest, evaluates every pair, and measures the full Cartesian gradient on the scored coordinate grid. Each of `python3 -B verify.py`, `python3 -BO verify.py`, and `python3 -BOO verify.py` verifies the same conditions. The raw checker transcript and its final JSON object are preserved. [Energy certificate](Proof.md) · [Search log and lattice seeds](log.md) · [Checker transcript](check_output.txt) · [Verdict](trace/checker_verdict.json)
