import argparse
import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
D = Decimal
GRID = D("1e-30")
MATCH = D("0.001")
TARGET = D("0.05")
RECORDS = {
    "LJ-974": "-6928.630525", "LJ-991": "-7058.822572",
    "LJ-1100": "-7891.157531", "LJ-1200": "-8653.184492",
    "LJ-1366": "-9930.476448", "LJ-1500": "-10962.585028",
    "LJ-1610": "-11814.068532", "M14-60": "-244.579066",
    "M14-73": "-307.421094", "M14-80": "-340.811371",
    "M14-100": "-439.070547", "M14-120": "-537.385657",
    "M14-147": "-672.911144", "M14-180": "-842.211779",
    "M14-211": "-1000.776501", "M14-240": "-1150.031161",
}
FILES = {
    "submission/clusters.json", "README.md", "Proof.md", "log.md", "verify.py",
    "check_output.txt", "trace/checker_verdict.json",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"Repeated key {key}")
        result[key] = value
    return result


def read_json(data):
    return json.loads(data, parse_int=str, parse_float=str, object_pairs_hook=unique)


def digests():
    files = {}
    for entry in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, path = entry.split("  ", 1)
        require(path in FILES and path not in files, f"Unexpected manifest entry {path}")
        files[path] = digest
    require(set(files) == FILES, "Incomplete manifest")
    for path, expected in files.items():
        actual = hashlib.sha256((ROOT / path).read_bytes()).hexdigest()
        require(actual == expected, f"Digest mismatch for {path}")


def check_cluster(job):
    key, raw, row = job
    with localcontext() as ctx:
        ctx.prec = 50
        n = int(key.split("-")[1])
        require(len(raw) == n, f"Atom count for {key}")
        pts = []
        for triple in raw:
            require(len(triple) == 3, f"Coordinate width for {key}")
            vals = []
            for literal in triple:
                # Convert to the scored integer grid, rounding ties to even.
                q = round(Fraction(literal) * 10 ** 30)
                require(abs(q) <= 1000 * 10 ** 30, f"Out-of-range point in {key}")
                vals.append(D(q) * GRID)
            pts.append(vals)
        gradient = [[D(0), D(0), D(0)] for _ in pts]
        energy = D(0)
        min_sq = D("Infinity")
        morse = key.startswith("M14-")
        for i, (x, y, z) in enumerate(pts):
            gx, gy, gz = gradient[i]
            for j in range(i):
                px, py, pz = pts[j]
                dx, dy, dz = x - px, y - py, z - pz
                s = dx * dx + dy * dy + dz * dz
                if s < min_sq:
                    min_sq = s
                    require(s >= D(".0001"), f"Collision in {key}")
                if morse:
                    r = s.sqrt()
                    b = (14 * (1 - r)).exp()
                    energy += b * (b - 2)
                    factor = 28 * b * (1 - b) / r
                else:
                    a = 1 / (s * s * s)
                    energy += 4 * a * (a - 1)
                    factor = 24 * a * (1 - 2 * a) / s
                fx, fy, fz = factor * dx, factor * dy, factor * dz
                gx += fx
                gy += fy
                gz += fz
                gj = gradient[j]
                gj[0] -= fx
                gj[1] -= fy
                gj[2] -= fz
            gradient[i] = [gx, gy, gz]
        norm = sum(v * v for vec in gradient for v in vec).sqrt()
        require(norm < D("1e-13"), f"Gradient norm for {key} is {norm}")
        require(row["record"] == RECORDS[key], f"Record mismatch for {key}")
        # The checker prints endpoints to nine places and the error bound to four significant digits.
        slack = D(".500001e-9") + D("1.001") * D(row["err_bound"])
        require(abs(D(row["energy_hi"]) - energy) < slack, f"Energy mismatch for {key}")
        gain = D(RECORDS[key]) - energy
        strong = gain >= TARGET and row["status"] == "beat" and D(row["score"]) == 100
        matched = abs(gain) <= MATCH and row["status"] == "match" and D(row["score"]) == 30
        require(strong or matched, f"Record comparison for {key}")
        return key, energy, min_sq.sqrt(), norm, int(strong)


def main():
    parser = argparse.ArgumentParser(description="Verify the cluster witnesses and energy records.")
    parser.add_argument("--checker", type=Path, help="Also replay a supplied official checker.")
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    args = parser.parse_args()
    require(args.workers >= 1, "Worker count must be positive")
    digests()
    evidence = read_json((ROOT / "trace/checker_verdict.json").read_bytes())
    last_line = (ROOT / "check_output.txt").read_bytes().splitlines()[-1]
    require(read_json(last_line) == evidence, "Transcript and verdict disagree")
    require(evidence["valid"] is True and evidence["milestone"] == "L4", "Expected a valid L4 verdict")
    require(evidence["records_version"] == "674047e2f51d", "Record version mismatch")
    clusters = read_json((ROOT / "submission/clusters.json").read_bytes())
    require(set(clusters) == set(RECORDS) == set(evidence["instances"]), "Instance set mismatch")
    jobs = [(key, clusters[key], evidence["instances"][key]) for key in RECORDS]
    strong = 0
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as executor:
        for key, energy, nearest, norm, beat in executor.map(check_cluster, jobs):
            print(f"{key:8}  E {energy:.12f}  nearest {nearest:.12f}  gradient {norm:.5E}", flush=True)
            strong += beat
    score = (D(100) * strong + D(30) * (len(jobs) - strong)) / len(jobs)
    require(strong >= 3 and score == D(evidence["score"]), "Aggregate score mismatch")
    if args.checker:
        proc = subprocess.run([sys.executable, "-B", str(args.checker.resolve()), "submission"],
                              cwd=ROOT, text=True, capture_output=True, check=True)
        replay = read_json(proc.stdout.splitlines()[-1])
        for key in ("valid", "level", "milestone", "score", "records_version", "instances"):
            require(replay[key] == evidence[key], f"Replay mismatch for {key}")
    print(f"L4 verified. {strong} qualifying gains, {len(jobs)} instances, checker score {score}.")


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as exc:
        sys.exit(f"Verification failed. {exc}")
