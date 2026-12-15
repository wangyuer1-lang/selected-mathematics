"""Verify the shift table, exact minors and auxiliary finite checks."""
import csv
from pathlib import Path
from toeplitz import run, require

if __name__ == "__main__":
    data = run()
    with Path(__file__).with_name("toeplitz.csv").open(encoding="utf8", newline="") as f:
        rows = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]
    require(rows == data["shift_table"], "shift table")
    print(len(rows), "shift tests, minimum excess", min(r["excess_over_d"] for r in rows))
    for key in ("HP_support", "HQ_support", "determinants", "recovered", "permutations_tested"):
        print(key, data[key])
