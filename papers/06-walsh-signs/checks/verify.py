"""Recompute the entire distribution and compare with the paper's two CSV files."""
import csv
from pathlib import Path
from onesign import run, require


def check_rows(name, rows):
    with Path(__file__).with_name(name).open(encoding="utf8", newline="") as f:
        saved = list(csv.DictReader(f))
    calc = [{k: str(v) for k, v in row.items()} for row in rows]
    require(saved == calc, (name, "mismatch"))
    print(name, len(saved), "rows verified")


if __name__ == "__main__":
    out = run()
    rows = []
    for n, stats in out["exact"].items():
        for law in stats["laws"]:
            for size, mass in law["output_fibre_counts"].items():
                rows.append({"N": n, "first": law["first"], "fibre_size": size,
                             "such_outputs": mass, "such_inputs": size*mass})
    check_rows("walsh_fibres.csv", rows)
    check_rows("walsh_samples.csv", out["roundtrips"])
    for law in out["exact"][32]["laws"]:
        print("n = 32", law["first"], "outputs", law["outputs"], "singleton inputs",
              law["unique_inputs"], "largest fibre", law["largest_fibre"])
    split = out["independent_split"]
    require((split["first_half_candidates"], split["second_half_candidates"],
             split["fibre"]) == (136, 141, 4), "split calculation")
    print("Punctured input masks", *split["input_masks"])
