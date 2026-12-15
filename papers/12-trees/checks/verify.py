"""Replay the integrated tree checks in a fresh scratch copy. Standard library."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


if __name__ == "__main__":
    base = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td)/"code"
        shutil.copytree(base/"code", dest)
        env = dict(os.environ, PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
        # Use at most two concurrent jobs while retaining all tested cases.
        process = subprocess.run(
            [sys.executable, "-B", "-c",
             "import reproduce; "
             "original = reproduce.ThreadPoolExecutor; "
             "reproduce.ThreadPoolExecutor = lambda **kw: original(max_workers=2); "
             "reproduce.main()"], cwd=dest, env=env, capture_output=True)
        if process.returncode:
            print(process.stdout.decode("utf-8", errors="replace"))
            print(process.stderr.decode("utf-8", errors="replace"))
            for p in (dest/"output").glob("*.txt"):
                msg = p.read_text(encoding="utf8", errors="replace")
                if "Traceback" in msg:
                    print(p.name, msg[-500:])
            raise SystemExit(process.returncode)
        report = json.loads((dest/"output/reproduction_report.json").read_text(encoding="utf8"))
        assert report["all_passed"]
        with (dest/"claims_map.csv").open(encoding="utf-8-sig",newline="") as f:
            rows = list(csv.reader(f))[1:]
        assert len(rows) == report["mapped_assertions"]
        assert all(line[-1] == "YES" for line in rows)
        print("Integrated checks passed,", len(report["jobs"]), "tasks,", len(rows), "comparisons")
        for line in rows:
            print(line[1], line[-1])
