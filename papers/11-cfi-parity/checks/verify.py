"""Recompute the v1.0.0 release in a temporary directory, preserving every hash."""
import sys
import shutil
import tempfile
import subprocess
from pathlib import Path
import json

if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)/"certificates"
        shutil.copytree(Path(__file__).resolve().parent/"certificates", root)
        cmd = [sys.executable, "-B", "run_all.py"]
        runner = subprocess.run(cmd, cwd=root, text=True, stdout=subprocess.PIPE)
        out = root/"run_results"
        if runner.returncode:
            print(runner.stdout)
            for f in out.glob("*.log"):
                print(f.name, f.read_text(encoding="utf-8")[-700:])
            raise SystemExit(runner.returncode)
        result = json.loads((out/"summary.json").read_text(encoding="utf-8"))
        assert result["manifest_verified"] and result["all_passed"]
        for entry in result["jobs"]:
            print(entry["script"], "PASS")
        print("Release hashes and independent calculations agree.")
