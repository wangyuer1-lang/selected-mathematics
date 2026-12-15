"""Run the finite checks. Requires Python 3.10+."""
import sys
import subprocess
from pathlib import Path

if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    for task in ['many.py', 'two_cuts.py', 'thresholds.py', 'positive.py']:
        print("--", task, flush=True)
        subprocess.run([sys.executable, "-B", task], cwd=root, check=True)
