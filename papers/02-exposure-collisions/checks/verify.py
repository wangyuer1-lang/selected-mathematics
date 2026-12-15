"""Run the finite checks. Python 3.11+, NetworkX 3.6.1 and a JDK."""
import subprocess
import sys
from pathlib import Path

if __name__ == "__main__":
    root = Path(__file__).parent.resolve()
    for script in ("switch/verify.py", "switch/regular.py", "switch/check_bipartite.py",
                   "switch/audit_graphs.py", "planar/checks/verify.py", "colours.py",
                   "obstruction.py", "small_orders.py"):
        print("--", script, flush=True)
        path = root / script
        subprocess.run([sys.executable, "-B", path.name], cwd=path.parent, check=True)
