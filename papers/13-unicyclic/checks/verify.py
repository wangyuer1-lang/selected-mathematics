"""Run every finite certificate in order. Python 3.11+ with NumPy.

Scripts in separate folders have different imports with shared module names.
Each runs in its own interpreter. No assertions may be disabled.
"""
from pathlib import Path
import os
import subprocess
import sys

BATCHES = {
    "cycles": ["check_cycles", "check_branches"],
    "odd_even": ["check_path", "check_blocks", "check_gaps", "check_arm", "check_cycles"],
    "unicyclic": ["example_1050", "block_tests", "local_tests", "arm_tags", "arm_claw",
                  "arm_finish", "joint_base", "joint_tags", "joint_profiles",
                  "joint_arm", "joint_series", "count_trees"]
}

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    root = Path(__file__).resolve().parent
    env = dict(os.environ, PYTHONUTF8="1", PYTHONHASHSEED="0",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    print("-- short.py", flush=True)
    subprocess.run([sys.executable, "-B", "short.py"], cwd=root, check=True, env=env)
    total = 1
    for folder, scripts in BATCHES.items():
        for name in scripts:
            print("--", folder+"/"+name+".py", flush=True)
            subprocess.run([sys.executable, "-B", name+".py"], cwd=root/folder,
                           check=True, env=env)
            total += 1
    print(total, "independent executions completed")
