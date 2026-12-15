"""Verify the archived v1.0.1 supplement without modifying the originals."""
import sys
import shutil
import tempfile
import subprocess
from pathlib import Path

if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)/"certificates"
        shutil.copytree(Path(__file__).resolve().parent/"certificates", root)
        for task in ("verify_manifest.py", "verify.py", "verify_manifest.py"):
            subprocess.run([sys.executable, "-B", task], cwd=root, check=True)
