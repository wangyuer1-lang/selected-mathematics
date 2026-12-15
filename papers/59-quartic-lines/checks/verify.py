"""Reproduce paper 59 from a private copy of its inputs."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

BASE = Path(__file__).resolve().parent


def main():
    args = argparse.ArgumentParser(description=__doc__)
    mode = args.add_mutually_exclusive_group()
    mode.add_argument("--small", action="store_true",
                      help="also repeat the independent affine enumeration through q=199")
    mode.add_argument("--full", action="store_true",
                      help="repeat both Java computations, including all 621 projective searches")
    options = args.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    if options.full or options.small:
        if not shutil.which("java"):
            raise RuntimeError("The selected mode requires a 64-bit JDK 21 or later")
    cmd = [sys.executable, "-B", "-u"]
    subprocess.run(cmd + ["example73.py"], cwd=BASE, check=True)
    extra = [] if options.full else ["--small" if options.small else "--python-only"]
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw) / "project"
        shutil.copytree(BASE / "engine", tmp)
        subprocess.run(cmd + ["checks/quartic.py", *extra], cwd=tmp, check=True)
        for src in (BASE / "engine").rglob("*"):
            if src.is_file() and src.read_bytes() != (tmp / src.relative_to(BASE / "engine")).read_bytes():
                raise RuntimeError(f"Changed input file {src.name}")
    if options.full:
        print("PASS. Full search repeated.")
    elif options.small:
        print("PASS. Independent affine enumeration repeated. Projective search read from file.")
    else:
        print("PASS. Certificate audit only. Run --full for the complete enumeration.")


if __name__ == "__main__":
    main()
