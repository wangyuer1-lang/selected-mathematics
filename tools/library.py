"""Read the catalogue, check files, typeset copies, or replay theorem checks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build"
MANIFEST = ROOT / "SHA256SUMS"


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(ids):
    files = json.loads((ROOT / "catalogue.json").read_text("utf8"))["papers"]
    by_id = {item["id"]: item for item in files}
    if len(by_id) != len(files):
        raise ValueError("duplicate paper number")
    chosen = [s.upper().removeprefix("P").zfill(2) for s in ids] or list(by_id)
    unknown = set(chosen) - set(by_id)
    if unknown:
        raise ValueError("unknown paper number " + ", ".join(sorted(unknown)))
    for n in chosen:
        item = by_id[n]
        d = (ROOT / item["dir"]).resolve()
        if d.parent != ROOT / "papers" or not d.name.startswith(n + "-"):
            raise ValueError("invalid paper directory")
        yield item, d


def audit():
    failures = []
    seen = set()
    for line in MANIFEST.read_text("utf8").splitlines():
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or name in seen:
            raise ValueError("unsafe or duplicate path in manifest")
        seen.add(name)
        if not path.is_file() or digest(path) != expected:
            failures.append(name)
    count = 0
    for paper, d in rows([]):
        for name in ("paper.pdf", "source/main.tex", "README.md", "citation.bib",
                     "checks/verify.py", "checks/results.txt"):
            p = d / name
            if p.relative_to(ROOT).as_posix() not in seen:
                failures.append(str(p) + " missing from manifest")
        s = (d / "source/main.tex").read_text("utf-8-sig")
        if re.findall(r"(?m)^\\author\{([^{}]+)\}", s) != ["Yue Wang"]:
            failures.append(d.name + " author")
        if s.count(r"\begin{document}") != 1 or s.count(r"\end{document}") != 1:
            failures.append(d.name + " source boundaries")
        if not (r"\begin{abstract}" in s and r"\begin{thebibliography}" in s):
            failures.append(d.name + " front or back matter")
        if r"\usepackage[amsmath]{e-jc}" in s and not (d / "source/e-jc.sty").exists():
            failures.append(d.name + " missing style")
        if paper["sha256"] != digest(d / "paper.pdf"):
            failures.append(d.name + " PDF hash")
        if paper.get("doi"):
            record = json.loads((d / "record.json").read_text("utf8"))
            if record["doi"] != paper["doi"] or record["sha256"] != paper["sha256"]:
                failures.append(d.name + " archive record")
        count += 1
    if failures:
        raise ValueError("\n".join(failures))
    print("PASS", count, "papers,", len(seen), "recorded files")


def build(paper, d):
    pdflatex = shutil.which("pdflatex")
    if not pdflatex:
        raise RuntimeError("pdflatex is required for typesetting")
    dst = OUT / d.name
    dst.mkdir(parents=True, exist_ok=True)
    cmd = [pdflatex, "-no-shell-escape", "-interaction=nonstopmode",
           "-halt-on-error", "-file-line-error", "-output-directory=" + str(dst),
           "main.tex"]
    if "miktex" in pdflatex.lower():
        cmd.insert(1, "-disable-installer")
    for _ in range(3):
        run = subprocess.run(cmd, cwd=d / "source", stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT)
        log = run.stdout.decode("utf8", errors="replace")
        if run.returncode:
            raise RuntimeError(log[-1500:])
    if re.search(r"undefined (?:references|citations)|multiply defined|"
                 r"Rerun to get cross-references right|There were undefined", log, re.I):
        raise RuntimeError("inspect " + str(dst / "main.log"))
    if not (dst / "main.pdf").is_file():
        raise RuntimeError("missing typeset PDF")
    print("PASS", d.name, "typeset", str((dst / "main.pdf").relative_to(ROOT)))


def check(paper, d):
    # The run always uses an isolated copy, including the input certificates.
    dst = OUT / d.name
    dst.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        c = Path(tmp) / "checks"
        shutil.copytree(d / "checks", c)
        shutil.copytree(d / "source", c.parent / "source")
        env = dict(os.environ, PYTHONUTF8="1", PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1",
                   PYTHONOPTIMIZE="", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1")
        run = subprocess.run([sys.executable, "-B", "verify.py"], cwd=c, env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    path = dst / "replay.txt"
    path.write_bytes(run.stdout)
    if run.returncode:
        raise RuntimeError("check failed, inspect " + str(path))
    print("PASS", d.name, "checked", str(path.relative_to(ROOT)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=["list", "audit", "build", "check"])
    p.add_argument("ids", nargs="*", help="paper numbers such as 01 13 (default all)")
    args = p.parse_args()
    if args.command == "audit":
        if args.ids:
            p.error("audit covers the entire catalogue")
        audit()
        return
    for paper, d in rows(args.ids):
        if args.command == "list":
            print(paper["id"], paper["title"], "-", paper["pages"], "pp.")
        else:
            print("Starting", d.name, flush=True)
            (build if args.command == "build" else check)(paper, d)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
