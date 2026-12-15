"""Verify the prefix filtration, graph witnesses and all seven-vertex certificates."""
import csv
import subprocess
import sys
from pathlib import Path


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    base=Path(__file__).resolve().parent
    def rows(which):
        with (base/which).open(encoding='utf-8-sig',newline='') as f:
            return list(csv.reader(f))
    # The second rank calculation must actually use the projection proved by the first.
    full=rows("six/nine.csv")
    projection=[full[0]]+[r for r in full[1:] if int(r[0])==7]
    assert projection==rows("seven/nine7.csv")
    print("Cross-check: seven-vertex projection agrees on",len(projection)-1,"rows.",flush=True)
    for name in ["six/check.py","seven/check.py","seven/formulas.py","seven/audit.py"]:
        task=base/name
        print("--",name,flush=True)
        subprocess.run([sys.executable,"-B",task.name],cwd=task.parent,check=True)
    print("All finite checks passed.")

if __name__=='__main__':
    main()
