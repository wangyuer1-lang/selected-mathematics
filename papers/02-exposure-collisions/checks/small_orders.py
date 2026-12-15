"""Exhaust the simple graphs through order ten. Pass --quick to stop at nine.

The orbit count is exact. The 16 evaluations on the pair of order 16
are diagnostic only. Complete equality is certified separately in paper 02.
"""
from pathlib import Path
import shutil
from collections import Counter
from fractions import Fraction
from math import factorial, gcd, prod
import subprocess
import tempfile
import sys

DATA = Path(__file__).resolve().parent / "switch"


def partitions(n, top):
    if not n:
        yield ()
    for j in range(min(top,n),0,-1):
        for p in partitions(n-j,j):
            yield (j,)+p


def graph_count(n):
    total = Fraction(0)
    for lengths in partitions(n,n):
        # Rotation orbits on pairs within and between permutation cycles.
        orbits = sum(j//2 for j in lengths)
        orbits += sum(gcd(a,b) for j,a in enumerate(lengths) for b in lengths[:j])
        stabilizer = prod(j**m*factorial(m) for j,m in Counter(lengths).items())
        total += Fraction(2**orbits,stabilizer)
    assert total.denominator==1
    return int(total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] not in ([],["--quick"]):
        raise SystemExit("Usage: python small_orders.py [--quick]")
    with tempfile.TemporaryDirectory() as tmp:
        name="WordAudit.java"
        shutil.copyfile(Path(__file__).with_name(name),Path(tmp)/name)
        for graph in ("G.edges","H.edges"):
            shutil.copyfile(DATA/graph,Path(tmp)/graph)
        cmd=["java","-Xmx220m","-XX:ActiveProcessorCount=1",name,
             "G.edges","H.edges"]
        if "--quick" not in sys.argv:
            cmd.append("--ten")
        run=subprocess.run(cmd,cwd=tmp,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                           creationflags=getattr(subprocess,"BELOW_NORMAL_PRIORITY_CLASS",0))
        if run.returncode:
            raise RuntimeError(run.stderr.decode("utf8", "replace"))
    totals, comparisons, pairs = [], 0, []
    for line in run.stdout.decode("ascii").splitlines():
        if line.startswith("ROW "):
            _,n,tests,keys = line.split()
            assert int(n)==len(totals)+1
            expected=graph_count(int(n))
            assert int(keys)==expected,(n,keys,expected)
            print("n",n,"evaluated",tests,"distinct values",keys,"orbit count",expected)
            totals.append(expected)
            comparisons+=int(tests)
        elif line.startswith("HALF "):
            _,n,tests,keys = line.split()
            assert n=="10" and len(totals)==9
            expected=graph_count(10)
            assert 2*int(keys)==expected,(n,keys,expected)
            print("n",n,"evaluated",tests,"distinct keys up to 22 edges",keys,"including complements",expected)
            totals.append(expected)
            comparisons+=int(tests)
        elif line.startswith("PAIR "):
            _,i,k=line.split()
            assert int(i)==len(pairs)
            pairs.append(int(k))
    end=10 if "--quick" not in sys.argv else 9
    assert len(totals)==end and len(pairs)==16 and len(set(pairs))==16
    print(f"PASS through {end}:",sum(totals),"unlabelled graphs over all positive orders,",comparisons,"evaluations")
    print("16 graph-pair evaluations agree at order 16 (diagnostic only)")
