"""Recompute free-tree totals by rooted multisets and central dissymmetry."""
from pathlib import Path
from math import comb
import sys
assert __debug__
data = Path(__file__).with_name('large-marks.txt').read_text().splitlines()
N = 31
assert [int(line.split()[0]) for line in data] == list(range(4,N+1))
rooted, ways = [0], [1]+[0]*N
for size in range(1,N+1):
    rooted.append(ways[size-1])
    before=ways[:]
    for s in range(N+1):
        ways[s]=sum(comb(rooted[size]+j-1,j)*before[s-j*size]
                    for j in range(s//size+1))
for line in data:
    v=line.split()
    n,total=int(v[0]),int(v[2])
    pairs=sum(rooted[i]*rooted[n-i] for i in range(1,n))
    diag=rooted[n//2] if n%2==0 else 0
    assert (pairs-diag)%2==0
    assert rooted[n]-(pairs-diag)//2==total
print("Orders 4 to 31. All 28 totals confirmed by an independent count.")
print("Order 31:", total, "unrooted trees.")
