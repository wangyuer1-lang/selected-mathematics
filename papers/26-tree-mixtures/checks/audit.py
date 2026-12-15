"""Independent exhaustive verification of the nine-vertex example.
This program reads only the CSV edge lists. No rank, deletion or
canonical code routine is imported from the generator.
"""
from pathlib import Path
from collections import Counter
from math import factorial
import csv
assert __debug__

def edge_lists():
    with Path(__file__).with_name('relation9.csv').open(encoding='utf-8')as fp:
        for v in csv.DictReader(fp):
            rows=[0]*9
            edges=[tuple(map(int,t.split('-')))for t in v['edges'].split()]
            assert len(set(edges))==len(edges)==8
            for i,j in edges:
                assert 0<=i<j<9
                rows[i]|=1<<j;rows[j]|=1<<i
            seen=1
            for _ in range(8):
                for i,r in enumerate(rows):
                    if seen>>i&1:seen|=r
            assert seen==511
            yield v['side'],int(v['tree_index']),rows
def words(rows):
    z=Counter()
    def extend(mask,w):
        f=mask^511
        if not f:z[w]+=1
        while f:
            t=f&-f;f-=t
            a=(rows[t.bit_length()-1]&mask).bit_count()
            extend(mask|t,(w<<4)+a)
    extend(0,0)
    return z
if __name__=='__main__':
    sides={'A':Counter(),'B':Counter()}
    allrecords=set()
    for tag,j,g in edge_lists():
        z=words(g)
        assert sum(z.values())==factorial(9)
        key=tuple(sorted(z.items()))
        assert key not in allrecords
        allrecords.add(key)
        sides[tag].update(z)
        print('Direct order enumeration',tag,j,'distinct words',len(z))
    assert len(allrecords)==12
    assert sides['A']==sides['B']
    assert sum(sides['A'].values())==6*factorial(9)
    print('Verified 12 distinct records. Both sums agree on',len(sides['A']),'words in their union.')
    print('Total orders enumerated',12*factorial(9))
