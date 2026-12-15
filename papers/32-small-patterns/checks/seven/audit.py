"""Independent checks of the labelled atlas, formulas and witness differences.
Only the CSV data, Python and its standard library are used.
"""
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import combinations,permutations
from array import array
import csv
import sys

BASE=Path(__file__).resolve().parent
def rows(fn):
    with (BASE/fn).open(encoding='utf-8-sig')as f:
        yield from csv.DictReader(f)
def edge_set(s):
    return {tuple(map(int,p.split('-'))) for p in s.split()}
def mask(i,j):
    if j<i:i,j=j,i
    return 1<<(j*(j-1)//2+i)

def atlas():
    labels=array('i',[-1])*(1<<21)
    R=list(rows('induced7.csv'))
    formula=defaultdict(dict)
    tests=defaultdict(list)
    for r in rows('read7.csv'):
        w=int(r['word'],8)
        a=Fraction(int(r['numerator']),int(r['denominator']))
        t=int(r['mask'])
        assert t not in formula[w]
        formula[w][t]=a
        tests[w].append((t,a))
    moves=[]
    for p in permutations(range(7)):
        moves.append([mask(p[i],p[j])for j in range(7) for i in range(j)])
    def word(h):
        w=0
        for j in range(1,7):
            w=8*w+((h>>(j*(j-1)//2))&((1<<j)-1)).bit_count()
        return w
    for r in R:
        code=int(r['mask'])
        assert code==sum(mask(i,j)for i,j in edge_set(r['edge_list']))
        pos=[i for i in range(21)if code>>i&1]
        dist=Counter()
        for move in moves:
            t=sum(move[i] for i in pos)
            if labels[t]<0:labels[t]=code
            assert labels[t]==code
            dist[word(t)]+=1
        z=Counter()
        for w,c in dist.items():
            for j,v in tests[w]:z[j]+=c*v
        want={code:1} if r['status']=='READ7' else {}
        assert {k:v for k,v in z.items() if v}==want
    assert len(R)==1044 and -1 not in labels
    print('Independent search: all 2^21 labelled graphs and all 5040 orders on each of 1044 representatives.')
    return labels
pairs7=[(i,j) for j in range(7) for i in range(j)]
def counts(row,labels,all_selections):
    n=int(row['n'])
    edges=edge_set(row['edges'])
    assert all(0<=i<j<n for i,j in edges)and len(edges)==int(row['m'])
    adj=[[mask(0,1) if (i,j)in edges else 0 for j in range(n)] for i in range(n)]
    def typ(p):
        return labels[sum(adj[p[i]][p[j]]<<k for k,(i,j) in enumerate(pairs7))]
    if all_selections:
        return Counter(typ(u)for u in combinations(range(n),7))
    # The other selections cancel by the sign test on proper restrictions.
    C=Counter(typ((0,1,2,3)+u) for u in combinations(range(4,n),3))
    if row['pair'].startswith('M'):
        for P in combinations(range(4),3):
            C.update(typ(P+(4,)+u)for u in combinations(range(5,n),3))
    return C

def audit():
    labels=atlas()
    for fn in ('examples.csv','pairs.csv'):
        full=fn=='examples.csv'
        saved={}
        if full:
            for r in rows('example-counts.csv'):
                v=int(r['N_G'])-int(r['N_H'])
                if v:saved[r['pair'],int(r['mask'])]=v
        else:
            for r in rows('differences.csv'):
                for t,z in r.items():
                    if t not in ('mask','edges') and int(z):
                        saved[t,int(r['mask'])]=int(z)
        raw={}
        for r in rows(fn):
            tag=r['pair'];a=counts(r,labels,full)
            if r['side']=='G':raw[tag]=a
            else:
                if full:
                    for entry in rows('example-counts.csv'):
                        if entry['pair']==tag:
                            i=int(entry['mask'])
                            assert (raw[tag][i],a[i])==(int(entry['N_G']),int(entry['N_H']))
                raw[tag].subtract(a)
        actual={(tag,i):v for tag,c in raw.items() for i,v in c.items() if v}
        assert actual==saved
        print(fn,'direct signed counts checked on',len(raw),'pairs,',len(actual),'nonzero entries.')
    # Check the non-induced example by independent injective enumeration.
    def embeddings(E,F,n):
        N=[{i for i in range(n)if (min(i,j),max(i,j))in E}for j in range(n)]
        order=sorted(range(7),key=lambda i:-sum(i in z for z in F))
        earlier=[]
        for a,i in enumerate(order):
            earlier.append([b for b,j in enumerate(order[:a]) if (min(i,j),max(i,j)) in F])
        def count(u):
            if len(u)==7:return 1
            cand=set(range(n))-set(u)
            for b in earlier[len(u)]:cand&=N[u[b]]
            return sum(count(u+[i])for i in cand)
        return count([])
    H=edge_set('0-4 1-5 1-6 2-5 2-6 3-4 3-6 4-5 5-6')
    a=embeddings(H,H,7)
    z=[embeddings(edge_set(r['edges']),H,16) for r in rows('examples.csv') if r['pair']=='16']
    print('Injective counts',z,'automorphisms',a)
    assert z==[2788*a,2796*a]
    print('Independent checks passed.')
if __name__=='__main__':
    if not __debug__:sys.exit('Keep assertions enabled.')
    audit()
