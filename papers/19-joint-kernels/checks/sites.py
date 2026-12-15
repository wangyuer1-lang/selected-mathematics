"""Exact linear algebra and the noncrossing matching basis."""
from pathlib import Path

from itertools import combinations, product

from math import comb, gcd

from fractions import Fraction

from collections import defaultdict

from hashlib import sha256

import json, sys

def nc(items):
    if not items:
        yield ()
        return
    for j in range(1,len(items),2):
        for u in nc(items[1:j]):
            for v in nc(items[j+1:]):
                yield ((items[0],items[j]),)+u+v

def matching_rows(n):
    rows=[]
    for M in nc(tuple(range(n))):
        v={}
        for bits in product((0,1),repeat=n//2):
            I=sum(1<<e[b] for b,e in zip(bits,M))
            v[I]=(-1)**sum(bits)
        rows.append(v)
    return rows

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def qrank(rows,omega=False):
    """Ranks over Q or Q[omega], via restriction of scalars."""
    piv={}
    for row in rows:
        pack=(dict(row),)
        if omega:
            pack=({j:y for i,(b,c)in row.items() for j,y in ((2*i,b),(2*i+1,-c)) if y},
                  {j:y for i,(b,c)in row.items() for j,y in ((2*i,c),(2*i+1,b-c)) if y})
        for v in pack:
            while v:
                j=min(v)
                if j not in piv:
                    piv[j]=v
                    break
                p=piv[j];b=v[j];a=p[j]
                v={k:a*x for k,x in v.items()}
                for i,x in p.items():
                    r=v.get(i,0)-b*x
                    if r:v[i]=r
                    else:v.pop(i,None)
                g=gcd(*v.values())
                if g>1:v={k:w//g for k,w in v.items()}
    if omega:assert len(piv)%2==0
    return len(piv)//(1+omega)

def pair_rank(labels,omega=False):
    n=len(labels);k=n//2-1
    cols={sum(1<<i for i in J):j for j,J in enumerate(combinations(range(n),k))}
    def gen():
        for I in combinations(range(n),k+2):
            v={}
            M=sum(1<<i for i in I)
            for i,j in combinations(I,2):
                p=add(labels[i],labels[j])if omega else labels[i]+labels[j]
                if p!=(zero if omega else 0):v[cols[M^(1<<i)^(1<<j)]]=p
            yield v
    return qrank(gen(),omega)

def delta(n,j):
    return comb(n,j)-(comb(n,j-1)if j else 0)
