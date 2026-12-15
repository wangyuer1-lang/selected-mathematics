"""Independent small cases plus the larger exact Java enumeration."""
from pathlib import Path
from itertools import product, combinations
from collections import Counter, defaultdict
from math import comb
from subprocess import check_output

def check(v):
    if not v:
        raise ArithmeticError('check failed')

def corr(x,y):
    n=len(x)
    return tuple(sum(u*y[(i+t)%n] for i,u in enumerate(x)) for t in range(n))

def rec(x):
    w=x+x
    return tuple(tuple(sorted(sum(w[i:i+l]) for i in range(len(x))))
                 for l in range(1,len(x)+1))

def canon(x):
    return min(v[j:]+v[:j] for v in (x,x[::-1])for j in range(len(x)))

def substitute(b):
    return tuple(a for t in b for a in (t,1-t))

def small(p):
    lists=defaultdict(list)
    for b in product((0,1),repeat=p):
        lists[corr(b,b)].append(b)
    keyed={}
    observed=defaultdict(set)
    for key,options in lists.items():
        reports={rec(substitute(b)) for b in options}
        check(len(reports)==1)
        if 0<key[0]<p/2:
            report=reports.pop()
            check(report not in keyed)
            keyed[report]=key
            classes={canon(substitute(b)) for b in options}
            check(len(classes)*p==len(options))
            for w in classes:observed[report].add(w)
    if p<=7:
        brute=defaultdict(set)
        for C in combinations(range(2*p),p):
            w=tuple(int(i in C)for i in range(2*p))
            rr=rec(w)
            if max(2*row[-1]-j for j,row in enumerate(rr,1))==2:
                brute[rr].add(canon(w))
        check(observed==brute)
    print('p',p,'binary pair lists',len(lists),'B',max(map(len,lists.values())),
          'range-two records',len(observed),'maximum classes',max(map(len,observed.values())))

def cross(d,q):
    records={}
    for word in product((0,1),repeat=2*d):
        rows=[word[:d],word[d:]]
        folded=tuple(rows[j%q][j%d] if j%q<2 else 0 for j in range(d*q))
        key=tuple(corr(a,b)for a in rows for b in rows)
        cc=corr(folded,folded)
        for a in range(q*d):
            exact=sum(key[2*i+((i+a)%q)][a%d] for i in range(2) if (i+a)%q<2)
            check(cc[a]==exact)
        check(records.setdefault(key,cc)==cc)
    print('d,q',d,q,'cross records',len(records),'labelled arrays',4**d)
if __name__=='__main__':
    for p in (3,5,7,11):small(p)
    for d,q in ((4,5),(6,7)):cross(d,q)
    import tempfile, shutil
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copyfile(Path(__file__).with_name("Rings.java"),Path(tmp)/'Rings.java')
        s=check_output(['java','-Xmx512m','-XX:ActiveProcessorCount=1','Rings.java'],cwd=tmp,text=True)
    print('p, words, dihedral classes, reports, B(p), maximum by range from 1 to p')
    print(s.strip())
    expected=[(3,3,3,3,[1,1,1]),(5,16,16,5,[1]*5),(7,133,132,14,[1,2]+[1]*5),
              (11,16159,16125,22,[1,2,2]+[1]*8),(13,200474,200324,52,[1,4,2,2]+[1]*9)]
    for line,(p,n,m,b,arr) in zip(s.splitlines()[:5],expected,strict=True):
        check(line==' '.join(map(str,(p,comb(2*p,p),n,m,b,arr))))
    check(s.splitlines()[5:]==['B(17) = 68','B(19) = 76','B(23) = 138'])
    print('PASS. Finite checks only.')
