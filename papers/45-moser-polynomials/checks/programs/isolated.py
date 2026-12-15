"""Independent checks of the individual large exponents in the root calculation.
The Pascal scan here does not use a fixed-order recurrence in k.
"""
from pathlib import Path
from math import comb,gcd,isqrt
from csv import DictReader
import argparse
from cutoffs import B,bound,factors

table=Path("results/moser_cutoffs.csv")
out=Path("results/isolated.csv")

def prime(x):return x>1 and all(x%d for d in range(2,isqrt(x)+1))

def witness(s,k):
    for q in range(2*s+1,20000,2):
        if not prime(q):continue
        t=(k-1)%(q-1)
        if t<s or (t<2*s-1 and t%2==0):continue
        row=[(pow(j,t,q)*(1 if j%2 else -1))%q for j in range(s,0,-1)]
        seed=row.copy()
        vals=[]
        # At n the row lists F(n), Delta F(n), Delta^2 F(n), ...
        for n in range(q):
            if row[0]==0:break
            vals.append(row[0])
            row=[(u+v)%q for u,v in zip(row,row[1:]+[0])]
        if len(vals)==q:
            assert row==seed
            for n in [0,1,s-1,s,2*s,q-1]:
                assert sum(c*comb(n,i)for i,c in enumerate(seed))%q==vals[n]
            return q, t+1,len(set(vals)),min(vals),max(vals)
    raise ValueError((s,k))

def main(write):
    lines=['s,k,p,h,q,reduced_k,different_values,minimum,maximum']
    for row in DictReader(table.open(encoding='ascii')):
        s=int(row['s'])
        for k in map(int,row['extra_k'].split()):
            ps=[tuple(map(int,pair.split('^')))for pair in row['local_precisions'].split()]
            assert int(row['max_k_before_extras'])<k<=bound(s)+1
            p,h=next((p,h)for p,h in ps if B(s,p,h,k-1)==0)
            lines.append(','.join(map(str,[s,k,p,h,*witness(s,k)])))
            print(lines[-1],flush=True)
    body='\n'.join(lines)+'\n'
    if write:out.write_text(body,encoding='ascii',newline='\n')
    else:assert out.read_text(encoding='ascii')==body
    print('WROTE' if write else 'MATCH',len(lines)-1,'isolated indices')

if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--write',action='store_true')
    main(args.parse_args().write)
