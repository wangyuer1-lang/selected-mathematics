"""Replay both integer censuses, verify printed scores and the fifth-order example.
Run with Python 3.10+ and a JDK 17+ on PATH. No packages or network required.
"""
from collections import Counter
from itertools import product, combinations
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent

def demand(x):
    if not x:
        raise ArithmeticError('certificate disagreement')

def degree(values):
    # Coefficients in ordinary 0/1 variables by Boolean-lattice inversion.
    a=list(values)
    for j in range(5):
        for m in range(32):
            if (m>>j)&1:
                a[m]-=a[m^(1<<j)]
    return max((i.bit_count() for i,c in enumerate(a) if c),default=-1)

def print_check():
    colors=[s.split() for s in (HERE/'colors.txt').read_text().splitlines()]
    cards=[s.split() for s in (HERE/'cards.txt').read_text().splitlines()]
    source=(HERE.parent/'source/main.tex').read_text(encoding='utf-8')
    demand(len(colors)==7 and len(cards)==27)
    for q,(a,b) in enumerate(colors):
        demand(all(len(w)==32 and set(w)<={'0','1','2'} for w in (a,b)))
        demand(str(q)+r'&\texttt{'+a+r'}&\texttt{'+b+r'}\\' in source)
        for i in '012':
            demand(degree([int(x==i) for x in a])<=4)
            demand(degree([(y==i)-(x==i) for x,y in zip(a,b)])<=3)
    hist=Counter()
    for t,*rest in cards:
        a,b=colors[int(t)]
        expected=int(rest.pop())
        demand(' '.join([t,*rest,str(expected)]) in ' '.join(source.split()))
        demand(len(rest)==3 and len(set(map(len,rest)))==1)
        total=sum(2*(b[int(x,32)]==str(i))-(a[int(x,32)]==str(i))
                  for i,w in enumerate(rest) for x in w)
        demand(expected==total and total>=36)
        hist[total]+=1
    print('Source and text agree. Boolean inversion passes for all seven pairs.')
    print('27 witness scores',sorted(hist.items()))

def example():
    # On filling one block test there are 3**6 specifications.
    # Exhaust the local possibilities, then convolve three times.
    def block(a,s):
        return tuple((s+u+(a==j))%2 for j in range(3) for u in range(2))
    trip=Counter()
    for q in product([-1,0,1],repeat=6):
        c=tuple(sum(all(y==-1 or x==y for x,y in zip(block(a,s),q))
                    for s in (0,1)) for a in range(3))
        demand(len(set(c))<=2)
        trip[(sum(x!=-1 for x in q),c)]+=1
    full=Counter({(0,(1,0,0)):1})
    for _ in range(3):
        new=Counter()
        for (d,x),r in full.items():
            for (e,y),t in trip.items():
                z=tuple(sum(x[i]*y[(j-i)%3] for i in range(3)) for j in range(3))
                new[(d+e,z)]+=r*t
        full=new
    demand(sum(full.values())==3**18)
    demand(all(len(set(c))<=2 and (k>5 or len(set(c))==1) for k,c in full))
    demand(full[0,(72,72,72)]==1 and full[6,(1,0,0)]>0 and full[6,(0,1,0)]>0)
    words=[set() for _ in range(3)]
    for digits in product(range(3),repeat=3):
        for flips in product(range(2),repeat=3):
            words[sum(digits)%3].add(sum((block(*p) for p in zip(digits,flips)),()))
    demand(all(len(h)==72 for h in words) and len(set.union(*words))==216)
    print('Order 5. Unique words',list(map(len,words)),'total tests',sum(full.values()),
          'nonconstant tests',sum(n for (_,c),n in full.items() if len(set(c))>1))

expected={
    'Sections':[
        (6,5,273,343,6,2),(7,5,2882,3970,15,0),(7,6,19867,25074,30,0),
        (8,5,16524,25486,60,420),(8,6,271787,391871,240,185932),
        (8,7,3667178,4607313,480,6498432)],
    'Distance':[
        (6,5,292,364,6,2),(7,5,2906,3971,15,0),(7,6,20124,25109,30,0),
        (8,5,16545,25484,60,420),(8,6,272645,391711,240,185932),
        (8,7,3674091,4598720,480,6498288)]}

def run():
    with TemporaryDirectory(prefix='h05-check-') as folder:
        subprocess.run(['javac','-encoding','UTF-8','-d',folder,'Cards.java',
                        'Sections.java','Distance.java'],cwd=HERE,check=True)
        for kind in expected:
            print(kind,'columns are size, rank, families, prefix tables, largest family, triples')
            lines=[]
            for m in (6,7,8):
                raw=subprocess.check_output(['java','-XX:ActiveProcessorCount=1','-cp',folder,'-Xmx512m',f'-Dm={m}',kind],
                                            cwd=HERE,text=True)
                intro,heading,*data=raw.splitlines()
                demand('31300 distinct signed images' in intro)
                if m==6:
                    print(intro)
                for row in data:
                    print(row)
                    lines.append(tuple(map(int,row.split())))
            demand(lines==expected[kind])
            print('Covered',sum(d[-1]for d in lines),'triples')
    print('PASS. Both censuses and the separate score checks agree with the paper.')

if __name__=='__main__':
    print_check()
    example()
    run()
