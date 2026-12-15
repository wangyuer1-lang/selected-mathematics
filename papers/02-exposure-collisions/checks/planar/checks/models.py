"""Recreate the five graph pairs. Labels start at 1 in the edge lists."""
from itertools import combinations, permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
T = (1, 2, 3, 4)
FACES = ((1, 2, 3), (1, 4, 2), (1, 3, 4), (2, 4, 3))
PATHS = {"G": (1, 2, 3, 4), "H": (2, 1, 3, 4)}
# n, m, maximum degree, cycle rank, girth, vertex connectivity
EXPECTED = {"A": (32, 51, 8, 20, 4, 2), "B": (32, 87, 14, 56, 3, 3),
            "C": (40, 63, 5, 24, 3, 2), "D": (44, 63, 5, 20, 5, 2),
            "E": (52, 63, 5, 12, 6, 1)}

def ensure(statement, explanation):
    if not statement:
        raise AssertionError(explanation)

def edge(u, v):
    ensure(u != v, "loop")
    return (min(u,v), max(u,v))

def chain(seq):
    return {edge(i,j) for i,j in zip(seq, seq[1:])}

def even(p):
    return sum(a>b for a,b in combinations(p,2)) % 2 == 0

def base(label):
    """Return edges, semantic vertex names and elimination order."""
    if label not in EXPECTED:
        raise ValueError(label)
    ids = {("T",i): i for i in T}
    edges = set()
    for f, triple in enumerate(FACES):
        miss = next(i for i in T if i not in triple)
        if label in "ABD":
            h = ids["h",miss] = 5+f
        for j,i in enumerate(triple):
            v = triple[(j+1)%3]
            k = 3*f+j
            if label in "AB":
                p,q = i,v
                y0 = 9
            else:
                p0 = 33 if label == "D" else 5
                p = ids["p",miss,i] = p0+k
                q = p0+3*f+(j+1)%3
                y0 = 9 if label == "D" else 17
                edges.add(edge(i,p))
            y = ids["y",miss,i] = y0+k
            z = ids["z",miss,i] = y+12
            if label == "C":
                edges |= chain([p,y,q]) | chain([p,z,y])
            else:
                edges |= chain([p,y,z,q])
            if label in "ABD":
                edges.add(edge(h,y))
            if label == "B":
                edges |= {edge(h,i), edge(y,v), edge(h,z)}
            if label == "E":
                leaf = ids["l",miss,i] = 41+k
                edges.add(edge(y,leaf))
    order = [n for typ in ("l","z","y","h","p","T") for name,n in ids.items() if name[0]==typ]
    ensure(sorted(order)==list(range(1,EXPECTED[label][0]+1)), "numbering")
    return edges, ids, order

def lift(ids, perm):
    sub = dict(zip(T,perm))
    return {v:ids[(name[0],)+tuple(sub[x] for x in name[1:])] for name,v in ids.items()}

def mapped(edges, perm):
    return {edge(perm[a],perm[b]) for a,b in edges}

def make(label, side, length=1):
    """Only base edges are stretched. Final terminal edges have length one."""
    ensure(isinstance(length,int) and length>=1, "positive integral length")
    E,ids,order = base(label)
    out = set()
    k = len(ids)+1
    for a,b in sorted(E):
        out |= chain([a,*range(k,k+length-1),b])
        k += length-1
    return out | chain(PATHS[side]), list(range(len(ids)+1,k))+order

def text_edges(E):
    return "".join(f"{u} {v}\n" for u,v in sorted(E))

def read_edges(path):
    rows = [tuple(map(int,s.split())) for s in path.read_text(encoding="utf-8-sig").splitlines() if s.strip()]
    out = {edge(*r) for r in rows}
    ensure(len(rows)==len(out), "duplicate edge")
    return out

def write_new(path, contents):
    """Create missing data only. Refuse to overwrite a divergent copy."""
    if path.exists():
        ensure(path.read_text(encoding="utf-8")==contents, f"differs: {path}")
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            f.write(contents)

if __name__=="__main__":
    for label in EXPECTED:
        for side in PATHS:
            E,_ = make(label,side)
            write_new(ROOT/"data"/f"{label}_{side}.edges",text_edges(E))
    print("Ten edge lists generated or matched.")
