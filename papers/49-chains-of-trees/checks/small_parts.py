"""Independent counts of vertex sets and two disjoint connected sets.

For an ordered pair (X,Y) retain |X|, |Y| and the size of the union of
their two edge boundaries. This suffices to recover all cut numbers.
"""
from collections import Counter
from math import comb


def material(r, k):
    a, b = ((), ()), (((),),)
    for _ in range(k-1):
        a, b = a+(b,), b+(a,)
    # Construct the two halves separately.
    graph = []
    def vertex(parent=None):
        here = len(graph)
        graph.append([])
        if parent is not None:
            graph[parent].append(here)
            graph[here].append(parent)
        return here
    def grow(v, children):
        for z in children:
            grow(vertex(v), z)
    def arm(c, children):
        for _ in range(r-1):
            c = vertex(c)
        grow(c, children)
        return c
    c = vertex()
    other = vertex(c)
    a1, b1 = arm(c, a), arm(c, b)
    a2 = arm(other, a)
    arm(other, b)
    size = len(graph)
    assert size == 4*r-6+12*2**(k-1)
    def word(left, right):
        g = [[v+i*size for v in nbrs] for i in range(4) for nbrs in graph]
        for part, site in enumerate((left, right, a1)):
            v, w = part*size+b1, (part+1)*size+site
            g[v].append(w)
            g[w].append(v)
        return g
    return word(a1,a2), word(a2,a1)


def subsets(g):
    def visit(v, parent):
        d = [Counter({(0,0,0):1}),Counter({(1,0,0):1})]
        for w in g[v]:
            if w == parent:
                continue
            child = visit(w,v)
            for color in range(2):
                out = Counter()
                for other in range(2):
                    same = int(color == other == 1)
                    outside = int(color == other == 0)
                    for (i,a,b),p in d[color].items():
                        for (j,c,e),q in child[other].items():
                            out[i+j,a+c+same,b+e+outside] += p*q
                d[color] = out
        return d
    total = sum(visit(0,-1),Counter())
    assert sum(total.values()) == 2**len(g)
    return total


def pairs(g, r):
    # color 0 is unmarked, 1 denotes X, 2 denotes Y.
    def visit(v, parent):
        d = Counter({(0,0,0,0,0):1,(1,1,1,0,0):1,(2,2,0,1,0):1})
        for w in g[v]:
            if w == parent:
                continue
            child = visit(w,v)
            out = Counter()
            for (a,u,i,j,b),p in d.items():
                for (c,h,l,m,z),q in child.items():
                    if j+m > r or (u & h) != (a if a==c else 0):
                        continue
                    out[a,u|h,i+l,j+m,b+z+(a!=c)] += p*q
            d = out
        return d
    total = Counter()
    for (_,m,p,j,b),u in visit(0,-1).items():
        if m == 3:
            total[p,j,b] += u
    return total


def at(table, n, p, j, cuts):
    return sum(u*comb(n+1-p-j-b,cuts-b) for (x,y,b),u in table.items()
               if x==p and y==j and b <= cuts)


if __name__ == "__main__":
    for r,k in [(2,1),(3,1),(2,2),(3,2)]:
        g,h = material(r,k)
        n = len(g)
        profile = subsets(g)
        assert profile == subsets(h)
        f,a = pairs(g,r),pairs(h,r)
        assert all(f[p,j,b]==a[p,j,b] for p,j,b in f.keys()|a.keys() if j<r)
        m = n*5//8
        x,y = (at(t,n,m,r,k+2) for t in (f,a))
        assert y==x+1
        assert all(f[p,j,b]==a[p,j,b] for p,j,b in f.keys()|a.keys() if p>m)
        print(n, len(profile), "subset types; all second sizes below", r,
              "match; distinguished counts",x,y,flush=True)
