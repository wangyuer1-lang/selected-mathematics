"""Cross-check paper 27 against direct cuts, keeping all 64 bits.

Use Python 3.11+, NetworkX and a JDK. The paper's Java source is unchanged.
A temporary copy emits its tree code, full split checksum and mixed key.
This comparison for orders 4 through 12 is independent of the large census.
"""
from collections import Counter
from pathlib import Path
import subprocess
import tempfile
import networkx as nx

SOURCE = Path(__file__).resolve().with_name("LargeMarks.java")
MOD = 1 << 64
START, END = 4, 12


def java_weights(n):
    # java.util.Random is specified by a 48-bit linear congruence.
    state = (5127187 ^ 0x5DEECE66D) & ((1 << 48) - 1)
    def signed_int():
        nonlocal state
        state = (state * 0x5DEECE66D + 11) & ((1 << 48) - 1)
        a = state >> 16
        return a if a < 1 << 31 else a - (1 << 32)
    def unsigned_long():
        return ((signed_int() << 32) + signed_int()) % MOD
    z = unsigned_long() | 3
    v, w, u = [0], [0], [0]
    for j in range(1, 33):
        v.append(unsigned_long() if j >= (n + 4) // 3 else 0)
        w.append(unsigned_long())
        u.append(unsigned_long() if j >= (n + 4) // 3 else 0)
    split = [0] + [signed_int() for _ in range(32)]
    return z, v, w, u, split


def canonical(g):
    # The ordinary centre is chosen independently of the centroid rule.
    def code(i, parent):
        return "(" + "".join(sorted(code(j, i) for j in g[i] if j != parent)) + ")"
    return min(code(i, None) for i in nx.center(g))


def parse(s):
    stack = []
    g = nx.Graph()
    for c in s:
        if c == "(":
            j = len(g)
            g.add_node(j)
            if stack:
                g.add_edge(stack[-1], j)
            stack.append(j)
        else:
            assert c == ")" and stack
            stack.pop()
    assert not stack and nx.is_tree(g)
    return canonical(g)


def read_java():
    t = SOURCE.read_text("utf-8")
    marker = "if(!recover)keys[used++]=value;"
    assert t.count(marker) == 1
    change = """if(!recover) {
                keys[used++]=value;
                StringBuilder log=new StringBuilder("(");
                code(log,id);
                for(int q=0;q<count;q++)code(log,parts[q]);
                log.append(')');
                System.out.println("K "+n+" "+m+" "+Integer.toUnsignedString(weight+branch.profile)
                    +" "+Long.toUnsignedString(value)+" "+log);
            }"""
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp)/SOURCE.name
        f.write_text(t.replace(marker,change),encoding="utf8")
        run = subprocess.run(["java","-Xmx400m","-XX:ActiveProcessorCount=1",f.name,
                              str(START),str(END)], cwd=tmp,check=True,capture_output=True)
    data = {}
    for line in run.stdout.decode("ascii").splitlines():
        if not line.startswith("K "):
            continue
        _,n,m,checksum,key,s = line.split()
        label = (int(n), parse(s))
        assert label not in data
        data[label] = int(m), int(checksum), int(key)
    return data


def direct_counts(g):
    # For every subset of edges, contract uncut edges towards an arbitrary root.
    n = len(g)
    parent = dict(nx.bfs_predecessors(g, source=next(iter(g))))
    index = {j:i for i,j in enumerate([next(iter(g)),*parent])}
    edges = [(index[j],index[parent[j]]) for j in reversed(parent)]
    assert len(edges) == n-1
    sizes = Counter()
    for mask in range(1 << (n-1)):
        mass = [1] * n
        detached = []
        for b,(u,v) in enumerate(edges):
            if mask & (1 << b):
                detached.append(mass[u])
            else:
                mass[v] += mass[u]
        detached.append(mass[0])
        sizes[tuple(sorted(detached))] += 1
    assert sum(sizes.values()) == 1 << (n-1)
    k = (n+4)//3
    rows, sides = Counter(), Counter()
    for parts, count in sizes.items():
        b = len(parts)
        if b == 2:
            sides[parts[0]] += count
        for i,a in enumerate(parts):
            if a < k:
                continue
            for j,c in enumerate(parts):
                if i != j:
                    rows[b,a,c] += count
    return rows, sides


def direct_key(g):
    n = len(g)
    z,v,w,u,split = java_weights(n)
    rows,sides = direct_counts(g)
    assert sum(sides.values()) == n-1
    checksum = sum(split[s]*count for s,count in sides.items()) % (1<<32)
    single = Counter()
    key = u[n]
    def background(points, blocks):
        assert points >= blocks >= 0
        return pow(z,blocks,MOD)*pow(1-z,points-blocks,MOD) % MOD
    for (b,i,j), count in rows.items():
        key += count*v[i]*w[j]*background(n-i-j,b-2)
        single[b,i] += count
    for (b,i), count in single.items():
        q,r = divmod(count,b-1)
        assert not r
        key += q*u[i]*background(n-i,b-1)
    return max(sides), checksum, key % MOD


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = read_java()
    tt = cuts = 0
    for n in range(START, END+1):
        seen = set()
        for g in nx.nonisomorphic_trees(n):
            label = n, canonical(g)
            observed = data.pop(label)
            expected = direct_key(g)
            assert observed == expected, (label, observed, expected)
            assert observed not in seen
            seen.add(observed)
        total = len(seen)*(1 << (n-1))
        tt += len(seen)
        cuts += total
        print(n,len(seen),"trees",total,"edge subsets",flush=True)
    assert not data
    print("PASS",tt,"trees",cuts,"edge subsets; all keys, branch bounds and split checksums agree")
