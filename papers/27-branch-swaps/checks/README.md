# Structural identities and the separate census

Run `python -B verify.py` here for the structural checks and an independent computation of unlabelled-tree counts through order 31. This uses only Python. It does not enumerate 40 billion trees.

The stronger finite statement in the paper uses an additional enumeration with JDK 17 or later. The program enumerates centroid branch lists, puts trees into buckets determined by the observations and checks that the specialized keys are distinct within each bucket. Any repeated key halts the program. The fixed weights and the integer ring are specified by the source. A successful run requires no estimate of a random collision probability.

Start with the smaller range. The last few orders can require hours on one core. To repeat a single order, supply its number twice.

```text
python -B census.py 4 25
python -B census.py 26 31
```

The wrapper uses a temporary directory, a 610 MB Java heap limit and one active processor. It compares the exact output with the corresponding rows of `large-marks.txt`. The check of total counts and the test of distinctness serve different purposes. Neither is used in the general proof for branch swaps.

## Two additional cross-checks

These optional programs test different parts of the calculation. Neither replaces the full distinctness scan. Run them from this directory with Python 3.11 or newer and assertions enabled.

### Counts in each bucket

```sh
python -B buckets.py
```

[This calculation](buckets.py) uses only Python integers. It generates no graphs. Compare its [reference output](buckets.txt) with the orders, group counts and maximum group sizes in the Java transcript. The final 84 lines are cumulative totals by largest branch size for the six largest orders.

Fix an order $n$. Work with a variable $x$ for size and a variable $y$ whose exponent gives the split checksum modulo $g$, a power of two. Let $F_m$ count unordered lists of rooted branches of size at most $m$, with $F_0=1$. Write $s_m$ for the checksum increment on the edge to a branch of size $m$. The inventory of individual branches of that size, including their attachment edge, is

$$
A_m(y)=y^{s_m}[x^{m-1}]F_{m-1}(x,y).
$$

If $a_r=[y^r]A_m(y)$, taking multisets gives

$$
F_m=F_{m-1}\prod_{r=0}^{g-1}(1-x^m y^r)^{-a_r}\pmod{y^g-1}.
$$

For $2m<n$, a tree with largest centroid branch of size $m$ has a unique centroid. Extract $[x^{n-1}]\left(F_m-F_{m-1}\right)$. For $2m=n$, take an unordered pair of halves. Its inventory is $y^{-s_m}(A_m(y)^2+A_m(y^2))/2$. This subtracts one copy of the central edge weight.

The script evaluates the multiset coefficients by Newton's recurrence for complete homogeneous symmetric functions. The largest bucket modulus for the order is a multiple of all the smaller ones. Folding exponents modulo the desired power of two gives the smaller histograms. Packing nonnegative coefficients into 64-bit digits is exact because the total mass bound is checked before every addition and product. The final sum is checked independently by the rooted-tree dissymmetry formula.

### Keys from edge subsets

```sh
python -B direct_cuts.py
```

[The second comparison](direct_cuts.py) needs NetworkX 3.6.1 and a JDK 17 or later. It enumerates unlabelled trees through order 12 independently, removes every subset of edges and constructs the marked coefficient from component sizes. Each tree is identified by a canonical code at its ordinary centre. A temporary copy of the Java source emits its codes, maximum branch sizes, split checksums and full 64-bit values for comparison. The [reference output](direct_cuts.txt) covers 984 trees and 1,439,296 edge subsets in orders 4 through 12.
