# Reproducing the papers

[All papers](README.md)

Each paper includes its PDF, LaTeX source, a citation and the files needed for its checks. Papers 10, 11 and 12 retain their original Zenodo PDFs. The corresponding archive records and checksums are in the individual `record.json` files. A paper can be read offline. To move an individual paper, copy its whole folder, including every subdirectory of `checks/`. The related-paper links in its README assume the collection layout.

## Check the files

Use Python 3.11 or later for the collection utility. The checks were tested under Python 3.13. Run the following in the root directory.

```sh
python -B tools/library.py list
python -B tools/library.py audit
```

The audit reads `SHA256SUMS`, verifies the listed bytes and checks the essential files, bylines and archive records. SHA-256 detects changes relative to this copy of the manifest. It does not authenticate the publisher or verify a proof.

## Typeset an independent copy

Use pdfLaTeX with the usual AMS packages, aliascnt, enumitem, hyperref and the other packages declared by the chosen source. A full TeX Live or MiKTeX installation is convenient. The style required by paper 12 is included beside its source. The tool disables shell escape, calls pdfLaTeX three times per paper, and writes the new PDF and logs under `build/`. The distributed PDF is never replaced.

```sh
python -B tools/library.py build 01 13
```

Omit the numbers to build every paper. For manual compilation, run `pdflatex -no-shell-escape main.tex` three times from a copy of the paper’s `source/` directory. Archive PDFs are preserved as issued. Dates, metadata, TeX installations and PDF engines can alter the bytes of a new build.

## Replay a check

Create a virtual environment and activate it with the command appropriate for your shell. Install the pinned dependencies once. Individual papers list their own requirements.

```sh
python -m venv .venv
# Windows PowerShell
.venv\Scripts\Activate.ps1
# macOS or Linux
# . .venv/bin/activate
python -m pip install -r requirements.txt
python -B tools/library.py check 01 03
```

Omit the numbers to replay the entire collection. Enable assertions throughout. The runner uses the active Python interpreter and temporary copies of each paper’s source and check directories, then saves the console output in `build/<paper>/replay.txt`. Each step stops on an error. The temporary copies isolate generated files, but do not sandbox code. Inspect the scripts before running them.

Compare the mathematical values with `checks/results.txt`. A few scripts also report elapsed time, order sets differently, or use different floating point libraries. Textual differences alone are not evidence of a failed check. Distinguish exact certificates used in proofs, tests of examples, and numerical illustrations. An exact proof over an infinite class must still be read in the manuscript.

### Java and the separate tree census

Paper 44 uses Java for additional examples. Papers 02, 39, 40 and 45 use a JDK (17 or newer) for the finite parts of their proofs. Put `java` and `javac` on the search path. The runner does not download any dependencies. In 39 the option `--python-only` of the individual cubic script omits a necessary computation. In 40 the printed certificate in the LaTeX source is checked along with the two data files. Paper 45 runs two long computations in sequence. See its [replay modes](papers/45-moser-polynomials/README.md) for partial and alternate runs.

For paper 27 the ordinary replay checks the structural identities and computes the tree totals independently. The distinctness test over all trees through order 31 is an additional, much longer job. Run the two commands below from [the paper directory](papers/27-branch-swaps/). The first is a short test. The second can take several hours. Smaller consecutive ranges work as well. See [the census instructions](papers/27-branch-swaps/checks/README.md) for the distinction between the two statements.

```sh
python -B checks/census.py 4 11
python -B checks/census.py 4 31
```

For paper 59 run the commands below from [its paper directory](papers/59-quartic-lines/). A separate example checks the orbit of one line without reading the census. The standard audit reads saved enumeration records. The last command reruns the independent quartic quotient and all 621 projective searches. Allow a 3200 MiB heap with a 64-bit JDK 21 or later. See the [range and replay instructions](papers/59-quartic-lines/checks/README.md).

```sh
python -B checks/example73.py
python -B checks/verify.py
python -B checks/verify.py --small
python -B checks/verify.py --full
```

## Checks by paper

The table links directly to the entry points. The recorded outputs and any additional input files are adjacent to these scripts. Longer replay jobs include papers 12 and 13.

| Paper | Recorded checks | Dependencies |
| --- | --- | --- |
| [01](papers/01-short-cacti/checks/verify.py) | [Results](papers/01-short-cacti/checks/results.txt) · Compare 40 word and marked-tree evaluations, classify 18,756 central mass lists and test six equations for the positions of the blocks. | Standard library |
| [02](papers/02-exposure-collisions/checks/verify.py) | [Results](papers/02-exposure-collisions/checks/results.txt) · Check three basic pairs, five planar pairs and four subdivision lengths in each of two families. Test 840 groups of colour assignments. The 6,002,584 distinct values and their complements cover all 12,005,168 isomorphism classes on ten vertices. Two methods check the five-graph relation before and after adding one or two universal vertices. | `networkx==3.6.1` + JDK 17 or newer |
| [03](papers/03-chromatic-forests/checks/verify.py) | [Results](papers/03-chromatic-forests/checks/results.txt) · Run six checks on the power-sum matrix, truncation, one and two blocks, triangular substitution and centroids. The finite tests include 3,046 rooted forests. | `networkx==3.6.1` |
| [04](papers/04-spectral-width/checks/verify.py) | [Results](papers/04-spectral-width/checks/results.txt) · Compute three determinants symbolically, compare 17 pairs of polynomials card by card and check the six-vertex base graph, the matrix of order five and the degree difference. | `sympy==1.14.0` |
| [05](papers/05-sums-of-curves/checks/verify.py) | [Results](papers/05-sums-of-curves/checks/results.txt) · Test all six permutations of the mixed readings, the resultant table for two reciprocal sextics and small erasure designs. | `sympy==1.14.0` |
| [06](papers/06-walsh-signs/checks/verify.py) | [Results](papers/06-walsh-signs/checks/results.txt) · Reproduce all 100 rows of the exact distribution and four simulations with fixed seeds. A separate calculation using dot products on two halves finds the same four preimages of the specified 32-dimensional observation. | Standard library |
| [07](papers/07-cyclic-resultants/checks/verify.py) | [Results](papers/07-cyclic-resultants/checks/results.txt) · Check ten orientation signs, twelve inversions, eight polynomial identities, the 114-term determinant in dimension eight and six pointwise boundary tests. | Standard library |
| [08](papers/08-toeplitz-sensing/checks/verify.py) | [Results](papers/08-toeplitz-sensing/checks/results.txt) · Verify the 23-row shift table, three integer determinants, two support patterns and 46,232 small permutations. | Standard library |
| [09](papers/09-fixed-point-zeros/checks/verify.py) | [Results](papers/09-fixed-point-zeros/checks/results.txt) · Check 6,674,031 vertex pairs, 174 stars and 29 coordinate classes. Two independent expansions give the same 41 terms. Integer sign changes isolate two real roots. | Standard library |
| [10](papers/10-state-hierarchies/checks/verify.py) | [Results](papers/10-state-hierarchies/checks/results.txt) · The PDF matches Zenodo record 10.5281/zenodo.23235575 by SHA-256. Both algorithms from version 1.0.1 were replayed, with the same six archive checksums before and after the run. | Standard library |
| [11](papers/11-cfi-parity/checks/verify.py) | [Results](papers/11-cfi-parity/checks/results.txt) · Compare the original PDF with the DOI record and check the provenance against the SHA-256 digest of the GitHub release archive for version 1.0.0. The seven verification programs include comparisons with independent calculations. | `sympy==1.14.0`, `networkx==3.6.1` |
| [12](papers/12-trees/checks/verify.py) | [Results](papers/12-trees/checks/results.txt) · Check the archived PDF against its recorded SHA-256 digest. The 18 tasks and 50 comparisons include the five-graph linear obstruction and rooted extraction. This edition uses English column headings in the verification table and its two generators. | Standard library |
| [13](papers/13-unicyclic/checks/verify.py) | [Results](papers/13-unicyclic/checks/results.txt) · Run 20 separate programs for short cycles, coefficient identities, interval ranks and overlap counts. The final minor of order five has determinant −80. | `numpy==2.4.2` |
| [14](papers/14-two-cuts/checks/verify.py) | [Results](papers/14-two-cuts/checks/results.txt) · Run four programs to compare coefficient tables through order 12, verify 3,861,222 classes through order 18 by orbit counting and check all paired assignments in the six-layer construction. | `networkx==3.6.1` |
| [15](papers/15-three-positions/checks/verify.py) | [Results](papers/15-three-positions/checks/results.txt) · Verify that the minor of order 16 is 23,887,872. Test the nullspace identity at 4,500 integer inputs, reconstruct the two trees and compare their suffix counts. | Standard library |
| [16](papers/16-uniform-subdivisions/checks/verify.py) | [Results](papers/16-uniform-subdivisions/checks/results.txt) · Check the recognition formula on 13,187 trees, with 1,316 tests of the path identity and 10,892 tests of the centroid identity. Verify three integer relations on 127 trees of order 17. | `networkx==3.6.1` |
| [17](papers/17-abelian-orders/checks/verify.py) | [Results](papers/17-abelian-orders/checks/results.txt) · Check 32 private-factor constructions, ten binary groups with a single long axis and the construction of length 30,030. Direct enumeration in the example of length 15 finds the first difference at order six. | Standard library |
| [18](papers/18-squarefree/checks/verify.py) | [Results](papers/18-squarefree/checks/results.txt) · Verify 923 nonempty square submatrices, the exhaustive binary support search, the finite-difference table, 2,310 deletion reports and every coefficient of the matching determinants. | Standard library |
| [19](papers/19-joint-kernels/checks/verify.py) | [Results](papers/19-joint-kernels/checks/results.txt) · Use exact arithmetic for 771 patterns on three to seven sites, 68 original matrix ranks and 13,832 interlacing tests. | Standard library |
| [20](papers/20-repeated-deletions/checks/verify.py) | [Results](papers/20-repeated-deletions/checks/results.txt) · Verify minimal covers for three subgraphs and the recurrence for d from 4 through 100. For the eight-vertex example, canonicalize all 28 double deletions and test 5,040 position matchings. | Standard library |
| [21](papers/21-transversals/checks/verify.py) | [Results](papers/21-transversals/checks/results.txt) · Test 462 norm identities, 59,049 weight matrices on five vertices and 61,173 coefficient identities. Check two families attaining equality and the transversal constructions on seven and eight vertices. | Standard library |
| [22](papers/22-polynomial-multiples/checks/verify.py) | [Results](papers/22-polynomial-multiples/checks/results.txt) · Recompute 64 labels for the six-bit example and test all Boolean functions on three bits. Check 171 squarefree masks, 168 symbolic masks and the rank-one criterion over four small fields. | Standard library |
| [23](papers/23-nilpotent-groups/checks/verify.py) | [Results](papers/23-nilpotent-groups/checks/results.txt) · Compute first-occurrence distributions in five dimensions for each of three primes. Check the subgroup chain of a group of order 64, separation at order five for the octagon group and the small-order pairing result. | Standard library |
| [24](papers/24-free-extensions/checks/verify.py) | [Results](papers/24-free-extensions/checks/results.txt) · Check 16,066 products and 30,122 lists of normal vectors. Verify constructions attaining equality at every admissible rank for each prime up to 19. | Standard library |
| [25](papers/25-balanced-edges/checks/verify.py) | [Results](papers/25-balanced-edges/checks/results.txt) · Enumerate 3,268,237 trees with a balanced edge through order 22. Compare repeated values using integer coefficients and check 32 swap constructions. | Standard library |
| [26](papers/26-tree-mixtures/checks/verify.py) | [Results](papers/26-tree-mixtures/checks/results.txt) · In addition to modular elimination and integer coefficient checks, enumerate all 4,354,560 orders of the twelve nine-vertex examples and compare both sides on all 1,205 words in their combined support. | Standard library |
| [27](papers/27-branch-swaps/checks/verify.py) | [Results](papers/27-branch-swaps/checks/results.txt) · Test 13,866 sets of swap parameters and the equality construction on 34 vertices. Recompute tree totals through order 31. Separate programs provide the full Java census by order, bucket counts for orders 4 to 31 and direct edge-deletion checks for orders 4 to 12. | Standard library + JDK 17 or newer for the [additional census](papers/27-branch-swaps/checks/README.md). The optional direct key comparison also uses NetworkX 3.6.1. |
| [28](papers/28-fourier-density/checks/verify.py) | [Results](papers/28-fourier-density/checks/results.txt) · Check 114,101 higher-order cases, 4,131,868 lower-order phase assignments and eight examples with gaps. Verify the rational counterexamples at orders four and six independently in the spatial domain. | `numpy==2.4.2` |
| [29](papers/29-phase-dimension/checks/verify.py) | [Results](papers/29-phase-dimension/checks/results.txt) · Test 408,892 support and order combinations, a finite search in dimension three and two rational equality cases. Use exact arithmetic with sixth roots of unity on quotient groups of orders 6 and 18. | Standard library |
| [30](papers/30-phase-orders/checks/verify.py) | [Results](papers/30-phase-orders/checks/results.txt) · Check the positive integer example on 128 points and the range of the binary family. For three sets of periods, enumerate 1,984 phase and order combinations and compare the component formula with direct grouping. | Standard library |
| [31](papers/31-cosine-measurements/checks/verify.py) | [Results](papers/31-cosine-measurements/checks/results.txt) · Verify 88 individually necessary measurement rows, the mixed-prime obstruction and 299 lists. Test every three-way partition for each of 70 redundant designs using three-term measurements. | Standard library |
| [32](papers/32-small-patterns/checks/verify.py) | [Results](papers/32-small-patterns/checks/results.txt) · Verify component lists for two graphs with 13,515,090 vertices each, the difference of four in the six-cycle counts and 61 rows of the kernel projection. Independently generate the unlabelled graphs on seven vertices, then check 388 formulas and 41 base pairs. | `networkx==3.6.1`, `numpy==2.4.2` |
| [33](papers/33-shared-last-vertex/checks/verify.py) | [Results](papers/33-shared-last-vertex/checks/results.txt) · Check the counts of 183 vertices and 4,993 edges in each graph, third-order event numerators of 1,536 and 0, and 2,916 inversion terms per graph. Test 1,590 conditional count tables after adjoining vertices. | Standard library |
| [34](papers/34-integer-obstructions/checks/verify.py) | [Results](papers/34-integer-obstructions/checks/results.txt) · Compute integer normal forms, recover the solutions for cyclic groups of orders two and three cell by cell, and verify the half-sum vector directly. Further tests cover linear separation and isometric constructions. | `sympy==1.14.0` |
| [35](papers/35-product-mixtures/checks/verify.py) | [Results](papers/35-product-mixtures/checks/results.txt) · Compute 22 exact ranks, compare 4,032 probability cells in twelve pairs of examples, and test two sextics in five variables and 2,048 graphs. | Standard library |
| [36](papers/36-entropy-and-fidelity/checks/verify.py) | [Results](papers/36-entropy-and-fidelity/checks/results.txt) · Run 24 pure states, 18 binary fibres and four odd-prime cases. Check 2,033 interval identities, 1,197 triangular transformations and the coefficient margins. | Standard library |
| [37](papers/37-matchings-and-cycles/checks/verify.py) | [Results](papers/37-matchings-and-cycles/checks/results.txt) · Check the row-deletion formula and the positive-weight correction. Two methods verify minimal examples modulo 30. The second examines 1,245,600 support sets of sizes six, seven and eight. | Standard library |
| [38](papers/38-neighborhood-profiles/checks/verify.py) | [Results](papers/38-neighborhood-profiles/checks/results.txt) · Test all 205 unlabelled graphs on three to six vertices and the seven-cycle. Check 28,650 vertex-deletion derivatives, 352 empty-layer inversions and Vandermonde examples of orders two through eight. | `networkx==3.6.1` |
| [39](papers/39-primitive-elements/checks/verify.py) | [Results](papers/39-primitive-elements/checks/results.txt) · Repeat the projective coverage calculation on 1,932 fields, comprising 37,614,390 classes. Check the specified coefficient pairs against the exception tables and use independent power tests for three additional base-field cases. | Standard library + JDK 17 or newer |
| [40](papers/40-third-answer/checks/verify.py) | [Results](papers/40-third-answer/checks/results.txt) · Verify seven pairs of colourings, 27 certificates and 31,300 signed images. The two Java enumerators examine 6,684,786 and 6,684,642 cases in their respective canonical orders. | Standard library + JDK 17 or newer |
| [41](papers/41-parity-decks/checks/verify.py) | [Results](papers/41-parity-decks/checks/results.txt) · Compare edge counts and paired polynomials on nine bases, including cycles, returning chains and parallel chains. The 14-vertex example has 32 and 16 replacements at the critical layers and a walk-product difference of 768. | `numpy==2.4.2` |
| [42](papers/42-centroid-twins/checks/verify.py) | [Results](papers/42-centroid-twins/checks/results.txt) · Check 120,185 derivative expansions and 2,886 terminal cases. Compare 18,042 targets with 1,297,416 candidate combinations and test truncation modulo two for orders 2 to 11. | Standard library |
| [43](papers/43-average-point-counts/checks/verify.py) | [Results](papers/43-average-point-counts/checks/results.txt) · Verify 8,515 nonzero determinants, including 51 independent checks by cyclotomic traces. The upper-bound certificate contains 1,021 rows for dimensions 4 through 1,024. | Standard library |
| [44](papers/44-line-and-ring/checks/verify.py) | [Results](papers/44-line-and-ring/checks/results.txt) · Enumerate binary strings through length 15. Test the gap constructions, periodic overlap counts, two-bit substitutions and the prime table. The case p = 13 covers 10,400,600 balanced words. | Standard library + JDK 17 or newer |
| [45](papers/45-moser-polynomials/checks/verify.py) | [Results](papers/45-moser-polynomials/checks/results.txt) · Run the root table and grouped moments separately. The former covers orders 4 to 1,024, the latter the two exceptional cases and their complementary orders. The quick mode checks only the final step. | Standard library + JDK 17 or newer |
| [46](papers/46-exact-cover-gaps/checks/verify.py) | [Results](papers/46-exact-cover-gaps/checks/results.txt) · Enumerate 128,201 tables in two small boxes, recompute the recurrence independently and recover 36 equality constructions from their projections. | Standard library |
| [47](papers/47-euclidean-decks/checks/verify.py) | [Results](papers/47-euclidean-decks/checks/results.txt) · Check the tetrahedron example, translation ranks for the group of order 48, denominators, rational orbits, bivariate interpolation and three-dimensional frames. The general upper bound is independent of these examples. | Standard library |
| [48](papers/48-coupled-reversals/checks/verify.py) | [Results](papers/48-coupled-reversals/checks/results.txt) · Verify the piecewise allocations, punctured cubes, the six-plane example, equality constructions for cancelling pairs, vertex covers and finite-field patterns. | Standard library |
| [49](papers/49-chains-of-trees/checks/verify.py) | [Results](papers/49-chains-of-trees/checks/results.txt) · Test 528 small comparisons, multilevel attachments and full rows through order 392. At order 104 the fixed mark gives counts of 9,823 and 9,824. An independent method counts pairs of connected sets. | `networkx==3.6.1` |
| [50](papers/50-random-rectangles/checks/verify.py) | [Results](papers/50-random-rectangles/checks/results.txt) · Check occupancy moments, sparse tables and disclosures, repeated-difference matrices, Fourier examples and numerical transition probabilities. | Standard library |
| [51](papers/51-walsh-precision/checks/verify.py) | [Results](papers/51-walsh-precision/checks/results.txt) · Examine 32,768 quadratic parts, inclusion matrices, graded powers and Walsh digit identities, with exhaustive small-dimensional tests over four alphabets. | Standard library |
| [52](papers/52-sampled-translates/checks/verify.py) | [Results](papers/52-sampled-translates/checks/results.txt) · Check third-order correlations on four small groups, sparse variations, the variance at corners and examples with stratified translations. | `numpy==2.4.2` |
| [53](papers/53-tensor-circuits/checks/verify.py) | [Results](papers/53-tensor-circuits/checks/results.txt) · Enumerate 141,582 projective subsets, 31,655 normalized column families and 5,740 trees. Test the examples formed by joining triangles. | Standard library |
| [54](papers/54-prescribed-irreducibles/checks/verify.py) | [Results](papers/54-prescribed-irreducibles/checks/results.txt) · Verify the reciprocal construction, exhaustive small-field searches and examples of degrees 620 and 1,240 under the general sufficient bound. | Standard library |
| [55](papers/55-labelled-projections/checks/verify.py) | [Results](papers/55-labelled-projections/checks/results.txt) · Recompute projection, disclosure, gluing and graph examples, including 255 nonempty attachment choices and 13,120 node selections. | Standard library |
| [56](papers/56-random-necklaces/checks/verify.py) | [Results](papers/56-random-necklaces/checks/results.txt) · Verify the integer certificates for lists, opposite pairs, triple histograms, encodings and multiple quotients. Check 990 primitive changes at length 15 separately. | Standard library |
| [57](papers/57-coloured-walks/checks/verify.py) | [Results](papers/57-coloured-walks/checks/results.txt) · Test 41,824 graphs and groupings on three to five vertices, signed symmetric matrices and 110 directions in even paths of orders 2 to 20. | Standard library |
| [58](papers/58-branch-profiles/checks/verify.py) | [Results](papers/58-branch-profiles/checks/results.txt) · Check the linear and complementary terms for rooted trees through order ten. Compute truncated integer products for 9,467 candidate forests across 36 parameter sets and verify the six-vertex example with a shared row. | Standard library |
| [59](papers/59-quartic-lines/checks/verify.py) | [Results](papers/59-quartic-lines/checks/results.txt) · The default audit checks the sieves, explicit counterexamples and orbit representatives. Use `--full` to rerun all 621 projective searches, the independent affine calculation through order 199 and the multiplier enumeration through order 73. | Standard library + a 64-bit JDK 21 or newer for the [full proof](papers/59-quartic-lines/checks/README.md) |
