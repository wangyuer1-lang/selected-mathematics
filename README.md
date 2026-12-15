# Selected papers in mathematics

**Yue Wang** · Tohoku University, Japan  
15 December 2026 · 59 papers · 1,198 pages · 56 preprints and 3 Zenodo records

[Browse by subject](#subjects) · [Download the collection](https://github.com/wangyuer1-lang/selected-mathematics/archive/refs/heads/main.zip) · [Reproducibility](REPRODUCIBILITY.md) · [BibTeX](papers.bib)

How much of an object survives a local observation? These papers study reconstruction, the structure of ambiguities, and the cost of extra measurements. A related group of papers studies existence and counting under algebraic constraints. Each directory contains a complete manuscript, its LaTeX source, a citation and the accompanying checks. To search by field, paper number or keyword, extract the ZIP and open `index.html` in your browser. The catalogue works offline.

## Subjects

| Subject | Papers |
| --- | ---: |
| [Vertex exposure](#vertex-exposure) | 9 |
| [Graph reconstruction](#graph-reconstruction) | 5 |
| [Colorings and graph invariants](#colorings-and-graph-invariants) | 9 |
| [Group actions and representations](#group-actions-and-representations) | 5 |
| [Signals, probability and information](#signals-probability-and-information) | 13 |
| [Algebra, geometry and number theory](#algebra-geometry-and-number-theory) | 11 |
| [Algebraic combinatorics](#algebraic-combinatorics) | 4 |
| [Discrete reconstruction](#discrete-reconstruction) | 2 |
| [Coding and complexity](#coding-and-complexity) | 1 |

## Reading paths

- **Which graphs are determined by vertex exposure?** Start with [12 · Vertex-exposure words distinguish all trees](papers/12-trees/paper.pdf), followed by [13 · Vertex-exposure reconstruction of unicyclic graphs and pseudoforests](papers/13-unicyclic/paper.pdf) and [01 · Vertex-exposure reconstruction of cacti with triangles and squares](papers/01-short-cacti/paper.pdf). Read [02 · Counterexamples to anonymous vertex-exposure reconstruction](papers/02-exposure-collisions/paper.pdf) for the obstruction on general graphs.
- **Which trees are determined by the chromatic symmetric function?** Compare the role of multiplicity in [03 · Chromatic symmetric reconstruction with repeated rooted forests](papers/03-chromatic-forests/paper.pdf) with divisibility in [16 · Chromatic symmetric functions distinguish uniform subdivisions of trees](papers/16-uniform-subdivisions/paper.pdf). Both allow arbitrary competing trees.
- **How much can one more observation reveal?** [10 · Strict State Hierarchies for Graph Homomorphism Polynomials](papers/10-state-hierarchies/paper.pdf) separates consecutive state counts, [17 · Reconstruction orders for rational signals under translation and inversion](papers/17-abelian-orders/paper.pdf) gives worst-case orders, and [06 · Exponential ambiguity from the signs of Walsh coefficients](papers/06-walsh-signs/paper.pdf) separates coordinate prediction from exact recovery.
- **Which constraints still allow primitive elements?** Compare prescribed coefficients and Frobenius differences in [39 · Primitive elements with prescribed cubic coefficients or Frobenius differences](papers/39-primitive-elements/paper.pdf) with the two classifications in [59 · Primitive elements on lines in quartic extensions](papers/59-quartic-lines/paper.pdf). For related irreducibility questions see [54 · Constructing irreducible polynomials with prescribed initial coefficients and residues](papers/54-prescribed-irreducibles/paper.pdf).

Each paper page states the scope and links to related work in the collection. Paper numbers are stable identifiers. The preprints are available for independent review. Please use the archived DOI when available. The checks cover specified finite steps. The mathematical arguments are in the papers.

## Vertex exposure

**[01 · Vertex-exposure reconstruction of cacti with triangles and squares](papers/01-short-cacti/README.md)**  
The multiset of vertex-exposure words determines every cactus whose cycles are triangles or squares, without a bound on the number of cycles or the depth of attachment.  
20 pp. · Preprint · [PDF](papers/01-short-cacti/paper.pdf) · [TeX](papers/01-short-cacti/source/main.tex) · [Checks](papers/01-short-cacti/checks/results.txt)

**[02 · Counterexamples to anonymous vertex-exposure reconstruction](papers/02-exposure-collisions/README.md)**  
A pair on 16 vertices and 33 edges has identical exposure words. Planar, regular and bipartite examples also preserve the chromatic symmetric function. A finite calculation separates all simple graphs through order ten.  
16 pp. · Preprint · [PDF](papers/02-exposure-collisions/paper.pdf) · [TeX](papers/02-exposure-collisions/source/main.tex) · [Checks](papers/02-exposure-collisions/checks/results.txt)

**[12 · Vertex-exposure words distinguish all trees](papers/12-trees/README.md)**  
Vertex-exposure words distinguish each finite tree among all finite simple graphs. The proof develops weighted forest extraction, marked edge deletions and recovery of the rooted attachments on a single cycle.  
53 pp. · [Zenodo](https://doi.org/10.5281/zenodo.23002990) · [PDF](papers/12-trees/paper.pdf) · [TeX](papers/12-trees/source/main.tex) · [Checks](papers/12-trees/checks/results.txt)

**[13 · Vertex-exposure reconstruction of unicyclic graphs and pseudoforests](papers/13-unicyclic/README.md)**  
A computer-assisted proof recovers the cyclic order of the rooted attachments in any unicyclic graph and extends the result to pseudoforests. Ten reflection-averaged moments suffice for rational cyclic lists, and nine can fail.  
101 pp. · Preprint · [PDF](papers/13-unicyclic/paper.pdf) · [TeX](papers/13-unicyclic/source/main.tex) · [Checks](papers/13-unicyclic/checks/results.txt)

**[14 · What two cuts of a vertex-exposure word can distinguish](papers/14-two-cuts/README.md)**  
For each t an explicit family of 2ᵗ unicyclic graphs agrees in every two-state model. A single positive evaluation of two nested cuts separates them and admits an arithmetic decoder.  
14 pp. · Preprint · [PDF](papers/14-two-cuts/paper.pdf) · [TeX](papers/14-two-cuts/source/main.tex) · [Checks](papers/14-two-cuts/checks/results.txt)

**[15 · What three positions of a vertex-exposure word determine](papers/15-three-positions/README.md)**  
In graphs of girth at least five the exact loss of triple-neighborhood information from three positions is parametrized by alternating polynomials. Every allowed integral difference for a degree bound occurs between two trees.  
11 pp. · Preprint · [PDF](papers/15-three-positions/paper.pdf) · [TeX](papers/15-three-positions/source/main.tex) · [Checks](papers/15-three-positions/checks/results.txt)

**[26 · Four tree exposure records are independent and the first dependence has order nine](papers/26-tree-mixtures/README.md)**  
Any four distinct tree word laws are independent. Mixtures of at most two tree types are identifiable, and the first linear dependence occurs at order nine.  
18 pp. · Preprint · [PDF](papers/26-tree-mixtures/paper.pdf) · [TeX](papers/26-tree-mixtures/source/main.tex) · [Checks](papers/26-tree-mixtures/checks/results.txt)

**[32 · What vertex-exposure words determine on six and seven vertices](papers/32-small-patterns/README.md)**  
Eleven steps recover every induced pattern through order six, with a sharp obstruction at ten. Some seven-vertex counts fail even with full words.  
23 pp. · Preprint · [PDF](papers/32-small-patterns/paper.pdf) · [TeX](papers/32-small-patterns/source/main.tex) · [Checks](papers/32-small-patterns/checks/results.txt)

**[33 · An unbounded hierarchy for anonymous graph readings with a shared last vertex](papers/33-shared-last-vertex/README.md)**  
For each h ≥ 2, connected graphs agree through h readings sharing one last vertex and differ at h + 1. Clique joins preserve the first disagreement.  
11 pp. · Preprint · [PDF](papers/33-shared-last-vertex/paper.pdf) · [TeX](papers/33-shared-last-vertex/source/main.tex) · [Checks](papers/33-shared-last-vertex/checks/results.txt)

## Graph reconstruction

**[04 · A sharp spectral width threshold for paired polynomial decks](papers/04-spectral-width/README.md)**  
A graph of order at least three is recoverable from paired deletion polynomials when the non-main spectrum has width less than 2√2. Equality permits exponentially many answers along a sequence of orders.  
11 pp. · Preprint · [PDF](papers/04-spectral-width/paper.pdf) · [TeX](papers/04-spectral-width/source/main.tex) · [Checks](papers/04-spectral-width/checks/results.txt)

**[20 · Repeated two-vertex deletions and the support of card isomorphisms](papers/20-repeated-deletions/README.md)**  
Any sequence of counterexamples to ordinary graph reconstruction would have at least (1/2 − o(1)) n log n/log log n pairs whose deletion types repeat. Thirty-seven cards with at most four such positions each suffice for reconstruction.  
7 pp. · Preprint · [PDF](papers/20-repeated-deletions/paper.pdf) · [TeX](papers/20-repeated-deletions/source/main.tex) · [Checks](papers/20-repeated-deletions/checks/results.txt)

**[38 · Joint neighbourhood profiles from the vertex deck](papers/38-neighborhood-profiles/README.md)**  
The vertex deck determines joint neighbourhood profiles up to c√(n/log n) for c < 1/2, and every pair profile for n ≥ 28. A separate recursion works below the domination number in connected graphs.  
8 pp. · Preprint · [PDF](papers/38-neighborhood-profiles/paper.pdf) · [TeX](papers/38-neighborhood-profiles/source/main.tex) · [Checks](papers/38-neighborhood-profiles/checks/results.txt)

**[41 · Two detection thresholds for parity graphs and a converse for tree constraints](papers/41-parity-decks/README.md)**  
For parity graphs on a base with b vertices and r branch vertices, ordinary decks first differ at b retained vertices and paired polynomials at r deletions.  
9 pp. · Preprint · [PDF](papers/41-parity-decks/paper.pdf) · [TeX](papers/41-parity-decks/source/main.tex) · [Checks](papers/41-parity-decks/checks/results.txt)

**[57 · Reconstruction from vertex deletions by walks to named classes](papers/57-coloured-walks/README.md)**  
Walk rows to named classes determine the matrix when distinct with at least three colours, or with at least n−1 directions. A support test handles further cases.  
7 pp. · Preprint · [PDF](papers/57-coloured-walks/paper.pdf) · [TeX](papers/57-coloured-walks/source/main.tex) · [Checks](papers/57-coloured-walks/checks/results.txt)

## Colorings and graph invariants

**[03 · Chromatic symmetric reconstruction with repeated rooted forests](papers/03-chromatic-forests/README.md)**  
Choose one rooted forest. At each vertex v of a base tree, attach k − deg(v) copies. The ordinary chromatic symmetric function determines the resulting tree among all trees.  
11 pp. · Preprint · [PDF](papers/03-chromatic-forests/paper.pdf) · [TeX](papers/03-chromatic-forests/source/main.tex) · [Checks](papers/03-chromatic-forests/checks/results.txt)

**[10 · Strict State Hierarchies for Graph Homomorphism Polynomials](papers/10-state-hierarchies/README.md)**  
At every state count q, arbitrarily large families agree in both the q-state homomorphism polynomial and the Tutte polynomial, yet split pairwise at q+1 states.  
17 pp. · [Zenodo](https://doi.org/10.5281/zenodo.23235575) · [PDF](papers/10-state-hierarchies/paper.pdf) · [TeX](papers/10-state-hierarchies/source/main.tex) · [Checks](papers/10-state-hierarchies/checks/results.txt)

**[11 · Exact CFI Parity Formulas for Spin Models](papers/11-cfi-parity/README.md)**  
For uncolored CFI graphs the two-spin parity response has an exact product formula. On cubic bases the Tutte polynomial determines the Potts parity response precisely at positive integer state counts up to four.  
29 pp. · [Zenodo](https://doi.org/10.5281/zenodo.23230668) · [PDF](papers/11-cfi-parity/paper.pdf) · [TeX](papers/11-cfi-parity/source/main.tex) · [Checks](papers/11-cfi-parity/checks/results.txt)

**[16 · Chromatic symmetric functions distinguish uniform subdivisions of trees](papers/16-uniform-subdivisions/README.md)**  
Replacing every edge of a tree by a path of the same length d ≥ 2 gives a tree determined among all trees by its ordinary chromatic symmetric function. Two explicit centroid sums suffice on the original tree.  
11 pp. · Preprint · [PDF](papers/16-uniform-subdivisions/paper.pdf) · [TeX](papers/16-uniform-subdivisions/source/main.tex) · [Checks](papers/16-uniform-subdivisions/checks/results.txt)

**[25 · A sharp path length for reconstructing trees from one marked component](papers/25-balanced-edges/README.md)**  
One marked forest component determines two equal ends of order g joined by a path with at least g − 6 internal vertices. One fewer fails for every g ≥ 7.  
13 pp. · Preprint · [PDF](papers/25-balanced-edges/paper.pdf) · [TeX](papers/25-balanced-edges/source/main.tex) · [Checks](papers/25-balanced-edges/checks/results.txt)

**[27 · Detecting branch swaps with a large marked component in a tree](papers/27-branch-swaps/README.md)**  
For a nonisomorphic branch swap, some differing two-mark record marks a part of size at least ⌈(n + 2)/3⌉. Exact equality for the full table is classified.  
14 pp. · Preprint · [PDF](papers/27-branch-swaps/paper.pdf) · [TeX](papers/27-branch-swaps/source/main.tex) · [Checks](papers/27-branch-swaps/checks/results.txt)

**[42 · Two identical centroid branches with an unknown remaining forest](papers/42-centroid-twins/README.md)**  
A tree with two identical largest centroid branches is determined under either a remaining-mass bound or a local rooted-subtree criterion.  
14 pp. · Preprint · [PDF](papers/42-centroid-twins/paper.pdf) · [TeX](papers/42-centroid-twins/source/main.tex) · [Checks](papers/42-centroid-twins/checks/results.txt)

**[49 · Cut profiles of chains of trees: reversal and the first distinguishing partition](papers/49-chains-of-trees/README.md)**  
For chains of copies of one tree, one- and two-edge cuts leave at most a reversal. We compute the exact delay and construct a marked count differing by one.  
11 pp. · Preprint · [PDF](papers/49-chains-of-trees/paper.pdf) · [TeX](papers/49-chains-of-trees/source/main.tex) · [Checks](papers/49-chains-of-trees/checks/results.txt)

**[58 · Recovering the one-cut profiles of all largest centroid branches](papers/58-branch-profiles/README.md)**  
With at least three equally largest centroid branches, the chromatic symmetric function recovers the multiset of their full one-cut count vectors.  
8 pp. · Preprint · [PDF](papers/58-branch-profiles/paper.pdf) · [TeX](papers/58-branch-profiles/source/main.tex) · [Checks](papers/58-branch-profiles/checks/results.txt)

## Group actions and representations

**[09 · Zeros of fixed point polynomials for permutation groups and graphs](papers/09-fixed-point-zeros/README.md)**  
The paper describes the closures of fixed point polynomial zeros for permutation groups and several graph classes. A connected vertex-transitive bipartite graph of order 3,654 has exactly two real zeros, both simple, for its full automorphism group.  
12 pp. · Preprint · [PDF](papers/09-fixed-point-zeros/paper.pdf) · [TeX](papers/09-fixed-point-zeros/source/main.tex) · [Checks](papers/09-fixed-point-zeros/checks/results.txt)

**[17 · Reconstruction orders for rational signals under translation and inversion](papers/17-abelian-orders/README.md)**  
The worst order for recovering rational signals up to translation and one common inversion on rank-r abelian groups is 5(r+1), or 4(r+1) at odd order. Individual prime-power groups admit exact formulas.  
16 pp. · Preprint · [PDF](papers/17-abelian-orders/paper.pdf) · [TeX](papers/17-abelian-orders/source/main.tex) · [Checks](papers/17-abelian-orders/checks/results.txt)

**[23 · Multiset reconstruction on direct powers of finite nilpotent groups](papers/23-nilpotent-groups/README.md)**  
For each finite nilpotent group, the multiset reconstruction order of its nth direct power divided by n has a finite limit. The paper gives a supremum formula in terms of character degrees on rational orbits.  
21 pp. · Preprint · [PDF](papers/23-nilpotent-groups/paper.pdf) · [TeX](papers/23-nilpotent-groups/source/main.tex) · [Checks](papers/23-nilpotent-groups/checks/results.txt)

**[40 · The cost of a third answer in anonymous reconstruction](papers/40-third-answer/README.md)**  
The minimum orbit cap admitting three answers is determined for all finite abelian actions and through order five for arbitrary actions. The fifth-order value is 72.  
16 pp. · Preprint · [PDF](papers/40-third-answer/paper.pdf) · [TeX](papers/40-third-answer/source/main.tex) · [Checks](papers/40-third-answer/checks/results.txt)

**[48 · Multiset reconstruction in direct products with one or two rotations per reversal](papers/48-coupled-reversals/README.md)**  
Four linear forms give the asymptotic multiset reconstruction order in products of ternary rotation blocks with a common reversal per block.  
27 pp. · Preprint · [PDF](papers/48-coupled-reversals/paper.pdf) · [TeX](papers/48-coupled-reversals/source/main.tex) · [Checks](papers/48-coupled-reversals/checks/results.txt)

## Signals, probability and information

**[06 · Exponential ambiguity from the signs of Walsh coefficients](papers/06-walsh-signs/README.md)**  
For a uniform binary input the signs of all Walsh coefficients typically leave exponentially many possibilities, even when zeros are identified. An explicit estimator still recovers about 90.72 percent of the coordinates asymptotically.  
12 pp. · Preprint · [PDF](papers/06-walsh-signs/paper.pdf) · [TeX](papers/06-walsh-signs/source/main.tex) · [Checks](papers/06-walsh-signs/checks/results.txt)

**[08 · Permutation collisions and generic rank in unlabelled Toeplitz sensing](papers/08-toeplitz-sensing/README.md)**  
One permutation causes an ambiguity for every full-column-rank 46 by 23 Toeplitz matrix despite all truncated-shift tests being strict. A separate formula gives the generic rank.  
9 pp. · Preprint · [PDF](papers/08-toeplitz-sensing/paper.pdf) · [TeX](papers/08-toeplitz-sensing/source/main.tex) · [Checks](papers/08-toeplitz-sensing/checks/results.txt)

**[28 · Sharp Fourier density bounds and stability for reflection-averaged correlations](papers/28-fourier-density/README.md)**  
Reflection-averaged correlations through order k recover real signals above density 3/k for k ≥ 4. Ambiguities at the boundary have two orbits. For k ≥ 5 a three-coset containment persists below it.  
19 pp. · Preprint · [PDF](papers/28-fourier-density/paper.pdf) · [TeX](papers/28-fourier-density/source/main.tex) · [Checks](papers/28-fourier-density/checks/results.txt)

**[29 · Continuous phase ambiguity in higher correlations and short relations in integer lattices](papers/29-phase-dimension/README.md)**  
For one, two or three free continuous phases, the sharp density is a lattice minimum. Rational inputs attain this real-fibre bound only at order five in dimensions one and two.  
25 pp. · Preprint · [PDF](papers/29-phase-dimension/paper.pdf) · [TeX](papers/29-phase-dimension/source/main.tex) · [Checks](papers/29-phase-dimension/checks/results.txt)

**[30 · From continuous ambiguity to unique recovery in reflection-averaged correlations](papers/30-phase-orders/README.md)**  
Four recovery orders can be distinct. The explicit 128-point support gives 4, 6, 8 and 10. A graph computes all residual orbit counts for independent cyclic axes above the finite threshold.  
29 pp. · Preprint · [PDF](papers/30-phase-orders/paper.pdf) · [TeX](papers/30-phase-orders/source/main.tex) · [Checks](papers/30-phase-orders/checks/results.txt)

**[31 · How many cosine sums determine a phase vector up to reversal?](papers/31-cosine-measurements/README.md)**  
With individual cosines given, width three needs ⌊n²/3⌋ additional entries at distance one. An excess formula is exact for all distances h ≥ n − 2.  
22 pp. · Preprint · [PDF](papers/31-cosine-measurements/paper.pdf) · [TeX](papers/31-cosine-measurements/source/main.tex) · [Checks](papers/31-cosine-measurements/checks/results.txt)

**[36 · Additive entropy, Weyl coefficients and stabilizer fidelity](papers/36-entropy-and-fidelity/README.md)**  
A logarithmic entropy bound on groups of bounded exponent feeds into an inverse theorem for stabilizer fidelity. Uniform type classes give a converse.  
19 pp. · Preprint · [PDF](papers/36-entropy-and-fidelity/paper.pdf) · [TeX](papers/36-entropy-and-fidelity/source/main.tex) · [Checks](papers/36-entropy-and-fidelity/checks/results.txt)

**[44 · Anonymous substring compositions on a line and on a circle](papers/44-line-and-ring/README.md)**  
Linear and cyclic substring data recover typical binary words, with different error bounds. A uniform worst-case ring bound is equivalent to a binary autocorrelation bound.  
36 pp. · Preprint · [PDF](papers/44-line-and-ring/paper.pdf) · [TeX](papers/44-line-and-ring/source/main.tex) · [Checks](papers/44-line-and-ring/checks/results.txt)

**[50 · Random rectangle counts: typical lists, universal separation and a Poisson law](papers/50-random-rectangles/README.md)**  
Random rectangles identify a uniform permutation near 2n queries. Universal injectivity occurs near 4n, with a Poisson law for surviving differences.  
25 pp. · Preprint · [PDF](papers/50-random-rectangles/paper.pdf) · [TeX](papers/50-random-rectangles/source/main.tex) · [Checks](papers/50-random-rectangles/checks/results.txt)

**[51 · Low bits of pair counts on the Boolean cube: precision and reflection](papers/51-walsh-precision/README.md)**  
Two low bits suffice at odd binary weight. Full correlations on integer alphabets admit a separate reflection term with a computable probability.  
25 pp. · Preprint · [PDF](papers/51-walsh-precision/paper.pdf) · [TeX](papers/51-walsh-precision/source/main.tex) · [Checks](papers/51-walsh-precision/checks/results.txt)

**[52 · Robust recovery from sampled higher-order correlations on finite abelian groups](papers/52-sampled-translates/README.md)**  
Linearly many random higher-order templates give robust recovery for typical inputs, up to translation and a possible sign at even order.  
18 pp. · Preprint · [PDF](papers/52-sampled-translates/paper.pdf) · [TeX](papers/52-sampled-translates/source/main.tex) · [Checks](papers/52-sampled-translates/checks/results.txt)

**[55 · Random tables from labelled projections: three ways of withholding rows](papers/55-labelled-projections/README.md)**  
Projection lists have a density threshold. In codimension one the random, optimal and adversarial choices of hidden rows have three different exponents.  
22 pp. · Preprint · [PDF](papers/55-labelled-projections/paper.pdf) · [TeX](papers/55-labelled-projections/source/main.tex) · [Checks](papers/55-labelled-projections/checks/results.txt)

**[56 · Random binary necklaces from pair counts: opposite pairs, triples and compatible quotients](papers/56-random-necklaces/README.md)**  
Pair counts determine typical necklaces at even lengths and multiples of three up to the stated symmetries. Several simultaneous quotients sharpen the error for further divisibility classes.  
58 pp. · Preprint · [PDF](papers/56-random-necklaces/paper.pdf) · [TeX](papers/56-random-necklaces/source/main.tex) · [Checks](papers/56-random-necklaces/checks/results.txt)

## Algebra, geometry and number theory

**[05 · Generic fibres of sums of curves in commutative algebraic groups](papers/05-sums-of-curves/README.md)**  
For curves in a connected commutative complex algebraic group, a strict tangent-span condition forces every decomposition of a generic sum to come from translations and permutations.  
16 pp. · Preprint · [PDF](papers/05-sums-of-curves/paper.pdf) · [TeX](papers/05-sums-of-curves/source/main.tex) · [Checks](papers/05-sums-of-curves/checks/results.txt)

**[07 · Cyclic resultants on a circle and point counts of abelian varieties](papers/07-cyclic-resultants/README.md)**  
For paired roots on the circle of radius √q, the first g cyclic resultants suffice in every dimension precisely above an explicit threshold, including equality. Over sufficiently large finite fields the optimal initial point counts in dimensions five, six and seven are four, four and five.  
20 pp. · Preprint · [PDF](papers/07-cyclic-resultants/paper.pdf) · [TeX](papers/07-cyclic-resultants/source/main.tex) · [Checks](papers/07-cyclic-resultants/checks/results.txt)

**[24 · Free extensions of represented matroids over prime fields](papers/24-free-extensions/README.md)**  
If a vector in the span requires a full basis to express it over the prime field of order p, every connected component of the original list has rank at most p−1. Equality is possible for every prime.  
15 pp. · Preprint · [PDF](papers/24-free-extensions/paper.pdf) · [TeX](papers/24-free-extensions/source/main.tex) · [Checks](papers/24-free-extensions/checks/results.txt)

**[35 · Local and global identification of separated product mixtures](papers/35-product-mixtures/README.md)**  
For separated positive mixtures, local and global identification agree at m ≥ r + 1. At m = r ≥ 5 exactly two isolated positive decompositions can occur.  
29 pp. · Preprint · [PDF](papers/35-product-mixtures/paper.pdf) · [TeX](papers/35-product-mixtures/source/main.tex) · [Checks](papers/35-product-mixtures/checks/results.txt)

**[39 · Primitive elements with prescribed cubic coefficients or Frobenius differences](papers/39-primitive-elements/README.md)**  
The trace and subtrace classification has 254 further exceptions after structural exclusions. A second theorem prescribes every nonzero Frobenius difference for Q = pⁿ, p odd and n ≥ 5.  
23 pp. · Preprint · [PDF](papers/39-primitive-elements/paper.pdf) · [TeX](papers/39-primitive-elements/source/main.tex) · [Checks](papers/39-primitive-elements/checks/results.txt)

**[43 · A square-root threshold for identifying almost all isogeny classes by point counts](papers/43-average-point-counts/README.md)**  
The threshold for almost all isogeny classes grows as (π/√6)√g. The paper also bounds the size of the largest list.  
14 pp. · Preprint · [PDF](papers/43-average-point-counts/paper.pdf) · [TeX](papers/43-average-point-counts/source/main.tex) · [Checks](papers/43-average-point-counts/checks/results.txt)

**[45 · Reconstruction from subset sums: effective bounds for Moser polynomials and two nonsingular zeros](papers/45-moser-polynomials/README.md)**  
Uniform Moser bounds, a root census through order 1024 and two grouped-moment exclusions give full classifications for 1,014 orders.  
26 pp. · Preprint · [PDF](papers/45-moser-polynomials/paper.pdf) · [TeX](papers/45-moser-polynomials/source/main.tex) · [Checks](papers/45-moser-polynomials/checks/results.txt)

**[47 · Small subconfigurations of Euclidean point sets: translates, frames and rational interpolation](papers/47-euclidean-decks/README.md)**  
Rational squared-distance ratios give orders 103 for full isometries and 55 for direct motions in space. A distinct frame bound uses the unbounded places of the generated group.  
26 pp. · Preprint · [PDF](papers/47-euclidean-decks/paper.pdf) · [TeX](papers/47-euclidean-decks/source/main.tex) · [Checks](papers/47-euclidean-decks/checks/results.txt)

**[53 · Minimum span on a product of lines and the trees of shortest circuits](papers/53-tensor-circuits/README.md)**  
Pairwise tests detect minimum span for connected product tensors. At excess δ at most 2δ factors need deleting, and this is sharp.  
10 pp. · Preprint · [PDF](papers/53-tensor-circuits/paper.pdf) · [TeX](papers/53-tensor-circuits/source/main.tex) · [Checks](papers/53-tensor-circuits/checks/results.txt)

**[54 · Constructing irreducible polynomials with prescribed initial coefficients and residues](papers/54-prescribed-irreducibles/README.md)**  
Over a fixed finite field there is a deterministic polynomial-time construction with given initial coefficients and a unit residue modulo a polynomial of logarithmic degree.  
10 pp. · Preprint · [PDF](papers/54-prescribed-irreducibles/paper.pdf) · [TeX](papers/54-prescribed-irreducibles/source/main.tex) · [Checks](papers/54-prescribed-irreducibles/checks/results.txt)

**[59 · Primitive elements on lines in quartic extensions](papers/59-quartic-lines/README.md)**  
The line and translate problems in quartic extensions have precisely 21 and 13 exceptional orders. At order 73 all 192 failing lines form one orbit.  
17 pp. · Preprint · [PDF](papers/59-quartic-lines/paper.pdf) · [TeX](papers/59-quartic-lines/source/main.tex) · [Checks](papers/59-quartic-lines/checks/results.txt)

## Algebraic combinatorics

**[18 · Permanent rank and the loss of injectivity in squarefree products](papers/18-squarefree/README.md)**  
Four counterexamples address L5, S4, R6 and S5 in the first version of Yu's preprint. Small witnesses extend to unbounded degree by cancellation in a commutative squarefree algebra.  
21 pp. · Preprint · [PDF](papers/18-squarefree/paper.pdf) · [TeX](papers/18-squarefree/source/main.tex) · [Checks](papers/18-squarefree/checks/results.txt)

**[19 · Joint kernels and exceptional parameters in the squarefree algebra](papers/19-joint-kernels/README.md)**  
The full joint kernel for two squarefree measurements resolves R3.2. A positive definite pencil on perfect matchings proves R7.2 for positive weights and yields interlacing and sharp endpoint bounds.  
14 pp. · Preprint · [PDF](papers/19-joint-kernels/paper.pdf) · [TeX](papers/19-joint-kernels/source/main.tex) · [Checks](papers/19-joint-kernels/checks/results.txt)

**[21 · Transversals of zero products in the set algebra](papers/21-transversals/README.md)**  
Zero disjoint convolution gives a transversal bound linear in one degree with the other fixed. For two pairs the characteristic-zero maximum is eight, or seven over the reals. For pairs against independent n-sets it is 3n+1.  
24 pp. · Preprint · [PDF](papers/21-transversals/paper.pdf) · [TeX](papers/21-transversals/source/main.tex) · [Checks](papers/21-transversals/checks/results.txt)

**[46 · Tables with fixed projections: sharp counts, disjoint replacements and the first gap](papers/46-exact-cover-gaps/README.md)**  
A connected family has at most 2^t+1 completions. With at most three choices per position the next count for t ≥ 3 is 3·2^(t−2)+2.  
19 pp. · Preprint · [PDF](papers/46-exact-cover-gaps/paper.pdf) · [TeX](papers/46-exact-cover-gaps/source/main.tex) · [Checks](papers/46-exact-cover-gaps/checks/results.txt)

## Discrete reconstruction

**[34 · Integer obstructions in permutation and three-column reconstruction](papers/34-integer-obstructions/README.md)**  
Any finite abelian group can occur as the obstruction to integer generation in two distinct counting models.  
23 pp. · Preprint · [PDF](papers/34-integer-obstructions/paper.pdf) · [TeX](papers/34-integer-obstructions/source/main.tex) · [Checks](papers/34-integer-obstructions/checks/results.txt)

**[37 · Large matchings from low-order marginals and domination in unitary Cayley graphs](papers/37-matchings-and-cycles/README.md)**  
Low-order marginals force a large matching at strength of order 1 + d/log k. The sampling estimates yield asymptotics for restricted total domination and cycles.  
23 pp. · Preprint · [PDF](papers/37-matchings-and-cycles/paper.pdf) · [TeX](papers/37-matchings-and-cycles/source/main.tex) · [Checks](papers/37-matchings-and-cycles/checks/results.txt)

## Coding and complexity

**[22 · Low-weight polynomial multiples and the fibres of translation counts](papers/22-polynomial-multiples/README.md)**  
A weight bound on polynomial multiples gives an NP-complete decision problem over each fixed finite field. Translation counts of sets in finite metabelian groups can realize every Boolean circuit fibre. Comparing two compact descriptions is coNP-complete.  
20 pp. · Preprint · [PDF](papers/22-polynomial-multiples/paper.pdf) · [TeX](papers/22-polynomial-multiples/source/main.tex) · [Checks](papers/22-polynomial-multiples/checks/results.txt)

## Files and attribution

[Offline catalogue source](index.html) · [Machine-readable catalogue](catalogue.json) · [File hashes](SHA256SUMS) · [Local utility](tools/library.py)

Archived works retain their original notices and terms. Individual papers acknowledge AI assistance. No additional collection-wide license is granted.
