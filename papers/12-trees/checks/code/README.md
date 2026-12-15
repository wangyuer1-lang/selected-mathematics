# Integrated manuscript reproduction

Python 3.10 or later, standard library only. From the unpacked archive root:

```
python code/run_all.py
```

The runner executes 18 jobs (up to four subprocesses), fails on any assertion or nonzero exit, and writes code/output/ plus code/claims_map.csv. It requires no network, paper source, third-party library, or cached result. The complete R2 suite, including every graph through order nine, passed in 356.887 seconds on the preparation machine; timings vary.

The suite includes exact general-graph identities through six vertices, P3 critical pairing and full-tensor pruning, exhaustive small weighted-tree polynomial and centroid checks, rooted cut-law cross-checks, all finite U Section 8 ranges, the twelve-vertex strictness pair, the three-mark witness, the five-graph linear obstruction, and the hypergraph collision. Numerical scopes are recorded in JSON and claims_map.csv. General proofs are not inferred from finite searches.

upstream/ is an unchanged snapshot of the earlier public code. Its finite-rank thirteen-vertex theorem is omitted from the integrated paper; supplementary bounded-product and cut-jet checks are kept as cross-checks. check_specialization.py is the discovery program; the five-graph certificate is independently embedded in audit_certificates.py.

No new code license was selected on the author's behalf. The author must confirm the code license before publishing this revised archive under a new license.


## R1 independent falsification checks

falsification_checks.py imports no earlier checker. It generates all free trees through order 12, all rooted trees and rooted connected unicyclic graphs through order 8, every comparison graph with n=m through order 8, and all nonempty simple graphs through order 7. Modular evaluations certify separation, with exact integer fallback for any ties. Theorem D uses full integer counters and explicit Lie/shuffle certificates; the twelve-vertex U equality is recomputed by breadth-first components. Detailed output and seeds are in output/falsification_checks.json; output/irreducibility_witnesses.json stores the connected certificates.


## R2 exhaustive general-graph separation

all_graph_separation.py generates exact canonical classes by adding a minimum-degree vertex. The default standalone command stops at order eight; run_all.py explicitly passes --max-n 9 and repeats every catalogue and certificate from scratch. All 288266 classes of orders 1..9 are separated by two deterministic modular evaluations; no tie required exact integer fallback. It also verifies the complete P3 example and the P4/star distinguishing coefficient by literal permutations. Its evaluation and canonicalization routines reuse the independent R1 checker; it is not claimed to be a second independent implementation of those routines. Data are stored in output/all_graph_separation_9.json. The optional ninth-order time limit is 1800 seconds; run_all requires successful completion through order nine and will fail its scope assertion if that range is not completed.


## R3 unchanged-code rerun

The full 14-job, 40-assertion suite passed again in 311.797 seconds on the preparation machine. The mathematical code was unchanged; all catalogues and evaluations were recomputed. The complete order-nine catalogue has 274668 classes, and the total through order nine is 288266. Timing is machine-dependent and is recorded here and in output/reproduction_report.json.


## R6 direct extraction and full coefficient table

The main tree proof now extracts its connected-set polynomial directly from the exposure enumerator; it does not use the former leaf tower. Legacy leaf-tower and general tensor checks remain supplementary regression checks. direct_tree_extraction_checks.py compares word-side extraction with connected-subset enumeration for 30 inputs, and tests 276 branch-interchange configurations, including singleton attachments. additional_p3_checks.py compares connected-set polynomials globally across different underlying trees, rather than only within one fixed tree. export_strictness_table.py exports all 115 common U coefficients (total 4096) to output/strictness_coefficients.csv and JSON. Its optional --latex argument regenerates the manuscript table from exactly the same entries.

The complete R6 run passed all 16 jobs and 43 mapped assertions in 316.954 seconds on Python 3.12.14. The generated table contains 115 nonzero coefficients across 75 partitions; their sum is 4096. The CSV and JSON are the authoritative machine-readable coefficient records.


## R7 proof-detail checks

proof_detail_checks.py verifies every preorder-size signature through seven vertices (197 plane rooted trees), all 19415 entries of the correspondingly ordered pairing matrices, and the complete five-vertex path example: ghost signs and cancellation, two distinct star orders, the 2! normalization and all 15 connected intervals. It also verifies a scalar infinitesimal character with a degree-two commutator term and its convolution exponential on all 769 binary word pairs of total length at most six. These checks supplement the new written proofs.

The historical R7 run passed all 17 jobs and 46 mapped assertions in 319.08 seconds. Earlier R2/R3/R6 timings above describe historical runs. In R7 the coefficient certificate was Table 2; in R8 it moves to Supplementary Material S1, with unchanged data.


## R8 formal histories and singleton attachments

The current run passed all 18 jobs and 50 mapped assertions in 332.213 seconds. formal_history_checks.py pairs the un-erased word-side iterated cobracket with every Lyndon Lie probe in each occurring bidegree and compares the complete tensor coordinates with signed vertex histories: 74 cases, 6168 signed terms. It tests independently enumerated connected-set polynomials on 377 singleton gluing identities and 598 swaps (208 isomorphic cases), the full reduced coproduct on 196 word pairs, and 10650 adjacency identities across all 1099 labeled graphs of orders one through five. Finite checks supplement the general proofs.

The complete 115 coefficients are in output/strictness_coefficients.csv, .json and .tex; export_strictness_table.py regenerates all three. The TeX table is a fragment requiring booktabs and longtable in a surrounding LaTeX document. The original paper/sections/strictness_coefficients.tex is retained as a historical source fragment but is no longer included by the manuscript builder.
