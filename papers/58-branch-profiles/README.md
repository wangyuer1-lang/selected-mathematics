[All papers](../../README.md)

# Recovering the one-cut profiles of all largest centroid branches

**Yue Wang** · Colorings and graph invariants · 8 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

With at least three equally largest centroid branches, the chromatic symmetric function recovers the multiset of their full one-cut count vectors.

A vector can have several rooted realizations. A uniquely realized row suffices for full reconstruction under the theorem's hypotheses.

**MSC 2020**  05C05, 05C31, 05C60, 05E05

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check the linear and complementary terms for rooted trees through order ten. Compute truncated integer products for 9,467 candidate forests across 36 parameter sets and verify the six-vertex example with a shared row.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [42 · Two identical centroid branches with an unknown remaining forest](../42-centroid-twins/README.md)
- [26 · Four tree exposure records are independent and the first dependence has order nine](../26-tree-mixtures/README.md)
- [49 · Cut profiles of chains of trees: reversal and the first distinguishing partition](../49-chains-of-trees/README.md)
