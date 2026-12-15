[All papers](../../README.md)

# Two identical centroid branches with an unknown remaining forest

**Yue Wang** · Colorings and graph invariants · 14 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

A tree with two identical largest centroid branches is determined under either a remaining-mass bound or a local rooted-subtree criterion.

The two largest branches must agree as rooted trees. The other branches are unknown. Failure of the test is inconclusive.

**MSC 2020**  05C05, 05C31, 05C60

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check 120,185 derivative expansions and 2,886 terminal cases. Compare 18,042 targets with 1,297,416 candidate combinations and test truncation modulo two for orders 2 to 11.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [03 · Chromatic symmetric reconstruction with repeated rooted forests](../03-chromatic-forests/README.md)
- [16 · Chromatic symmetric functions distinguish uniform subdivisions of trees](../16-uniform-subdivisions/README.md)
- [26 · Four tree exposure records are independent and the first dependence has order nine](../26-tree-mixtures/README.md)
