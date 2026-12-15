[All papers](../../README.md)

# Minimum span on a product of lines and the trees of shortest circuits

**Yue Wang** · Algebra, geometry and number theory · 10 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Pairwise tests detect minimum span for connected product tensors. At excess δ at most 2δ factors need deleting, and this is sharp.

The tree classification applies to shortest circuits. Connectivity is matroidal.

**MSC 2020**  15A69, 05B35, 14N07

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Enumerate 141,582 projective subsets, 31,655 normalized column families and 5,740 trees. Test the examples formed by joining triangles.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [35 · Local and global identification of separated product mixtures](../35-product-mixtures/README.md)
- [26 · Four tree exposure records are independent and the first dependence has order nine](../26-tree-mixtures/README.md)
