[All papers](../../README.md)

# Chromatic symmetric functions distinguish uniform subdivisions of trees

**Yue Wang** · Colorings and graph invariants · 11 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Replacing every edge of a tree by a path of the same length d ≥ 2 gives a tree determined among all trees by its ordinary chromatic symmetric function. Two explicit centroid sums suffice on the original tree.

The signed relations rule out certain linear readouts on the original trees. They do not give a pair of trees with equal chromatic symmetric functions.

**MSC 2020**  05C15, 05C05, 05C31, 05C60

## Reproducing the checks

`networkx==3.6.1`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check the recognition formula on 13,187 trees, with 1,316 tests of the path identity and 10,892 tests of the centroid identity. Verify three integer relations on 127 trees of order 17.

[Integer relations](checks/relations.txt) and [a standalone checker](checks/obstruction.py) certify the obstruction in the last section. This part needs no external package.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [03 · Chromatic symmetric reconstruction with repeated rooted forests](../03-chromatic-forests/README.md)
- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
