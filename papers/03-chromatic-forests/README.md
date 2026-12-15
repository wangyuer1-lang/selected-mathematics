[All papers](../../README.md)

# Chromatic symmetric reconstruction with repeated rooted forests

**Yue Wang** · Colorings and graph invariants · 11 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Choose one rooted forest. At each vertex v of a base tree, attach k − deg(v) copies. The ordinary chromatic symmetric function determines the resulting tree among all trees.

The same forest is used at every vertex. Sharpness of the truncation bound is proved in an abstract polynomial class.

**MSC 2020**  05C31, 05C05, 05C60, 05E05

## Reproducing the checks

`networkx==3.6.1`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Run six checks on the power-sum matrix, truncation, one and two blocks, triangular substitution and centroids. The finite tests include 3,046 rooted forests.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [16 · Chromatic symmetric functions distinguish uniform subdivisions of trees](../16-uniform-subdivisions/README.md)
- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
