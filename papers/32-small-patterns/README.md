[All papers](../../README.md)

# What vertex-exposure words determine on six and seven vertices

**Yue Wang** · Vertex exposure · 23 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Eleven steps recover every induced pattern through order six, with a sharp obstruction at ten. Some seven-vertex counts fail even with full words.

Finite ranks use exact certificates. Of 1,044 individual seven-vertex counts, 200 are still undecided.

**MSC 2020**  05C60, 05C30, 05C85, 05E18

## Reproducing the checks

`networkx==3.6.1`, `numpy==2.4.2`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify component lists for two graphs with 13,515,090 vertices each, the difference of four in the six-cycle counts and 61 rows of the kernel projection. Independently generate the unlabelled graphs on seven vertices, then check 388 formulas and 41 base pairs.

The finite classifications distinguish formulas, explicit collisions and undecided cases. The last class should not be counted as a negative result.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
- [26 · Four tree exposure records are independent and the first dependence has order nine](../26-tree-mixtures/README.md)
