[All papers](../../README.md)

# Four tree exposure records are independent and the first dependence has order nine

**Yue Wang** · Vertex exposure · 18 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Any four distinct tree word laws are independent. Mixtures of at most two tree types are identifiable, and the first linear dependence occurs at order nine.

Exact distributions are assumed. The smallest possible support of a relation over all orders is left open.

**MSC 2020**  05C60, 05C05, 16T30, 62H30

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

In addition to modular elimination and integer coefficient checks, enumerate all 4,354,560 orders of the twelve nine-vertex examples and compare both sides on all 1,205 words in their combined support.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
- [13 · Vertex-exposure reconstruction of unicyclic graphs and pseudoforests](../13-unicyclic/README.md)
- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
