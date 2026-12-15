[All papers](../../README.md)

# What two cuts of a vertex-exposure word can distinguish

**Yue Wang** · Vertex exposure · 14 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For each t an explicit family of 2ᵗ unicyclic graphs agrees in every two-state model. A single positive evaluation of two nested cuts separates them and admits an arithmetic decoder.

The first one-cut and two-state collisions occur at orders nine and twelve. The positive evaluation has been checked on all unicyclic graphs at each fixed order through eighteen.

**MSC 2020**  05C60, 05C31, 05C38, 05C22

## Reproducing the checks

`networkx==3.6.1`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Run four programs to compare coefficient tables through order 12, verify 3,861,222 classes through order 18 by orbit counting and check all paired assignments in the six-layer construction.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [13 · Vertex-exposure reconstruction of unicyclic graphs and pseudoforests](../13-unicyclic/README.md)
- [10 · Strict State Hierarchies for Graph Homomorphism Polynomials](../10-state-hierarchies/README.md)
- [15 · What three positions of a vertex-exposure word determine](../15-three-positions/README.md)
