[All papers](../../README.md)

# An unbounded hierarchy for anonymous graph readings with a shared last vertex

**Yue Wang** · Vertex exposure · 11 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For each h ≥ 2, connected graphs agree through h readings sharing one last vertex and differ at h + 1. Clique joins preserve the first disagreement.

These are exact laws. The separating event can be very rare. No minimality is claimed for order 183.

**MSC 2020**  05C60, 05C78, 05E18, 62H30

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check the counts of 183 vertices and 4,993 edges in each graph, third-order event numerators of 1,536 and 0, and 2,916 inversion terms per graph. Test 1,590 conditional count tables after adjoining vertices.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
- [10 · Strict State Hierarchies for Graph Homomorphism Polynomials](../10-state-hierarchies/README.md)
- [32 · What vertex-exposure words determine on six and seven vertices](../32-small-patterns/README.md)
