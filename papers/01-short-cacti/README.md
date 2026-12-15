[All papers](../../README.md)

# Vertex-exposure reconstruction of cacti with triangles and squares

**Yue Wang** · Vertex exposure · 20 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

The multiset of vertex-exposure words determines every cactus whose cycles are triangles or squares, without a bound on the number of cycles or the depth of attachment.

The restriction is on each cycle length. This leaves longer cycles in general cacti open.

**MSC 2020**  05C60, 05C31, 05C05, 05C30

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Compare 40 word and marked-tree evaluations, classify 18,756 central mass lists and test six equations for the positions of the blocks.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
- [13 · Vertex-exposure reconstruction of unicyclic graphs and pseudoforests](../13-unicyclic/README.md)
- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
