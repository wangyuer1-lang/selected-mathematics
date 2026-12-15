[All papers](../../README.md)

# Vertex-exposure reconstruction of unicyclic graphs and pseudoforests

**Yue Wang** · Vertex exposure · 101 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

A computer-assisted proof recovers the cyclic order of the rooted attachments in any unicyclic graph and extends the result to pseudoforests. Ten reflection-averaged moments suffice for rational cyclic lists, and nine can fail.

Each component has at most one cycle. The tree extractions from paper 12 are cited explicitly. Sharpness at ten concerns rational lists.

**MSC 2020**  05C60, 05C05, 05E05, 43A25

## Reproducing the checks

`numpy==2.4.2`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Run 20 separate programs for short cycles, coefficient identities, interval ranks and overlap counts. The final minor of order five has determinant −80.

The opening dependency table and final verification guide distinguish lemmas proved in the paper, the cited tree results, and finite computations. Keep all subdirectories of [checks](checks/) together.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
- [14 · What two cuts of a vertex-exposure word can distinguish](../14-two-cuts/README.md)
- [17 · Reconstruction orders for rational signals under translation and inversion](../17-abelian-orders/README.md)
