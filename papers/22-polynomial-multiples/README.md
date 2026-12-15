[All papers](../../README.md)

# Low-weight polynomial multiples and the fibres of translation counts

**Yue Wang** · Coding and complexity · 20 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

A weight bound on polynomial multiples gives an NP-complete decision problem over each fixed finite field. Translation counts of sets in finite metabelian groups can realize every Boolean circuit fibre. Comparing two compact descriptions is coNP-complete.

Polynomials have explicit coefficients with a unary or polynomially bounded degree limit. Group sets have compact descriptions. The complexity statements do not apply automatically to expanded lists.

**MSC 2020**  94B05, 68Q17, 05E18, 12E10

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Recompute 64 labels for the six-bit example and test all Boolean functions on three bits. Check 171 squarefree masks, 168 symbolic masks and the rank-one criterion over four small fields.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [17 · Reconstruction orders for rational signals under translation and inversion](../17-abelian-orders/README.md)
- [06 · Exponential ambiguity from the signs of Walsh coefficients](../06-walsh-signs/README.md)
