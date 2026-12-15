[All papers](../../README.md)

# Random rectangle counts: typical lists, universal separation and a Poisson law

**Yue Wang** · Signals, probability and information · 25 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Random rectangles identify a uniform permutation near 2n queries. Universal injectivity occurs near 4n, with a Poisson law for surviving differences.

The precise universal limit concerns perfect matchings. The sparse-table list law has its own degree hypothesis.

**MSC 2020**  05A05, 05C70, 60C05, 60F05, 94A17

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check occupancy moments, sparse tables and disclosures, repeated-difference matrices, Fourier examples and numerical transition probabilities.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [34 · Integer obstructions in permutation and three-column reconstruction](../34-integer-obstructions/README.md)
- [46 · Tables with fixed projections: sharp counts, disjoint replacements and the first gap](../46-exact-cover-gaps/README.md)
- [52 · Robust recovery from sampled higher-order correlations on finite abelian groups](../52-sampled-translates/README.md)
