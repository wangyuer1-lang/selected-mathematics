[All papers](../../README.md)

# Large matchings from low-order marginals and domination in unitary Cayley graphs

**Yue Wang** · Discrete reconstruction · 23 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Low-order marginals force a large matching at strength of order 1 + d/log k. The sampling estimates yield asymptotics for restricted total domination and cycles.

The group application requires a fixed Fourier decay exponent, many distinct prime factors and feasible multiplicities.

**MSC 2020**  05B15, 05D15, 05C69, 05C45, 11B30

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check the row-deletion formula and the positive-weight correction. Two methods verify minimal examples modulo 30. The second examines 1,245,600 support sets of sizes six, seven and eight.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [34 · Integer obstructions in permutation and three-column reconstruction](../34-integer-obstructions/README.md)
- [21 · Transversals of zero products in the set algebra](../21-transversals/README.md)
