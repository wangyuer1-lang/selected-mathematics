[All papers](../../README.md)

# Additive entropy, Weyl coefficients and stabilizer fidelity

**Yue Wang** · Signals, probability and information · 19 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

A logarithmic entropy bound on groups of bounded exponent feeds into an inverse theorem for stabilizer fidelity. Uniform type classes give a converse.

The exponent 26 uses squared overlap for pure qubit states and Liao’s lemma. Optional refinements have separate inputs.

**MSC 2020**  11B30, 94A17, 81P45, 20K01

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Run 24 pure states, 18 binary fibres and four odd-prime cases. Check 2,033 interval identities, 1,197 triangular transformations and the coefficient margins.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [28 · Sharp Fourier density bounds and stability for reflection-averaged correlations](../28-fourier-density/README.md)
- [31 · How many cosine sums determine a phase vector up to reversal?](../31-cosine-measurements/README.md)
