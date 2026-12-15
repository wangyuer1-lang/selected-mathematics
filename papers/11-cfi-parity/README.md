[All papers](../../README.md)

# Exact CFI Parity Formulas for Spin Models

**Yue Wang** · Colorings and graph invariants · 29 pages · [Zenodo record](https://doi.org/10.5281/zenodo.23230668) · [Archive metadata](record.json)

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For uncolored CFI graphs the two-spin parity response has an exact product formula. On cubic bases the Tutte polynomial determines the Potts parity response precisely at positive integer state counts up to four.

The four-state cutoff concerns the specified parity response on cubic bases. General bases have separate degree hypotheses.

**MSC 2020**  05C31, 05C60, 05C21

## Reproducing the checks

`sympy==1.14.0`, `networkx==3.6.1`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Compare the original PDF with the DOI record and check the provenance against the SHA-256 digest of the GitHub release archive for version 1.0.0. The seven verification programs include comparisons with independent calculations.

The certificate bundle is the [v1.0.0 release](https://github.com/wangyuer1-lang/cfi-parity-certificates/releases/tag/v1.0.0). The runner works in a temporary directory, leaving the archived files unchanged.

The archived manuscript has the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license recorded at Zenodo. The PDF hash is given in [record.json](record.json).

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [10 · Strict State Hierarchies for Graph Homomorphism Polynomials](../10-state-hierarchies/README.md)
- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
