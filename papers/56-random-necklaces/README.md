[All papers](../../README.md)

# Random binary necklaces from pair counts: opposite pairs, triples and compatible quotients

**Yue Wang** · Signals, probability and information · 58 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Pair counts determine typical necklaces at even lengths and multiples of three up to the stated symmetries. Several simultaneous quotients sharpen the error for further divisibility classes.

All displacements are observed. The results do not cover arbitrary primes or imply a sampling threshold.

**MSC 2020**  60C05, 05C60, 43A75, 11B30, 94A15

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify the integer certificates for lists, opposite pairs, triple histograms, encodings and multiple quotients. Check 990 primitive changes at length 15 separately.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [44 · Anonymous substring compositions on a line and on a circle](../44-line-and-ring/README.md)
- [51 · Low bits of pair counts on the Boolean cube: precision and reflection](../51-walsh-precision/README.md)
- [52 · Robust recovery from sampled higher-order correlations on finite abelian groups](../52-sampled-translates/README.md)
