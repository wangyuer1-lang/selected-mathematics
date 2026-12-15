[All papers](../../README.md)

# Anonymous substring compositions on a line and on a circle

**Yue Wang** · Signals, probability and information · 36 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Linear and cyclic substring data recover typical binary words, with different error bounds. A uniform worst-case ring bound is equivalent to a binary autocorrelation bound.

The uniform divisor-count bound remains open. A circular record forgets the origins of the windows and identifies dihedral images.

**MSC 2020**  68R15, 05A16, 94B05, 11R18

## Reproducing the checks

Python standard library and JDK 17 or later for the additional prime examples. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Enumerate binary strings through length 15. Test the gap constructions, periodic overlap counts, two-bit substitutions and the prime table. The case p = 13 covers 10,400,600 balanced words.

The linear and cyclic proofs are independent of the finite examples. The final enumeration in [the two-way reduction](checks/reduction.py) uses a source-file-capable Java runtime.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [28 · Sharp Fourier density bounds and stability for reflection-averaged correlations](../28-fourier-density/README.md)
- [31 · How many cosine sums determine a phase vector up to reversal?](../31-cosine-measurements/README.md)
