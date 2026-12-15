[All papers](../../README.md)

# Vertex-exposure words distinguish all trees

**Yue Wang** · Vertex exposure · 53 pages · [Zenodo record](https://doi.org/10.5281/zenodo.23002990) · [Archive metadata](record.json)

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Vertex-exposure words distinguish each finite tree among all finite simple graphs. The proof develops weighted forest extraction, marked edge deletions and recovery of the rooted attachments on a single cycle.

This is the original archived version. The general injectivity question has counterexamples in paper 02. The five-graph obstruction rules out a universal linear specialization considered in an earlier preprint.

**MSC 2020**  05C60, 05C05, 05C31, 16T30

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check the archived PDF against its recorded SHA-256 digest. The 18 tasks and 50 comparisons include the five-graph linear obstruction and rooted extraction. This edition uses English column headings in the verification table and its two generators.

The archived PDF is preserved byte for byte. Its title and author are taken from the printed first page and the matching source. Keep [e-jc.sty](source/e-jc.sty) beside the TeX file.

The archived manuscript has the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license recorded at Zenodo. The PDF hash is given in [record.json](record.json).

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [13 · Vertex-exposure reconstruction of unicyclic graphs and pseudoforests](../13-unicyclic/README.md)
- [01 · Vertex-exposure reconstruction of cacti with triangles and squares](../01-short-cacti/README.md)
- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
