# Replaying the quartic calculations

Use Python 3.11 or later with assertions enabled. Run these commands from the directory containing the paper. Each comparison works in a private copy. The Java passes require a 64-bit JDK 21 or later on the search path.

| Command | What is established by the computation |
| --- | --- |
| `python -B checks/example73.py` | Evaluates the displayed order-73 example directly. The orbit has 192 distinct lines and no translate. No input files are needed. |
| `python -B checks/verify.py` | Repeats that check, the two sieve computations, tower input generation, explicit counterexamples, orbit powers and arithmetic consistency checks. Reads the saved Java outputs. |
| `python -B checks/verify.py --small` | Additionally reruns the independent quartic quotient search through order 199 and all multiplier intersections through order 73. |
| `python -B checks/verify.py --full` | Also repeats the projective search for all 621 fields. Use this mode for the complete computation. It requires a 3200 MiB heap and may run for over an hour. |

A successful default run verifies the [ordinary transcript](results.txt). Only the full run repeats every enumeration used in the two computer-assisted theorems. The printed elapsed times in the projective search vary. The two Java programs compare their output against the saved records row by row.

## Reading the evidence

* [Sieve, tower seeds and driver](engine/checks/quartic.py). The imported routines in [cubics.py](engine/checks/cubics.py) supply prime sieving and finite-field arithmetic. Its separate cubic entry point is outside this calculation.
* [Projective reduction](engine/checks/QuarticLines.java) uses the [field inputs](engine/results/quartic_seeds.csv). Each row of the [projective record](engine/results/quartic_lines.csv) gives the order, representatives certified at once, representatives requiring punctures, minimum and sum of the bounds, visited punctures, full line tests, and two possible obstructions. A dash means no obstruction was returned for that question. A field can stop after a bad translate is found.
* [Independent quotient program](engine/checks/QuarticAudit.java) checks the [affine record](engine/results/quartic_affine.csv), the [counts](engine/results/quartic_census.csv) and the [orbit list](engine/results/quartic_orbits.csv). A line orbit can contain a translate without every member being a translate. The 59 flagged orbits are counted among the 49,165 orbits.
* [Rational sieve and direct powers](engine/checks/quartic_audit.py) check the field reduction, witnesses and orbit representatives. The [summary](engine/results/quartic.json) gives the obstruction coordinates in the quadratic tower. The affine and orbit files instead use a direct quartic basis. Section 7 of the paper describes the encodings.

For a single range of the projective calculation, change to [engine](engine/) and run the following command. Both endpoints are included. The example checks the surviving orders between 200 and 600. This is a range check only.

```sh
java -Xmx3200m -XX:ActiveProcessorCount=1 checks/QuarticLines.java --range 200 600
```

The driver in this folder exposes only comparison modes. The underlying engine retains the original `--write` option for regenerating data. Use it only in a separate working copy, since it replaces the reference files.
