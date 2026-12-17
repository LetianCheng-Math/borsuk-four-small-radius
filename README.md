# Five-part Borsuk partitions at small radius in four dimensions

**Partial result · Computer-assisted research draft · Letian Cheng · 17 December 2026**

[Paper](output/pdf/paper.pdf) · [LaTeX](paper.tex) · [Verifier](verify.cpp) · [Recorded run](run.txt) · [Three-phase example](obstruction.py) · [Prior work and branch search](literature/README.md)

The four-dimensional Borsuk problem remains open. Write $D>0$ for the diameter of a bounded subset of $\mathbb R^4$ and $R$ for its minimum enclosing radius.

**Theorem 1 in the draft.** If $R^2/D^2\le 0.30936$, the set admits a partition into at most five parts with each diameter strictly below $\sqrt{309360/309361}\,D$.

[Pullagurla](https://doi.org/10.5281/zenodo.24829824) established the small-radius result up to 0.30920. [Xiang](https://hexagonmath.org/2612.02070v1) reached 0.30922 and covered the large-radius range starting at 0.36635. The new argument chooses an intermediate rotation from a table indexed by a transverse coordinate and uses the norm identity in bounding products. The general interval $0.30936<R^2/D^2<0.36635$ remains unresolved.

**Proposition 2.** At 0.30943, two fixed pairs and three fixed contacts can be completed to a nine-point example for any selected intermediate phase. The last two points may change with that phase. This demonstrates a limitation of choosing one intermediate phase from the fixed data. It gives no counterexample to the Borsuk problem.

## Reproduction

A compiler with signed 128-bit integers and binary64 doubles is needed. The recorded run used MinGW-w64 GCC 13.2.0. Use standard floating-point semantics.

```sh
g++ -std=c++17 -O3 -ffp-contract=off verify.cpp -o verify
./verify
python3 obstruction.py
```

The first program checks all 18 cases. A successful run ends with `ALL PASS r=309360/1000000 threshold=309361/1000000`. The search can also run one test by number from 0 through 17. The floating-point simplex routine suggests parameters. Pruning and bound changes use integer inequalities on a dyadic grid. An unresolved node causes a nonzero exit. Node counts may vary by compiler.

The second program uses only Python's standard library. It checks the 33 signed bounds in the last two sections. Run `python3 consistency.py` to compare the tables in the manuscript with both programs and to check the recorded counts. To rebuild the PDF, install pdfLaTeX and the Python packages reportlab, pypdf and PyMuPDF, then run `python3 build.py`.

The geometric argument and its translation to the verifier are presented for review. The draft and programs were developed with AI assistance. They have not undergone independent peer review or formal proof checking.
