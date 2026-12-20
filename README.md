# When averaging beats the last gradient iterate: exact answers for two steps and a one-dimensional obstruction

Anonymous · 20 December 2026 · [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/) for the text and data; the original code is released under the MIT licence (see `verify/LICENSE-CODE`).

Version 0.1.0-candidate (unrefereed research candidate). DOI [10.5281/zenodo.25459872](https://doi.org/10.5281/zenodo.25459872) for this version; [10.5281/zenodo.25459871](https://doi.org/10.5281/zenodo.25459871) for all versions. Evidence Press page: <https://evidencepress.org/releases/gradient-descent-averaging-two-steps/>. Citation metadata: `CITATION.cff`; licences by component: `LICENSES.md`.

[Read the paper](paper/averaging.pdf) or open the [LaTeX source](paper/averaging.tex).

Gradient descent with prescribed steps may report any fixed average of its iterates instead of the last one. Theorem 1 decides, for one or two positive steps of any size and for both the objective gap and the gradient norm, whether some average has a strictly smaller worst case than the last iterate: this happens exactly when the last iterate is strictly worse than the Luner–Grimmer benchmark, and for two steps exactly when one of three closed-form quantities exceeds it. The weights are fixed before the objective is known. The theorem does not compute the optimal average. The answer for one and two steps is the same in every dimension. Theorem 2 shows that with four steps the dimension can change the answer: for the gradient norm and the steps (2, 5/2, 1, 7/10), and for a family of longer schedules, the last iterate on the real line has worst case 5LR/26, above the benchmark 5LR/36, yet every other fixed average is strictly worse on the line; in every dimension d ≥ 2 the last iterate is worse (at least LR√(5/23), with equality for the four-step schedule) and a fixed average improves on it. Section 4 gives reductions valid for any number of steps. For three or more steps the equivalence is stated as Conjecture 1 in the dimension-free sense, with numerical evidence at three steps; the fixed-dimension norm version is false for d = 1.

The work was produced with substantial AI assistance and checked internally by exact replays and adversarial model review. It has not been peer reviewed or formalized in a proof assistant.

- [AI index](AI_INDEX.md) summarizes the claims, their status and where each piece of evidence lives.
- [Verification guide](verify/README.md) covers dependencies, the exact calculator, the polynomial checks and the optional numerical experiments.
- [Checks by issue](CHECKS.md) links each proof obligation to its treatment, scope and negative controls.
- [SHA-256 manifest](verify/SHA256SUMS) lists all other release files relative to `verify/`. Extract the entire archive, preserving the directory structure.

Run `cd verify` and `./verify.sh full` after installing the dependencies. No numerical optimizer is required. The four-step checks (`verify/obstruction.py`, `verify/obstruction_controls.py`) use only the Python standard library. The tests use the supplied PDF as a hashed artifact. To build a separate PDF with TeX Live, run the following from the release root (the source finds the figure from either the release root or `paper/`).

```sh
mkdir -p build
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper/averaging.tex
```

The build directory keeps local PDF metadata and auxiliary files separate from the distributed files. A local build can have a different PDF digest.
