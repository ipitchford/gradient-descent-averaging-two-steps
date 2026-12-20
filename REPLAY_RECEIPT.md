# Release replay

The candidate package was replayed once, from a fresh extraction of a ZIP of the candidate tree, before the DOI was inserted.
The frozen release differs from the replayed bytes only as follows: the DOI and version line were added to `README.md`,
`AI_INDEX.md` and `paper/averaging.tex`; the PDF was rebuilt from that source (23 pages, every label and page number
unchanged); `verify/SHA256SUMS` was updated for those four files; and records were added (`CITATION.cff`, `.zenodo.json`, `RESEARCH_GATES.json`, `LICENSE`, `LICENSES.md`,
`PROVENANCE.md`, this receipt, the CI workflow, `.gitignore`, and a root `SHA256SUMS` covering every file). No code or data
file changed.

- Replayed ZIP: SHA-256 `412ec51f2eaf7e857e9ff3638c6772be4f46d3fb24b2a9997f2a64a4b7033217`.
- Started 2026-12-20T19:12:10Z; ended 2026-12-20T19:13:05Z (UTC).
- Machine: Apple M2 8 cores, 16 GB; Python 3.13.5 (CPython), SymPy 1.14.0, mpmath 1.3.0; Z3 version 5.1.0 - 64 bit; pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026).
- The Python environment was on the internal disk (on the external working volume, slow imports can trip the 90 s
  per-fault limit of `controls.py`).
- BLAS and OpenMP threads: 1; `PYTHONOPTIMIZE` unset; `PYTHONDONTWRITEBYTECODE=1`.

## Results

1. Both SHA-256 manifests (root and `verify/`) matched before the run.
2. `./verify.sh full` exited 0 after 49 s on this machine (working files on an external drive) and ended with `PASS full`:
   36-file manifest and syntax check (no assertion statements); algebra and direct cases; the exact four-step obstruction
   checks of `obstruction.py` (720 and 120 signed cone identities, the rational dual certificate for 5/23, the planar
   inequalities); 98 region checks with 98 false alternatives rejected (each found satisfiable); 24 negative runs (12 faults
   under plain Python and under `-O`, each failing with its intended diagnostic); the 17 negative controls of
   `obstruction_controls.py`; archive consistency and four numerical-record controls. Every Python step of `verify.sh`
   runs under `python -B -O` by design.
3. The exact calculator (`certificate.py A 9/5 6/5` and `certificate.py G 9/5 sqrt2`) and `obstruction.py` gave identical
   output under plain `python -B` and under `python -B -O`.
4. The paper was rebuilt with the README command (latexmk, pdfLaTeX, `-halt-on-error`, from the release root) on a separate
   extraction: 23 pages, no overfull boxes, and the text of the rebuilt PDF equals the text of the shipped PDF.
5. No shipped file was changed by the run.

## Other runs

- After the DOI insertion, `./verify.sh quick` was run on the release tree with the updated manifest.
- Research CI on GitHub (ubuntu-24.04, CPython 3.13.5, Z3 5.1.0 release binary with its digest checked) checks `SHA256SUMS`
  and runs `./verify.sh quick`; see the repository's Actions page.

Timing lines are reported for information and are not compared between runs. This is a replay by the producer, not an
independent reproduction.
