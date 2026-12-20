# AI index: When averaging beats the last gradient iterate (two steps, and a one-dimensional obstruction)

A guide for automated readers and assistants. Everything below refers to files in this archive.

## What the work claims

- **Theorem 1** ([paper](paper/averaging.pdf), §3; source [averaging.tex](paper/averaging.tex)). For gradient descent with one or two prescribed positive normalized steps on L-smooth convex functions with ‖x₀ − x*‖ ≤ R, a fixed convex combination of the iterates has a strictly smaller worst case than the last iterate if and only if the last iterate's worst case is strictly above the benchmark H(s) (LR²/(2+4s) for the objective gap, LR/(1+s) for the gradient norm, s the sum of the steps). For two steps (a, b) this holds iff max{(a−1)²(b−1)², (b−1)²/(1+a)², (a−1)²H(b)} > H(a+b) in normalized squared units. Otherwise the last iterate is the unique best average. All of this holds in every fixed dimension d ≥ 1, with the same test and weights. One step: the optimal output is the effective step min(h, B), B = 3/2 (gap) or √2 (norm).
- **Theorem 2** (§14). Gradient norm, steps (2, 5/2, 1, 7/10), and more generally (2, 5/2, 1, b₁,…,b_m) with b_j > 0, Σb_j = 7/10, b₁ ≥ 2/3. (i) In dimension one the worst final gradient norm is exactly 5LR/26, above the benchmark 5LR/36, and every other fixed average has a strictly larger worst case (for N = 4 by at least LR·7(1−σ₄)/13572). (ii) In every dimension d ≥ 2 the last iterate's worst case is at least LR√(5/23) (equal for N = 4), and the average (7x₁+8x₂)/15 has worst case at most 3LR/7. So the fixed-dimension converse is false for d = 1, N ≥ 4.
- **Proposition 6** (§13): at (a, b) = (9/5, B) every improving average has all three weights positive.
- **Propositions 1–2** (§4): reductions and a sufficient condition valid for any number of steps; slack mixing for the gap.
- **Conjecture 1** (§15): the same equivalence for every N in the dimension-free sense (worst case over all dimensions, as computed by performance estimation), both metrics. Not proved; numerical performance-estimation tests at N = 3 found no counterexample. Theorem 1 holds in every fixed dimension; the fixed-dimension norm version fails for d = 1 and N ≥ 4 (Theorem 2); the gap in fixed dimension, the norm for fixed d ≥ 2, and d = 1 with N = 3 are open.

## Status and provenance

Version 0.1.0-candidate, DOI 10.5281/zenodo.25459872 (all versions 10.5281/zenodo.25459871).

Written proofs in the paper. Algebra and sign conditions of Theorem 1 and Propositions 3–6 are replayed by exact programs (SymPy identities, 96 Z3 real-arithmetic implications plus 2 SymPy-decided identities, exact finite Gram tests, negative controls). Theorem 2 is a written proof whose finite parts for N = 4 (scalar bound, witnesses, margins, rational dual certificates, planar projection inequalities) are replayed in exact rational arithmetic by `verify/obstruction.py` with 17 negative controls; longer tails are written proof only. Propositions 1–2 are written proofs only. AI-assisted; internally checked by exact replay and adversarial model review; not peer reviewed; not formalized in a proof assistant. The one-step curve for steps up to 2 is known (see the paper's related-work section); no priority claim is made.

## Where to look

- [README.md](README.md): overview and build command.
- [CHECKS.md](CHECKS.md): each proof obligation, the programs that check it and their negative controls.
- [verify/README.md](verify/README.md): replay instructions (`./verify.sh quick|full`, CPython ≥ 3.13, SymPy 1.14.0, mpmath 1.3.0, Z3 5.1.0).
- [verify/certificate.py](verify/certificate.py): exact calculator for one schedule, e.g. `python3 -B -O certificate.py G 9/5 sqrt2`.
- [verify/regions.py](verify/regions.py), [verify/verify.py](verify/verify.py): the region implications and identities.
- [verify/pepn.py](verify/pepn.py), [verify/n3_search.py](verify/n3_search.py), [verify/n3_boundary.py](verify/n3_boundary.py), [verify/n3_recheck.py](verify/n3_recheck.py): three-step numerical evidence; data in [verify/n3_random.json](verify/n3_random.json), [verify/n3_near.json](verify/n3_near.json), [verify/n3_boundary.json](verify/n3_boundary.json), [verify/n3_recheck.json](verify/n3_recheck.json).
- [verify/obstruction.py](verify/obstruction.py), [verify/obstruction.json](verify/obstruction.json), [verify/obstruction_controls.py](verify/obstruction_controls.py): exact replay of Theorem 2 (standard library only).
- [verify/retune.py](verify/retune.py) and [verify/retune.json](verify/retune.json): best average found versus best shortened schedule at the examples (re-tuning wins there).
- [verify/figure.py](verify/figure.py) draws [paper/regions.pdf](paper/regions.pdf) from the closed-form test.
- [verify/SHA256SUMS](verify/SHA256SUMS): digests of every other file.

## Licences

Text and data CC0 1.0. Original code MIT ([verify/LICENSE-CODE](verify/LICENSE-CODE)).
