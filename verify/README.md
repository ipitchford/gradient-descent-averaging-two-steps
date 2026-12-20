# Replaying the averaging certificates

Run from this directory with the sibling `paper/` directory and the two parent Markdown files present. Use a POSIX shell and CPython 3.13 or later (tested with 3.13.5; the startup check enforces 3.13 or later). The exact Python dependencies are SymPy 1.14.0 and mpmath 1.3.0. A separate [Z3 5.1.0](https://github.com/Z3Prover/z3/releases) executable is required for the real polynomial queries. Use the command-line executable, with no Python binding. The version check runs before the queries.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
z3 --version
./verify.sh quick
./verify.sh full
```

The variables `PYTHON` and `Z3` can name alternative executable paths. After dependencies are installed both replays are offline, sequential and read-only. The shell sets numerical thread limits to one. Each solver subprocess has a 1,024 MB memory limit and a 45 second timeout. Missing files, different file hashes, unrecognized solver responses, timeouts and failed checks cause nonzero exit. A timeout is inconclusive. A different interpreter or platform may change runtimes. The replay checks the two Python library versions and Z3, and prints the Python version.

## What runs

1. Both modes first run `startup.py`, which validates the SHA-256 manifest, requires its exact file list, parses the Python sources, rejects Python assertion statements and checks the interpreter and the two package pins. The manifest covers 36 files, including the paper, its figure and the archived numerical data. It provides integrity checks within this distribution, not external authentication.
2. `verify.py` checks rational identities, the rank change and finite witnesses. It reconstructs the interpolation residual with independent output variables. `finite()` covers 32 distinct pairs of schedule and metric. `exact_examples()` separately checks the four tabulated lower bounds, rates and weight triples. The identity count includes scalar comparisons in the example routines alongside symbolic equalities. General sign implications are separate.
3. `regions.py` states 98 exact implications. For 96 of them it asks Z3; the two goals `G.mix.vary.0` and `G.mix.vary.1` reduce to identities that SymPy decides before the solver is called, and the final summary line reports this split. It uses the same weight constructors as the calculator for the benchmark branches and mixed regimes. In each cell the base domain is polynomial. Each remaining comparison is put over a common denominator. A bad denominator or a failed implication is a counterexample. Only `unsat` passes. Exact integer expressions and real variables go to `qfnra-nlsat`, without floating-point sampling. The algebraic cutoff is the root above 1 of the defining equation.
4. Full mode also requires a genuine `sat` result on the valid domain for a designated false alternative to every implication. It runs 12 further faults in separate processes twice, under ordinary Python and `-O`, checking both status 1 and the intended diagnostic. A crash or a missing solver cannot count as a successful control.
5. Both modes run `obstruction.py` (Theorem 2, standard library only), and full mode also runs `obstruction_controls.py`, which requires 17 corrupted inputs or false bounds to be rejected in separate isolated `-O` interpreters. See the section on four steps below.
6. Both modes run `data.py` to check archived numerical records, reported counts and four data corruptions in memory. This is a consistency test of stored evidence. Neither exact verifier imports CVXPY or uses a numerical score as a hypothesis.

### Inspecting a check

```sh
python3 -B -O regions.py --emit G.slow.psd.H
python3 -B -O regions.py --only PD. --controls
python3 -B -O regions.py --fault PD.cutoff
python3 -B -O verify.py --fault rank
```

The last two commands intentionally fail with `PD.cutoff counterexample` and `row order`. The normal suite catches only expected failures. The emitted SMT-LIB query is the counterexample search. `--only` filters names by substring.

The solver checks finite lists of implications on entire real regions. For example, the last benchmark branch uses symbolic identities for the block entries, sign tests for the pivot and surplus, then the generic `matrix.Z` test. The shortening proof uses independent scalar inequalities with the substitutions in §12 of the paper. The program does not infer these substitutions from mathematical prose.

The norm proof has a direct polynomial check. In coordinates ordered as `(u-y, y, omega, x)`, `leading()` identifies the constant block and the derivative restricted to its kernel from the full output residual. Dividing the kernel rows by epsilon leaves a block triangular constant matrix. The four orders are `0,0,0,1` below the cutoff and `0,0,1,2` at it. The two-dimensional corner is computed in the quadratic field. The signs of the factors, the coefficient tail bound and the varying weights are checked in `regions.py`. This proves eventual strict positivity for each schedule without a common step-independent lower bound on admissible epsilon. The written proof supplies smoothness, convexity, the linear algebra argument and its interpretation for all dimensions. The checks trust the encodings, Python, SymPy and the real solver. There is no proof-assistant kernel or independent proof trace checker.

## Four steps (Theorem 2)

```sh
python3 -I -B -O obstruction.py
python3 -I -B -O obstruction_controls.py
```

`obstruction.py` reads `obstruction.json` and uses only integers and `fractions.Fraction`; it raises an error, never an assertion, on any failed check. For the steps (2, 5/2, 1, 7/10) it proves the scalar bound 5/26 on the final gradient by enumerating every order of the sites x₀,…,x₄ and the minimizer (minimizer before x₀ after reflection), using monotonicity of g and x − g along the order, and finding exact nonnegative coefficients for both signs (720 identities; 120 for the three-step prefix and the bound 1/2). Coefficients come from a rational phase I simplex routine and are rechecked independently. It also evaluates both witness runs at the plateau level 5/26, the convex separation margins 7/2262, 7/2262, 17/52, 7/52, 0, and the explicit-penalty arithmetic. The dual file gives, for each of the bounds 9/49 (one step of 4/3), 9/19 (three steps) and 5/23 (four steps), triples (source site, destination site, multiplier of 2I); the minimizer is the last site. The script checks signs, indices and function-value cancellation and then positive semidefiniteness by exact symmetric elimination, rejecting a nonzero row at a zero pivot. It finally checks all vertex projection inequalities of the planar instances. Reference output: the last line is `PASS`, and the controls end with `PASS: 17 negative controls`. Runtime is about one second each.

## Exact calculator

```sh
python3 -B -O certificate.py A 9/5 6/5
python3 -B -O certificate.py G 9/5 sqrt2
```

Choose `A` for twice the normalized objective gap or `G` for the squared normalized gradient norm. Steps must be positive rationals or the exact alias `sqrt2`. The theorem allows arbitrary positive real steps. The CLI has a smaller input language so all order tests can use exact arithmetic in the quadratic field.

- `lower` bounds the original last score from below. `upper` bounds the returned output from above. Their difference certifies gain, or they agree in the no-gain branch.
- `weights` lists the coefficients on the initial, first and last points. The dual uses ordered pairs, with index 3 for the minimizer.
- In the convexity case the dual is for the original endpoint at rate `lower`. Section 9 converts its slack to the returned upper bound. A one-step reduction uses Proposition 3 and has no dual in the calculator. Other cases give the dual at the returned output.
- The finite Gram checks use all principal minors for semidefiniteness. The norm halving loop requires strict leading minors and nonnegative weights. Its termination follows from the polynomial argument, even at the cutoff.

## Optional numerical work

```sh
python3 -m pip install -r requirements-discovery.txt
python3 -B crosscheck_random.py --out random-local.json
python3 -B scan.py
```

These commands are outside the proof replay. The random driver requires a new output path. The scan writes `simplex-local.json`. Neither default output changes a distributed data file.

The random driver constructs its own Gram problem with sites for the minimizer, all three iterates and the output, always with its own output value and gradient. It uses CVXPY and Clarabel with one thread. The stored `random.json` records the generator, seed 3, solver versions, 200 pairs drawn by NumPy's default PCG64 generator from the square [0.2,3)², and both metric results per pair. Each row gives the schedule, weights, score, solver status, warnings, benchmark H, maximum K of the three other values, relative excess, and decision. The test compares excess above 1e-6 with K > H. It first flags ambiguity when absolute excess is below 1e-6 and |K/H − 1| is below 1e-3. The 400 tests gave 400 agreements, including 60 marked `optimal_inaccurate`. They include 310 predicted improvements. Eight separate solves cover the four printed examples, with one inaccurate status. A solver value for an average can lie strictly below its certified upper bound.

The mesh search in `scan.py` uses `pep.py` with four sites including the output, then adds a separate terminal site for a check at the selected weights. `simplex.json` contains summaries for ten pairs per metric, not a per-solve transcript. The 8,484 primary solves include 767 inaccurate statuses. The 20 extra-site comparisons include four inaccurate statuses. Mesh points, local refinement and agreement between two encodings cannot prove optimality or the threshold. Floating-point results and statuses may vary across builds.

## Three steps, re-tuning and the figure

These files support §13 and §15 of the paper and the figure. They are numerical and exploratory and do not enter any proof. They require `requirements-discovery.txt`.

```sh
python3 -B n3_search.py --N 3 --count 120 --lo 0.2 --hi 3.5 --seed 11 --out n3-random-local.json
python3 -B n3_search.py --N 3 --count 400 --lo 0.6 --hi 2.2 --seed 12 --near 0.05 --out n3-near-local.json
python3 -B n3_boundary.py --count 40 --seed 21 --target 0.002 --out n3-boundary-local.json
python3 -B n3_recheck.py n3_boundary.json n3-recheck-local.json
python3 -B retune.py
python3 -B figure.py regions-local.pdf
```

`pepn.py` is an independent performance-estimation code for N steps, with sites for the minimizer, the first N iterates and the output with its own gradient. `n3_search.py` evaluates the last iterate and, above the benchmark, searches the weight simplex from edge and random interior starts followed by Nelder–Mead. `n3_boundary.py` scales random rays by bisection to a relative excess of 0.2% and then searches. `n3_recheck.py` re-solves every boundary improvement with default Clarabel tolerances and with SCS. `retune.py` compares the best average with the best shortened schedule at the paper's examples and writes `retune.json`; it refuses to overwrite an existing file, so run it in a scratch copy. The stored files were produced under the working names `search.py`, `near.py`, `recheck.py` and with output names recorded inside them, then renamed; the contents are unchanged. Measured times on the reference machine, one thread: 610 s (random), 43 s (near filter), 283 s (boundary), 65 s (recheck). Many solves report `optimal_inaccurate`; the recheck with a second solver is the guard against solver artefacts near the boundary.

`figure.py` evaluates the closed-form test of Theorem 1 on a grid; it performs no optimization.
