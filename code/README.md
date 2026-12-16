# Programs for "Capped matching probabilities and multiple equilibria in the search and matching model"

Python 3.11.0 with sympy and mpmath (see `requirements.txt`). Each program runs from any folder in isolated
mode (`python3 -I code/<name>.py`, or the full path to the program) and writes its printed output to
`results/`. Assertions must be enabled (do not use `python -O`): the programs stop if a checked statement
fails. No data are read; the random generators have fixed seeds, so every run gives the same output. Run times
are wall times of one run on a desktop computer.

Theorems, propositions and sections are those of the paper.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `exact_checks.py` | 25 s | `results/exact_checks.out` | In rational arithmetic (and sympy for square roots): the constants of the example (Section 4.1); the conditions of Theorem 1 at the contact value; the four equilibria of Table 1 and the employment spread 11/80; the bound (11 - 91 sigma)/80 of Proposition 3; every inequality of the proof of Proposition 1(2), at both ends of the interval of k0 (the inequalities are affine in k0); the bounds of Proposition 1(4) for the uncapped system; the derivative identities of Section 6 (CES, Cobb-Douglas, den Haan-Ramey-Watson) symbolically; the numbers of Remark 1. Also computed: the stationary solutions above the contact and of the uncapped system, a grid count of roots for 400 random CES technologies (at most two), and 200 random histories built as in the proof of Theorem 1. |
| `cycles.py` | 10 s | `results/cycles.out` | Proposition 2 in the deterministic example (k = 31/50): the stationary equilibrium and the two period-two equilibria in exact arithmetic, and the employment paths of Figure 2 (computed). |
| `kernel_iteration.py` | 5 min | `results/kernel_iteration.out` | Computed values in 40-digit arithmetic: the set of job values reached by bounded equilibria (iteration of the interval map of Section 4.1) for eight values of k0 around the contact; 60 random economies with one to three states meeting the conditions of Theorem 1 (the computed set contains [ell, b] in every state) and 60 meeting those of Theorem 2 (the computed set is a point). |

## Notes

- The proofs are in the paper. `exact_checks.py` and `cycles.py` check the numbers and inequalities that the
  proofs use; `kernel_iteration.py` gives computed illustrations, not proofs.
- Each program was run twice; the two outputs were identical.
