# Capped Matching Probabilities and Multiple Equilibria in the Search and Matching Model

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25306559 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25306560

## What this is

A paper (`paper/capped_matching.pdf`, with its LaTeX source), the programs behind its exact checks and
computations (`code/`), and their saved outputs (`results/`).

## Summary

In discrete-time search and matching models the Cobb-Douglas matching function is often truncated so that the
vacancy-filling and job-finding probabilities never exceed one. The paper shows that the truncation changes the
set of equilibria. When the vacancy-filling probability equals one, free entry holds for a whole interval of
labor market tightness, so the job-creation condition has a vertical segment and one value of a filled job is
consistent with several hiring flows.

- **Multiplicity (Theorem 1).** In a risk-neutral model with Nash bargaining, a constant survival rate and a
  finite Markov chain for match surplus, conditions on the primitives under which every job-finding
  probability in [0,1] is the first-period outcome of a bounded equilibrium, a whole interval of job values is
  reached from every state, and four hiring flows can share one value of a filled job.
- **Uniqueness (Theorem 2).** Conditions under which there is exactly one equilibrium; the slope condition
  beta phi < alpha (1 + beta a) holds under the Hosios condition.
- **A two-state example (Proposition 1).** The switch between a continuum of equilibria and a unique one is
  sharp; the same formulas without the caps have at most one solution.
- **Cycles (Proposition 2).** Without shocks there are period-two equilibria in which hiring alternates
  between the two caps, or between the vacancy-filling cap and the interior.
- **Bound and identification (Propositions 3 and 4).** For any technology, an upper bound on the difference in
  hiring between equilibria with the same job value; it is attained in the example when both probabilities
  equal one and falls linearly as they move below one. The job value and the vacancy-filling probability
  together determine hiring.
- **Interior technologies (Propositions 5 and 6).** With CES matching at most two hiring flows share a job
  value, outside a degenerate harmonic case; a slope condition on the inverse filling rate gives at most one
  interior equilibrium over all histories, and its failure at a stationary point gives a continuum.

Limits. The model is risk neutral, with a constant survival rate and period-by-period Nash bargaining, so hiring
can be solved separately from employment; other models are not covered. The conditions of Theorems 1 and 2
leave a gap (some states can reach the kink, others cannot) that is closed only in the example. Nothing is said
about which equilibrium an economy would select. The example is not a calibration, and the four equilibria with
one job value occur only in a narrow band of job values. The comparison with the uncapped model is with a formal
system whose "probabilities" can exceed one. The interval iterations are computed values, not proofs. The
closest earlier work is Krause and Lubik (2010) and Lazaryan and Lubik (2019), who study indeterminacy and
cycles of the uncapped model with probabilities inside (0,1); den Haan, Ramey and Watson (2000) proposed the
matching function that keeps probabilities below one, used by Petrosky-Nadeau and Zhang (2017).

## How to run

Python 3.11.0 with sympy and mpmath (`requirements.txt`). From any folder:

    python3 -I code/exact_checks.py
    python3 -I code/cycles.py
    python3 -I code/kernel_iteration.py

(On Windows, `py -3 -I` in place of `python3 -I`; give the path to the program.) The first two check, in exact
arithmetic, the numbers and inequalities used in the proofs and write `results/exact_checks.out` and
`results/cycles.out` (about half a minute together); the third computes the sets of attainable job values and
writes `results/kernel_iteration.out` (about five minutes). `code/README.md` gives the output files, the run
times and the statements of the paper that each program supports. To rebuild the paper: `pdflatex
capped_matching.tex`, three times, in `paper/`; the figures are drawn in the source with pgfplots, and the
reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the
problem, directed the work at each stage, decided which results to pursue and set the standards of
verification. Under that direction the AI systems were used to derive and check the proofs, to write the
programs, to run the computations and to draft the text. The author has read the statements of the results and
followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line
verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and
corrected them where needed. The author is responsible for the content and for any errors. The results have not
yet been peer reviewed.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Capped Matching Probabilities and Multiple Equilibria in the Search and Matching Model.* Version 1.0, 16 December 2026. https://doi.org/10.5281/zenodo.25306559 (all versions); https://github.com/tatashbar/capped-matching-multiple-equilibria.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
