# Hidden Randomness in Coordination Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25108196 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25108197 .

## What this is

A paper (`paper/hidden_randomness.pdf`, with its LaTeX source `paper/hidden_randomness.tex`) and the programs
that check its certificates and constructions on finite instances, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: six Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer who sees the payoff state sends private messages to the players of a binary-action coordination game,
and the players coordinate in the least equilibrium. The messages can be correlated through a hidden common
random seed that the players do not see. When favorable news is rare, how much hidden randomness does full
adoption need, measured by the entropy of the seed or by its mutual information with the messages? And how does
it trade off against the dependence actually present in the messages, measured by their total correlation?

## What is in the paper

1. Fixed-game trichotomy (Theorem 1). For a fixed finite game, full adoption in the bad state is either
   infeasible at small favorable-state prior p, or feasible with bounded hidden randomness, or feasible with
   hidden randomness log2(1/p) + O(1); a finite recursive test, polynomial in explicit payoff tables, says which.
   The same classification holds for the seed entropy and for its mutual information with the messages, and
   total correlation is then bounded or of order log(1/p).
2. Dependence expansion (Theorem 2). The least total correlation is a finite sum of iterated logarithms of 1/p
   with coefficients given by a sequence of linear programs, up to a bounded term. There are at most n - 1
   positive terms for n players, and a chain of games attains this bound. The expansion also holds for a
   prescribed law of adopting coalitions.
3. Joint frontier for submodular costs (Theorem 3). For submodular cost potentials, the least total correlation
   for a given seed budget follows a piecewise-linear frontier with slope -1 and then 0, up to a bounded term;
   hierarchical reuse of random digits attains it. Along the sloped part, each bit of hidden randomness saved
   costs one more bit of dependence among the messages, up to a bounded error.
4. Joint region for a prescribed outcome (Theorem 4). For a fixed, possibly nonpotential game and a prescribed
   law of adopting coalitions, a finite program gives the region of leading coefficients of hidden randomness
   and total correlation. For a prescribed law the leading hidden cost can be a fraction of log2(1/p).

## What is known and is used as such

The feasibility part of Theorem 1 is the sequential obedience characterization of Morris, Oyama and Takahashi
(2024, Theorem 1 and Theorem A.1), and the two seed constructions behind it are theirs (their Appendix A.1.2,
geometric counter, and Supplement B.2.4, uniform counter). Their Supplement Proposition B.5 shows that a bounded
number of types fails as the favorable state becomes unlikely, and their Section 6.5 leaves the smallest number
of types open. What the paper adds is the cost: the recursive test that separates bounded from logarithmic hidden
randomness, the dependence expansion, the joint frontier and the joint region. From the companion text The Cost
of Private Correlation in Coordination Games (Zenodo, 2026; DOI 10.5281/zenodo.25107860), it uses the strict
feasibility test for submodular costs, the properties of the principal slack partition and the recursive split
construction. Total correlation is due to Watanabe (1960). Label cardinality, finite implementation, the value of
message capacity and expected communication are studied in four further companion texts by the same author
(Zenodo, 2026; DOIs 10.5281/zenodo.25105024, 10.5281/zenodo.25105734, 10.5281/zenodo.25105799 and
10.5281/zenodo.25105864).

## Limits

- Binary actions and two states. Theorems 1, 2 and 4 concern a fixed game, and their constants need not be
  uniform when the payoffs change with p. Theorem 3 is uniform on its class but assumes submodular costs and full
  adoption.
- The constants in the O(1) terms are not computed.
- The lower bounds rest on the proofs alone. No program tests a lower bound as a statement about all experiments,
  and the polynomial algorithm of Theorem 2 was not implemented.
- `check_classification.py`, `check_tc_coefficient.py`, `check_iterated.py`, `check_hierarchy.py` and
  `check_radix.py` check supplied certificates and finite constructions on fixed small games. The
  total-correlation formula printed by `check_tc_coefficient.py` is derived by hand from the checked histograms
  (`check_independent.py tcformula` evaluates it from the signal law). `check_radix.py` uses one fixed prior
  p = 1/3.
- The random tests use small integer gains and at most three players, apart from four four-player games.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library; certificates, incentives and least equilibria are
computed in exact rational arithmetic, and `check_independent.py` uses floating point only for entropies. Run
every command from the folder `code/`:

- `python3 -I check_classification.py` (about a second): dual and primal certificates, closure and deletion in
  four small fixtures.
- `python3 -I check_tc_coefficient.py` (about a second): the certificate for a leading coefficient 5/3 and a
  finite signal with exact rank incentives.
- `python3 -I check_iterated.py` (about a second): the certificates for the coefficients (1,1) of a three-actor
  game, so that the expansion has a log-log term.
- `python3 -I check_hierarchy.py` (about a second): the forced and open cuts of the depth chain for three, four
  and five actors; other sizes can be given on the command line.
- `python3 -I check_radix.py` (about 10 to 25 seconds): two exact key-sharing designs on one four-player graph,
  with decoding, funding and full adoption in the least equilibrium.
- `python3 -I check_independent.py MODE ...`: a separate program written from the statements of the paper; its
  modes and run times are listed in `code/README.md`.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex hidden_randomness.tex` three times in `paper/`. The reference list is written
out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results and proofs were obtained mainly with Astra 6.2; Claude Fable 5.2 was used for further checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Hidden Randomness in Coordination Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25108196 (all versions); https://github.com/tatashbar/hidden-randomness-coordination-games.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
