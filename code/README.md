# Code

Six self-contained Python 3 programs. They use only the standard library. Certificates, incentives, least equilibria and signal laws are computed in exact rational arithmetic (`fractions.Fraction`); `check_independent.py` uses floating point only for entropies. No program reads or writes data files and none uses the network. The saved output of each program is in `outputs/`, under the name of the program (one file per mode for `check_independent.py`).

The asymptotic statements of the paper are established by its proofs. The programs check supplied certificates and finite constructions. No program tests a lower bound as a statement about all experiments, and none implements the polynomial algorithm of Theorem 2.

Run times below were measured with Python 3.11 on a Windows 11 laptop, with other work running; on an idle machine they are shorter. Run every command from this folder. To compare a new run with a saved output on Windows, use `diff -u --strip-trailing-cr` (the saved files have LF line endings).

## check_classification.py

Command: `python3 -I check_classification.py` (about 2 seconds).

What it checks: four fixed gain tables: a nonpotential three-cycle, a gate with bonus 1/2, the same gate with bonus 0, and a risk-dominated two-player game. For each: monotone gains; the supplied primal lottery (weak or strict mean); the supplied dual weights (maximum score, and nonpositive weighted prefixes); the closure of Section 3 (independent of tie-breaking, since all paths are explored, and monotone); for a failed closure, that every order has a strictly negative weighted prefix; for a successful closure, that the reduced game is monotone and dominates eligible orders.

What it does not check: it optimizes nothing (every certificate is supplied), builds no signal and computes no entropy. The printed "Classification" lines state what Theorem 1 implies for the fixture.

Last line of output: `All exact finite classification certificates passed.`

## check_tc_coefficient.py

Command: `python3 -I check_tc_coefficient.py` (about 2 seconds).

What it checks: one three-actor game. The six order gain vectors; with dual weights (1,1,1), that only the orders 123 and 231 can be supported, with weights 1/3 and 2/3; a linear identity showing three gaps forced; one explicit cut point showing the fourth gap open (1/12); beta = 5/3. It then builds an explicit finite signal for M = 4, 17, 64 at odds 2/M and checks exact rank incentives, funded by independent good-state marginals, and the marginal histograms.

What it does not check: the total-correlation formula of the last line is derived by hand from the checked histograms, not computed (`check_independent.py tcformula` evaluates it from the signal law); the signal is an upper construction, and the lower bound rests on the certificate and Theorem 2.

Last line of output: `TC (derived by hand from the checked histograms)=5/3*log2(M)+(log2(3)+2*log2(3/2))/M`

## check_iterated.py

Command: `python3 -I check_iterated.py` (about 2 seconds).

What it checks: one three-actor game with monotone gains (checked). An early/late dual (4,2,0)/(2,1,0) with every cut score nonpositive; explicit feasible witnesses for the three zero-score internal cuts; that the least count of forced gaps is 1, attained only on the orders 123, 312 and 321; the sign patterns that force the unique law 123 = 321 = 1/2 (the algebra is in comments); an equality identity forcing all four gaps of 123 and 321. It prints the coefficients (1,1): the expansion of this game has a log-log term.

What it does not check: any entropy or the divergence itself.

Last line of output: `sharp example coefficient sequence: (1,1)`

## check_hierarchy.py

Command: `python3 -I check_hierarchy.py [n ...]` (about 2 seconds for the default sizes 3, 4, 5).

What it checks: the depth chain of Section 3.4 for each n: monotone gains; the dual 2v1 + v2; at each core stage, a closed-form description of the admissible orders, checked against the filtered set; for every order and cut, either forcing (by a nonnegative-difference argument) or an explicit witness law that keeps the earlier face counts at 1; a new-gap count of at least 1, with 1 attained. It prints the coefficient sequence (1, ..., 1) with n - 1 terms.

What it does not check: the filtering of admissible orders between stages rests on arguments stated in comments ("sign families have equal weight"), not on a linear program over the face; it is not the polynomial algorithm of the paper; no entropy.

Last line of output (default sizes): `  coefficient sequence: (1, 1, 1, 1)`

## check_radix.py

Command: `python3 -I check_radix.py` (about 10 to 25 seconds).

What it checks: one four-player path graph with cut potential and edge weights 1, 1/4, 2, at p = 1/3, with two key-sharing designs (6 keys, and 7 keys after splitting). For each, exactly: the prescribed rank order; decoding of every key from each label; zero centred node references; a node variation bound; strict funding with independent good-state marginals; full adoption by direct least-equilibrium iteration from all-low (45 synchronous steps); exact marginal entropies in the form b + c log2(3). All bad transcripts are distinct, so the joint entropy is 9 and 10 bits, and total correlation is 241/16 - (9/32) log2(3) and 225/16 - (9/32) log2(3): one extra hidden bit lowers it by exactly one bit, with identical marginals.

What it does not check: any asymptotic statement; it uses one fixed prior and fixed edge weights, not the example with a bridge r^beta of Section 4.

Last line of output: `PASS: both finite charts, decoding, rank order, and exact adoption`

## check_independent.py

Written from the statements of the paper only (Section 3 and the dependence expansion); it shares no code with the other five programs. Its own exact simplex (two-phase, Bland's rule) runs in `fractions.Fraction`. Random games are drawn with fixed seeds. Modes, run one at a time:

| Command | Saved output | Time |
|---|---|---|
| `python3 -I check_independent.py fixtures` | `check_independent_fixtures.txt` | about 30 s |
| `python3 -I check_independent.py tcformula` | `check_independent_tcformula.txt` | about 8 s |
| `python3 -I check_independent.py construct` | `check_independent_construct.txt` | about 2 min |
| `python3 -I check_independent.py random 600 2 2` | `check_independent_random_n2.txt` | about 20 s |
| `python3 -I check_independent.py random 150 3 3` | `check_independent_random_n3.txt` | about 1.5 min |
| `python3 -I check_independent.py boundary 400 5 2` | `check_independent_boundary_n2.txt` | about 30 s |
| `python3 -I check_independent.py boundary 300 11 3` | `check_independent_boundary_n3_s11.txt` | about 5 min |
| `python3 -I check_independent.py boundary 300 12 3` | `check_independent_boundary_n3_s12.txt` | about 3 min |
| `python3 -I check_independent.py boundary 4 21 4` | `check_independent_boundary_n4.txt` | about 2 min |

What it checks:

- `fixtures`: 13 games (the chain for two to four actors, a two-player game of the electronic-mail type, a strict two-player game, a risk-dominated game, two deletion games, the two gates, the three-cycle, and the games of `check_tc_coefficient.py` and `check_iterated.py`). It runs the recursive test of Section 3 over every vertex of the set of dual weights, and their barycentre, at every level; checks that every weighted prefix is nonpositive, that the closure is independent of tie-breaking and monotone, that the reduced game is supermodular and weakly feasible, and that at a failed closure no order has all weighted prefix sums zero; looks for a direct bounded witness (a lottery in which every actor has a strictly positive mean or zero realized gain in every supported order); and computes the coefficients beta_j from the cut-path linear programs. It recomputes beta = 5/3 and (1,1) for the two programs' games and (1,1,1) for the four-actor chain.
- `random N SEED n` and `boundary N SEED n`: random monotone integer gain tables (`boundary` keeps only games that are weakly but not strictly feasible). For each game: the test outcome does not depend on the dual weights; "bounded" holds exactly when the direct witness exists and exactly when beta_0 = 0; beta_0 = 0 implies every later beta_j = 0; at most n - 1 positive coefficients.
- `construct`: the seed constructions of Section 3.1, with independent good-state marginals (good-state gain 1) and the least equilibrium computed exactly from all-low. Bounded games: a two-sided geometric seed of fixed ratio 9/10, truncated; full adoption from p = 2^-4 to 2^-20 with seed entropy at most 6.69 bits. Logarithmic games: the uniform seed gives full adoption with seed entropy between log2(1/p) and log2(1/p) + 2, and the fixed-ratio geometric seed fails for p <= 2^-8, as it must.
- `tcformula`: the total correlation of the signal of `check_tc_coefficient.py`, computed from its law for M = 4, 17, 64, 256, against the formula that program prints.

What it does not check: the lower bounds as statements about all experiments; games with large gains or more than three players (apart from four four-player games); the constructions of Theorems 2 to 4.

Last line of output: `anomalies: none` (fixtures, construct, random, boundary), and `M=256: ...` (tcformula).
