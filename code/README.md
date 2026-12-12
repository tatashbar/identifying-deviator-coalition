# Code

Five Python 3 programs. `verify_attribution.py` and `verify_transfer.py` use only the standard library and exact
rational arithmetic (`fractions.Fraction`). `check_rule_trees.py` and `check_rule_larger_trees.py` need the package
`mpmath` (used at 60 digits only for the supermartingale checks that involve fractional powers; all rules, labels and
probabilities are exact fractions). `stationary_equilibria.py` needs the package `sympy`. No program uses the network
or writes a file; each only prints. The saved output of each program is in `outputs/`, under the name of the program,
as produced by the commands below with Python 3.11 on a Windows 11 machine.

The statements of the paper are established by its proofs; the programs check finite instances. All checks are
`assert` statements: do not run the programs with `python -O` or with `PYTHONOPTIMIZE` set, since assertions would then
be skipped silently. The commands below use `-I`, which also ignores that variable. Run every command from this
folder. On Windows the printed lines end with CRLF while the saved outputs have LF line endings; compare with
`diff --strip-trailing-cr`. Python 3.9 or later is needed (`functools.cache`).

In the programs the word `stock` denotes the prescribed (reference) profile of the paper.

## verify_attribution.py

Command: `python3 -I -B verify_attribution.py` (about 20 seconds).

What it checks. On finite trees with binary actions, history-dependent reference probabilities (some equal to 0 or
1, so that some actions are unsupported), a binary public outcome whose law depends on the history and the actions,
an event given as a function of the full history, and a processing order of the players that can be any permutation,
it computes the accounts of Theorem 1 exactly (the common factor of the outcome draw is kept apart; it changes
neither the maximizer nor the normalized weights). It asserts the product identity on every supported leaf and the
consequences of the arithmetic-geometric mean inequality used in the proof. For a coalition C and an honest player i
it computes, by backward induction with a maximum over the coalition's joint pure actions at each public history, the
exact largest probability over all coalition strategies (adaptive, correlated or randomized) that the deterministic
or the randomized rule names i, and asserts the bounds p^(1/(k+1)) and p^(1/(k+1))/(k+1) by exact rational
comparison. It does this

- for every honest player and every coalition of size k = 0, 1, 2 on three trees with three players and three stages
  (`three-period history/nature` lines);
- for coalitions of size n - 1 only on the sharpness example (`all-ones` lines, n = 2 to 8, reference probability
  1/3), where it asserts that the deterministic worst case equals p^(1/n) and the randomized one p^(1/n)/n, so both
  bounds are attained for k = n - 1;
- for coalitions of size 1 on a two-player example with p = 0 (`off-stock-only event`), where no honest player is
  ever named.

Only the rows with k = n - 1 are printed; the other rows enter the sha256 digest printed on each line, which hashes
the exact numerators and denominators of all checked rows. Values printed with `~` are truncations (not roundings)
of exact rationals with large denominators. The deterministic rule breaks ties by the first player in the processing
order; unsupported actions are not given an explicit label in the program: the backward induction skips them after
asserting that the first offender is a coalition member, which counts as zero blame for the honest player.

What it does not check: non-binary or history-varying alphabets; outcome draws with more than two values; stopping
times other than a fixed horizon; Borel events; the supermartingale bound itself (only its consequences on these
trees); the aggregate bounds of Proposition 3; the halving rule of Proposition 4; the computing time; the random
walks of Corollary 5; the lower bound of Proposition 2 for all rules (it computes the rule's own worst case); the
sharpness example for k < n - 1.

Relation to the first version: the code is unchanged in every computing line. Two docstrings were corrected (one
called the conditional probability "unnormalized") and the name of one method and of its keyword argument were
changed; the output is identical, byte for byte, to the output recorded with the first version.

Last line of output: `PASS: exact products, arbitrary-coalition DP, deterministic and randomized bounds, and sharp powers.`

## verify_transfer.py

Command: `python3 -I -B verify_transfer.py` (under a second).

What it checks, for c in {1/100, 1/4, 1/2, 3/4, 99/100} with a = 1, b = 1/2, S = 3a/c and D = S - a - b: that
0 < b < a < D; that every terminal row of the game of Proposition 12 sums to S and pays every player at least b; that
the rows are built as in the paper; that at each of the eight corners of the cube of quitting probabilities the sum
of the players' immediate-quit rewards equals 3a, 2a + b, a + b + S/3 or S according to the number of certain
quitters, and equals S only at the corner where all quit; and that D > S/3 and 3a/S = c.

What it does not check: that the other corner values are strictly below S (it asserts only that they differ from S;
the strict inequalities hold in general, as shown in the paper); the multiaffine argument; the cases with fewer than
three active players; anything about discounted equilibria, their absorption level or their payoffs; the long-run
bound; values of c other than the five listed.

Relation to the first version: a first line `#!/usr/bin/env python3` was added and the docstring now gives the new
number of the proposition (it was Proposition 5 in the first version); the output is identical to the recorded one.

Last line of output: `PASS: rational table, exact corner sums, and all parameter identities.`

## check_rule_trees.py

Command: `python3 -I -B check_rule_trees.py 1 600` (about 15 seconds; arguments: seed and number of random trees).

What it checks. It was written separately from `verify_attribution.py` and shares no code with it. It builds random
finite public trees with two or three players, one to three actions per player, history-dependent reference laws with
zero entries allowed, outcome draws with one or two values (zero entries allowed), leaves that end early, a random set
of leaves as the bad event, and in about 30 percent of the trees a random processing order. For each tree, each
coalition and each honest player it computes the exact worst case over all coalition strategies by backward induction
(validated first against a brute-force enumeration of all pure adaptive plans on 62 small cases) and asserts, by
exact comparison: the two bounds of Theorem 1; the bound p^(1/n)/n; both aggregate bounds of Proposition 3; the bound
ceil(log2 n) sqrt(p) of the halving rule of Proposition 4 for single deviators; the identity of the product of the
accounts on every supported leaf of the event; and, at 60 digits, the supermartingale bound (3) of the paper for the honest set
and for single honest players, and the bound E[Y_i] <= 1 used in the proof (these 60-digit checks are run on trees
with two players or at most two stages). With p = 0 it asserts that no honest player
is ever named. It also runs the sharpness example of Proposition 2 for n = 2, 3, 4 and every k (deterministic worst
case equal to p^(1/(k+1)); randomized worst case between r/n and r/(k+1), equal to r/n for k = n - 1), and a
one-dimensional walk driven alternately by two players with fair steps, started at 1, with bad event "the walk
avoids 0 for N steps", for N = 4, 6, 8, 10. It prints the largest ratio of worst case to bound seen for each rule and
coalition size; ratios equal to 1 show that the bounds are attained in some trees.

The saved output: 600 random trees, of which 204 have 0 < p < 1, 118 have p = 1 and 278 have p = 0; all assertions
passed.

Convention: at the first unsupported stage the program keeps the factors of the earlier coordinates of that stage
and then freezes the accounts, while the paper freezes the whole stage. The labels are the same under both
conventions (the first offender is named), so the bounds on naming an honest player are checked for the paper's
rule; the supermartingale check is for the program's convention.

What it does not check: Borel events or stopping times other than the leaves of a finite tree; trees with more than
three players (see the next program); the two-dimensional walk and the rates of Corollary 5; the computing time.

## check_rule_larger_trees.py

Command: `python3 -I -B check_rule_larger_trees.py 12 200` (about 10 seconds; arguments: seed and number of trees).
It imports `check_rule_trees.py` from this folder.

What it checks: the same assertions as `check_rule_trees.py` (except the brute-force validation and the designed
examples) on larger random trees: three players with three stages, four players with one or two stages, and two
players with four stages, with rare events. The 60-digit supermartingale checks are run only when the number of
players times the number of stages is at most 8. It prints the largest ratio of worst case to bound for each rule,
number of players and coalition size. The saved output: 95 trees with 0 < p < 1; all assertions passed.

## stationary_equilibria.py

Command: `python3 -I -B stationary_equilibria.py` (about 30 seconds). An optional argument gives a single value of c.

What it does: for the game of Proposition 12 with a = 1, b = 1/2 and D = 3/c - 3/2, for c in {1/100, 1/4, 1/2, 3/4,
99/100} and discount hazards delta in {1/10, 1/100, 1/1000, 1/10000}, it enumerates all stationary discounted Nash
equilibria: for each of the 27 patterns (each player never quits, always quits, or mixes) it writes the
indifference conditions with exact coefficients, eliminates variables by resultants, computes the real roots to 50
digits, verifies them, and checks the conditions for the players who do not mix. It prints each equilibrium with its
quitting probabilities, its discounted payoffs and its discounted absorption factor d.

The saved output shows exactly one stationary equilibrium for every pair, symmetric and interior, with d approaching
c and payoffs approaching 1 = a as delta decreases (at c = 99/100 the approach is slow: d = 0.988 at delta = 1/10000).

What it does not show: that the roots found are all the real roots in a certified sense (they are computed
numerically from exact polynomials and then verified); any value of c or delta not listed; the limits themselves,
which are proved in the paper. Uniqueness of the stationary equilibrium is not claimed in the paper.
