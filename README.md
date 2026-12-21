# Identifying a Deviator in a Coalition: Sharp False-Blame Bounds and an Application to Stochastic Games

Tohid Atashbar. Version v1.1, 14 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25134285 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25204735 . Version 1.0: https://doi.org/10.5281/zenodo.25134286 .

Changes from version 1.0. The passage on existence at the end of Section 5 of the paper now says that the problem is
recorded as open in Neyman's preprint (Section 1.1) and names the theorem of Schiffner (2026), by which every finite stochastic game with public states and realized actions has a uniform
equilibrium payoff from every initial state. The paragraph on related work in the introduction now relates, for
one deviator, the deterministic rule of Theorem 1 and the bound of Proposition 3 to Lemma 3.5 of Schiffner's
paper "Uniform Equilibrium in Finite Stochastic Games". The reference list has two new entries. No theorem,
proof, number or program was changed.

## What this is

A paper (`paper/identifying_deviator.pdf`, with its LaTeX source `paper/identifying_deviator.tex`) and the programs
that check its finite instances, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: five Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

Players follow a prescribed profile of independent behavioral strategies; actions and public outcomes are observed,
mixing probabilities are not. A bad event has probability p under the prescribed profile. When it occurs, an observer
must name one player. How small can the probability of naming a given honest player be, uniformly over the strategies
of a deviating coalition whose members and size are unknown?

## What is in the paper

1. Theorem 1. One likelihood rule, which splits the likelihood ratio of the event-conditioned law into one account
   per player, names a player on the event. Against every coalition of size k and every coalition strategy, it names a
   given honest player with probability at most p^(1/(k+1)); a randomized label gives p^(1/(k+1))/(k+1) and also
   p^(1/n)/n. It covers public stochastic outcomes, events decided at a stopping time, and Borel events (without a
   finite decision time); for p = 0 each honest player is named with probability zero.
2. Proposition 2. The exponent and the deterministic constant cannot be improved for any k; the randomized constant
   cannot be improved when all but one player may deviate. For that case this answers the joint-deviation question in
   the first version of the work of Alon, Gunby, He, Shmaya and Solan.
3. Proposition 3 (probability of naming some honest player), Proposition 4 (the halving of the suspect set remarked
   by Alon et al., made explicit with error ceil(log2 n) sqrt(p) for one deviator), and Corollary 5 (explicit rules,
   computed by backward recursion, with errors O(N^(-1/4)) and O((log N)^(-1/2)) for random walks of N steps in one
   and two dimensions, in a model of the walk fixed in the paper).
4. Theorem 9. In finite stochastic games, limits of payoffs of discounted approximate Nash equilibria (possibly
   history dependent) that absorb well before the discount horizon are uniform equilibrium payoffs; in recursive
   games, when absorption is much slower than the discount horizon, zero is a uniform equilibrium payoff.
   Proposition 10 covers mixtures of the two endpoints without a critical timescale.
5. Corollary 11. Another proof, through Theorem 1 and Proposition 10, of a recent result from a public repository:
   in finite recursive games the limits of terminal-payoff approximate equilibrium payoffs are exactly the uniform
   equilibrium payoffs; the profiles can keep the law of the absorption time and state up to o(1).
6. Proposition 12. For every level c in (0,1), a three-player quitting game with positive rewards in which every
   sequence of stationary discounted equilibria has discounted absorption level c and payoffs tending to (a,a,a),
   which no sequence of long-run approximate equilibria approaches.

## What is known and is used as such

For one deviator, blame functions with error of order sqrt(p), the tightness example for two players, the halving
remark and the Borel-Cantelli device for events of probability one are due to Alon, Gunby, He, Shmaya and Solan
(Annals of Applied Probability, 2024; first version arXiv:2203.03744v1, 2022). Treating a stochastic transition as a
move of nature in that setting is in Flesch and Solan (Mathematics of Operations Research, 2024, Remark 4.11). The
uniform minmax punishment is due to Mertens and Neyman (1981) and Neyman (2003); the paper quotes it in the abstract
form of Lemma 4.5 of Neyman's preprint arXiv:2612.15000 (December 2026), which is recent. The finite-horizon
counterpart of the fast-absorption part of Theorem 9, with the same construction, and the equality of Corollary 11
with its example are in the public repository bocowgill-collaborations/uniform-nash-payoff-existence-in-finite-stochastic-games
(notes archive/fast-exit.md and archive/recursive-uniformization.md, 10 December 2026); the positive case with one
live state is Remark 2.9 of Solan and Vieille (arXiv:2512.04306), and the same-profile result for a single
nonabsorbing entry is Theorem 11.8 of Solan's book (2022). The solo-quit rows of the game of Proposition 12 follow
the cyclic pattern of the quitting game of Flesch, Thuijsman and Vrieze (1997), and Sorin's game (1986) already shows
limits of discounted equilibrium payoffs that are not uniform equilibrium payoffs. Existence of stationary discounted
equilibria is due to Fink (1964) and Takahashi (1964).

## Limits

- Theorem 1 protects each honest player; it does not identify the coalition. For randomized rules with k < n - 1 the
  gap between the constants 1/n and 1/(k+1) is open.
- The explicit random-walk rules cover only walks of a fixed number of steps.
- The stochastic-game results concern finite games and unilateral deviations; the punishments are not subgame
  perfect. They do not cover discounted equilibria that absorb on the discount timescale, where Proposition 12 shows
  that absorption mass alone cannot decide, and they do not settle existence of uniform equilibrium payoffs.
- The punishment estimate is quoted from a recent preprint. Corollary 11 is not new.
- The programs check finite instances only. The checks share the limits of AI-assisted checking. The results have
  not yet been peer reviewed.

## How to check

Run every command from the folder `code/`. Do not use `python -O` (the checks are assertions).

- `python3 -I -B verify_attribution.py` (about 20 seconds, standard library): exact worst cases of the rule of
  Theorem 1 over all coalition strategies on finite trees, and the sharpness example for k = n - 1.
- `python3 -I -B verify_transfer.py` (under a second, standard library): the payoff table of Proposition 12.
- `python3 -I -B check_rule_trees.py 1 600` and `python3 -I -B check_rule_larger_trees.py 12 200` (about 15 and 10
  seconds; they need `mpmath`): a separate recomputation of the rule on several hundred random trees with up to four
  players, checking the bounds of Theorem 1 and of Propositions 3 and 4, and the worst case of the rule on the example
  of Proposition 2.
- `python3 -I -B stationary_equilibria.py` (about 30 seconds; it needs `sympy`): all stationary discounted equilibria
  of the game of Proposition 12 for twenty pairs of c and the discount hazard.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in `code/outputs/`,
with LF line endings; on Windows compare with `diff --strip-trailing-cr`.

To build the paper, run `pdflatex identifying_deviator.tex` three times in `paper/`. The reference list is written
out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance; the
blame rule, the bounds, the transfer results and the first version of the text and programs were obtained mainly with
Astra 6.2; Claude Fable 5.2 carried out separate checks of the proofs, the programs and the credits to
earlier work, and made the corrections that came out of the checks. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The
author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Identifying a Deviator in a Coalition: Sharp False-Blame Bounds and an Application to Stochastic Games.* Version 1.1, 14 December 2026. https://doi.org/10.5281/zenodo.25134285 (all versions); https://github.com/tatashbar/identifying-deviator-coalition.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
