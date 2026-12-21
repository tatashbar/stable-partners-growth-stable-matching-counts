# Stable Partners and the Growth of Stable Matching Counts

Tohid Atashbar. Version 1.0, 17 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25332119 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25332120 .

## What this is

A paper (`paper/stable_partners.pdf`, with its LaTeX source), a technical supplement
(`paper/stable_partners_supplement.pdf`, "Supplement to Stable Partners and the Growth of Stable Matching Counts: A Branching Bound and Its Limits", with its LaTeX source), the programs behind their
computer-assisted results and checks (`code/`), and their saved outputs (`results/`).

This work belongs together with *The Cost of a Missing Stable Pair* (Atashbar 2026, version 1.3,
https://doi.org/10.5281/zenodo.25308639, https://github.com/tatashbar/cost-of-a-missing-stable-pair). That paper bounds
the number of stable matchings in general, by 2.586559^n, and when at least one pair is not stable; its Proposition 55
shows that one missing pair does not change the exponential growth rate. This paper asks what a limit on the number of
stable pairs, or of stable partners per person, costs.

## Summary

A stable pair is a man and a woman who are partners in at least one stable matching; a person's stable degree is the
number of his or her stable partners. The largest number M_n of stable matchings with n men and n women grows like
gamma^n; gamma is its exponential growth rate. The stable matchings of a market are ordered by the men's ranks, and an
interval is the set of all stable matchings between two comparable ones.

- **The pair threshold (Theorem A, proved by hand).** A budget of B_n stable pairs keeps the growth rate gamma exactly
  when B_n/n tends to infinity. For example, n floor(log log n) pairs suffice, while Cn pairs for any fixed C force a
  strict loss. Equivalently, at fixed preferences the stable matchings can be split into e^(o(n)) intervals in which
  every person has at most B_n/n partners.
- **Interval partitions (Theorem A, proved by hand).** For 1 <= D <= n/2, the logarithm of the worst-case number of
  intervals in which every person has at most D partners is of order n log(D+1)/D.
- **The degree hierarchy (Theorem B; proved by hand, the values for D = 3, 4 computer-assisted).** With eta_D (theta_D)
  the growth rate when all people (only the men) have at most D stable partners: eta_D < eta_(D+1) < gamma and
  theta_D < theta_(D+1) < gamma, log(gamma/eta_D) = O((log D)/D), and eta_D = theta_D = 1, 2^(1/2), 7^(1/4), 10^(1/4)
  for D = 1, 2, 3, 4. The two-sided values for D = 2, 3, 4 follow already from Abdul-Hadi (2026, four stable partners
  per person); the one-sided values are not covered there.
- **Tools.** An entropy inequality from inserting swaps into two copies of a partner history (Theorem 4), the exact
  one-person optimum (Proposition 5), the realization of any positive rational partner distribution for one man while
  all others have at most three stable partners (Theorem 6), the rarity of matchings that put many people near the ends
  of their stable lists (Corollary 8), and a weighted-median reduction to bounded degrees (Theorems 10 and 11).
- **One-sided cap of four (Theorem 14, computer-assisted).** If every man has at most four stable partners, there are
  at most 2^(n_2/2) 7^(n_3/4) 10^(n_4/4) stable matchings, where n_j is the number of men with j stable partners; there
  is no condition on the women, and all three factors are sharp. Equality is characterized for histories (Corollary 16).
- **Supplement.** A second, branching proof gives the bound 2.695665^n (proved by hand, with finite numerical checks by
  computer). It is weaker than the known bounds 2.614^n and 2.575^n (Abdul-Hadi 2026) and 2.586559^n (Atashbar 2026)
  and is kept only as an illustration of the method; its two-swap inequality concerns the configuration of linked
  initial swaps used first by Abdul-Hadi (branching on initial swaps, 17 December 2026). Two limits of the method
  are proved: one for this certificate, and one for any summable nonincreasing degree increments and decision trees
  that test events in a sublinear number of original outer layers.

## Limits

The unrestricted rate gamma is not determined here; the best upper bound known to us is 2.575^n (Abdul-Hadi 2026),
after 2.586559^n (Atashbar 2026). Theorem A concerns growth rates and the order of the number of
intervals; the constants in log Pi_n(D) are known only between 1 and 16 log 2, and the interval construction gives no
lower estimate for the loss in the growth rate under a degree cap. The lower and upper estimates of log(gamma/eta_D) are
far apart: the lower one decays doubly exponentially in D, the upper one is of order (log D)/D. Exact rates are known for
caps one to four only; whether one-sided and two-sided caps give the same rate at every cap is open. The
computer-assisted part (Lemma 15, two separate programs) has not been formalized in a proof assistant. The supplement's
obstruction concerns one class of potentials and decision trees on the original outer layers, and its bound is weaker
than the known bounds.

## How to run

See `code/README.md`. Python programs with `python3 -I code/<name>.py` from the top folder (standard library only;
assertions must stay enabled, so do not use `-O`); the optional search `code/find_weights.py` needs NumPy and SciPy.
C++ programs with Microsoft C++ (`code\build.bat <name>`, then `code\<name>.exe`) or with g++
(`g++ -std=c++17 -O3 code/<name>.cpp -o <name>`).

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the AI systems were used to derive and check the proofs, to write the programs, to run the computations and to draft the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

## Licence

Paper and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Stable Partners and the Growth of Stable Matching Counts.* Version 1.0, 17 December 2026. https://doi.org/10.5281/zenodo.25332119 (all versions); https://github.com/tatashbar/stable-partners-growth-stable-matching-counts.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
