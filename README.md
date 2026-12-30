# Shifted reciprocal sums and Erdős problem 1210

**Partial results for external review.** The uniform question remains open. These AI-generated manuscripts have had internal adversarial checks. No human peer review or formal verification is claimed.

[Exceptional sets and growing moments](paper.pdf) · [Source](paper.tex)

[Three simultaneous gaps](gaps.pdf) · [Source](gaps.tex)

[Finite certificates through one billion](finite/finite.pdf) · [Code and exact values](finite/README.md)

[Surviving positions and local sieve certificates](local.pdf) · [Source](local.tex)

[Explicación en español](Explicacion.md) · [Research record](RESEARCH.md)

For an integer $n\ge 2$, let $M(n)$ be the largest value of

$$
\sum_{a\in A}\frac1{n-a}
$$

over pairwise coprime subsets of the positive integers below $n$. [Erdős asked on p. 112](https://users.renyi.hu/~p_erdos/1980-03.pdf#page=24) whether $M(n)\le\sum_{p<n}1/p+C$ holds for **every** $n$ with one absolute constant $C$.

## How many exceptions can there be?

For every fixed real $C$, Theorem 1 of the [main paper](paper.pdf) gives

$$
\#\{3\le n\le X\ :\ M(n)>\log\log n+C\}\le X^{3/4+o(1)}.
$$

In particular, at most $X^{3/4+o(1)}$ integers up to $X$ violate the comparison with the prime harmonic sum **even with zero additive allowance**. The exponent in the paper has an explicit error of order $\log\log\log X/\log\log X$ with an implicit constant. This asymptotic estimate could still allow infinitely many integers with unbounded excess.

Theorem 2 gives a family of upper and lower deviation estimates. For example, the threshold $\tfrac23\log\log n$ gives at most $X^{5/6+o(1)}$ upper exceptions. Any fixed positive relative deviation from the normal order $e^{-\gamma}\log\log n$ has a power saving. Theorem 3 describes growing centred moment norms up to bounded error by a maximum over finitely many residues.

The argument estimates a centred divisor sum by induction on its degree in a product of residue spaces. Applying the large sieve to a power of this polynomial transfers an even moment to an interval of integers. Linear sieve weights give the stated exception exponents.

## What is lost in the comparison sums?

Write $d=n-a$. In [Li's paper](https://arxiv.org/abs/2606.17955v2), $L$ keeps distances for which the least prime factor of $n-d$ exceeds $d$. The upper sum $U$ tests against $d/(2\log d)$ for $d\ge16$. Another bound $T$ keeps just the first distance for each least prime factor and counts $a=1$ separately with its exact weight. Then $L\le M\le T\le U+O(1)$.

The [companion note](gaps.pdf) constructs arithmetic progressions on which **all three differences** $M-L$, $T-M$ and $U-T$ grow without bound together. For all large $X$ each is at least $c\log\log\log X$ on a common set of at least $X\exp(-C\sqrt{\log X})$ integers in $(X,2X]$. The construction uses random residue choices and a sieve for up to five lines in two variables. It also gives information on the gaps in growing moments when combined with the main paper.

## Which small integers come closest to an excess of one?

The [computational paper](finite/finite.pdf) concerns a different type of statement. Put $D(n)=M(n)-\sum_{p<n}1/p$. Through $10^9$, the sharp additive constant is 1, with equality only at 2, 3, 4 and 6. For $7\le n\le10^9$ there are **53 integers** with $D(n)\ge9/10$. The last is 7644. The largest value in this range is $D(204)=0.9695389357\ldots$, followed by $D(10)=61/63$. Both are unique. [Exact rational values](finite/ranked.txt) and [full reproduction instructions](finite/README.md) are supplied.

The sweep uses an upper bound at every integer, followed by exact optimization where needed. It cannot settle the behavior beyond the computed range.

## Can testing nearby distances together prove the uniform bound?

The [fourth note](local.pdf) studies overlapping windows of length at most $(\log H)^a$ at distances $H<d\le 2H$, for fixed $a>1$. Use congruence tests at level $H/(\log H)^B$ to bound the joint optimum on each window, together with a common budget for the cost of coprimality. Under the coefficient, sign and budget hypotheses of Theorem 1, any such certificate costs at least

$$
\left(c+\frac{2-c}{a}\right)\log\log n-O(1),
\qquad c=\exp(-\gamma).
$$

This rules out the method for every exponent below $(2-c)/(1-c)=3.280\ldots$. Theorem 1 treats additional powers of $\log\log H$. Corollary 8 permits groups of windows at a common shift. Different groups must still be allowed to use different short shifts. A proof using consistency of the one actual shift across the whole problem could evade this obstruction. The estimate gives no counterexample to Erdős.

## Reproduce the checks

Both proofs are analytic. The scripts use Python 3.10+ and the standard library, with assertions enabled. Run them from this directory.

```console
python -I -S models.py
python -I -S independent_check.py
python -I -S gap_checks.py
python -I -S proposals.py
python -I -S finite_checks.py
python -I -S local_checks.py
python -I -S -X utf8 local_independent.py
python -I -S survivor_checks.py
python -I -S survivor_independent.py
```

* [models.py](models.py) tests Rosser weights and centred martingale differences using exact arithmetic. Reversing the parity of the cut gives failures, as intended.
* [independent_check.py](independent_check.py) checks the source fingerprint, rational inequalities, sieve truncation, moment transfer, covariance and finite optimisation. It includes a counterexample to dropping the frequency restriction from a general transfer claim.
* [gap_checks.py](gap_checks.py) independently checks the finite first-hit and optimisation arguments, the local geometry and the two types of cross-block incidences in the companion note. Small examples have zero simultaneous positive gap. An explicitly labelled artificial offset is a test of the minimum operation only.
* [proposals.py](proposals.py) runs a small implementation of the random construction, reconstructs actual integers by the Chinese remainder theorem and checks their first hits. Odd seeds deliberately provoke frequent collisions. These finite rates are for testing and give no asymptotic evidence about the size of the gaps.
* [finite_checks.py](finite_checks.py) retains the small-model checks from [version 1](https://github.com/llopez-s/erdos-1210-shifted-coprime/tree/v1), including direct optimisation. The optional `python -I -S certificate.py` reproduces only the numerical lemma used in that earlier version. Version 2 supersedes the earlier exponent $19/20$ and needs no numerical certificate.
* [local_checks.py](local_checks.py) and [local_independent.py](local_independent.py) test modular probabilities, truncation signs and coprimality costs for the [earlier fourth note](https://github.com/llopez-s/erdos-1210-shifted-coprime/tree/v4). The extra coins in that version are unnecessary here.
* [survivor_checks.py](survivor_checks.py) and [survivor_independent.py](survivor_independent.py) check the revised construction, including exact moment repair, conditioning, weighted progressions and shared shifts. In both pairs the second program is an independent implementation by an AI reviewer.

Build each PDF with `tectonic -X compile paper.tex` (substitute `gaps.tex`, `local.tex` or, inside `finite`, `finite.tex`) or with a current LaTeX distribution. Tectonic can fetch packages on the first run.

## Context and credit

[The tracker’s July report](https://www.erdosproblemaday.com/report/1210) treats exact finite optimisation. Our small optimisation tests check structural identities. They are separate from that computation.

[Eric Li](https://arxiv.org/abs/2606.17955v2) obtained the normal order and an exceptional-set estimate. [DotCSV 5Y8EJ9](https://erdosproblemaday.com/submission/5y8ej9) posted stronger variance, moment and exception estimates. See also [DotCSV H9KZG4](https://erdosproblemaday.com/submission/h9kzg4) for a limiting-law argument. Equation (14) of the first note also supplies a route to the lower direction of the moment comparison for $M$. We make no priority claim for variance or the limiting law. The arguments here do not assume those submissions are correct.

[Problem page](https://erdosproblemaday.com/problem/1210) · [Community database](https://github.com/teorth/erdosproblems/blob/main/data/problems.yaml) · [Formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1210.lean)

Research directed by Lidia López Sanz. Mathematics, manuscripts and code generated by OpenAI Codex (GPT-6). Internal adversarial checks were performed by AI agents. Human verification is welcome.
