# Research record

## 30 December 2026 · first manuscript

**Question.** Does one absolute constant suffice in $M(n)\le\sum_{p<n}1/p+C$ for every integer $n\ge2$? Compare [Erdős, p. 112](https://users.renyi.hu/~p_erdos/1980-03.pdf#page=24), [Li, Section 1](https://arxiv.org/abs/2606.17955v2) and the [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1210.lean). We use positive integers strictly below $n$ and denominators $n-a$.

**Scope.** The manuscript gives an exceptional-set bound of $O(X^{19/20})$, a power saving for every fixed relative deviation from the normal order, and a description of growing moment norms by finite extrema. It leaves the uniform question unanswered.

**Earlier work.** [Bado](https://doi.org/10.13140/RG.2.2.33043.03361) used distances and a dyadic reduction. [Li](https://arxiv.org/abs/2606.17955v2) proved normal order and a truncated variance estimate. We initially considered the full variance question. [DotCSV 5Y8EJ9](https://erdosproblemaday.com/submission/5y8ej9) already treats it, and establishes the benchmark against which to compare the exception and moment estimates. Its (14) also suggests the lower direction of our moment formula via Jensen on a maximizing progression. [H9KZG4](https://erdosproblemaday.com/submission/h9kzg4) addresses a limiting law. A literature check cannot guarantee priority.

**Obstacles.** Directly discarding the tail in Li's truncated second moment loses a main term. A short Selberg square gives coefficient two instead of one. A union bound with moments of the raw survival events is constrained by how many simultaneous congruences can be handled on a finite interval. The present argument uses a centred polynomial and frequency separation. Clipping is confined to its independent-residue moment. The available orders still leave too many exceptions for a uniform bound.

**Checks.** An AI referee was given the proof without a proposed verdict. It checked the CRT mean, sensitivity and conditional variances, level of the powered polynomial, integral, exponents, accumulation of errors and moment range. It independently bounded the integral in Lemma 7, tested all 30,030 residue systems through distance 13 and compared the discrete certificate against a direct sum over triples. We clarified the historical statement, prior overlap and quantitative steps following that review. The code used for this additional check is included with paths and fingerprints adapted for the public copy. This was internal review with AI and carries no external endorsement.

**Next question.** Can one control a centred polynomial by induction on the number of prime factors in each monomial? When a residue is revealed, split into residue classes and use their actual lengths, including the empty ones. The longer-term obstruction is to eliminate the remaining exceptional integers.
