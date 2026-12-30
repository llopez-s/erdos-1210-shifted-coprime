# Research record

## 30 December 2026 · survivor sets and common shifts

**Result.** [The revised fourth note](local.pdf) replaces the denominator $1+a$ in the leading correction by $a$ for every fixed $a>1$. At $a=(2-c)/(1-c)$ it excludes the proposed method whenever the additional factor is $(\log\log H)^\beta$ with $\beta<0$. The endpoint $\beta=0$ at this particular $a$ remains undecided. The result also applies to groups of windows with at most $O(K/\log\log H)$ positions left after primes through $\log H$, even at widely separated distances.

**Method.** Specifying a prime witness for every low-prime removal costs too much. Retain the survivor set instead, bound its factorial moments conditionally on modular tests and approximate its law by inclusion-exclusion over positions. A positive reserve absorbs a signed correction to all the tested divisibility moments. Weight real integers by the inverse probability of the high-prime requirements. Bounding the sum of errors over survivor sets avoids dividing by very rare probabilities.

**Checks.** An internal AI reviewer working from the source confirmed the theorem and corollary under their stated hypotheses. We added explicit error exponents. The independent program checks 13 corrected moments and 497 exact class probabilities over a period of 255,255, including a failure outside the tested level. The other program checks 144 moment identities and late deletion of collisions in 23 distinct low-prime survivor sets. Neither finite experiment proves the asymptotic estimates.

**Remaining issue.** Realizing the high-prime requirements in a short interval constrains the length of the windows in this argument. The one shift common to the entire problem remains outside the proof.

## 30 December 2026 · short shifts and overlapping windows

**Result.** [The fourth note in v4](https://github.com/llopez-s/erdos-1210-shifted-coprime/blob/v4/local.pdf) proves a lower bound for the cost of a family of candidate upper bounds. It even excludes the endpoint $a=1/(1-\exp(-\gamma))$ with windows of length $(\log H)^a(\log\log H)^\beta$ for any fixed $\beta<1$. The hypotheses (2)–(4) are essential to the scope.

**Failed approach.** A separate parity example at every position creates conflicting requests for one residue modulo a prime. Prescribing every prime by the Chinese remainder theorem can also produce a modulus much larger than the interval of permitted shifts.

**Repair.** Use only the positions left after small primes, compensate the first request with independent extra coins, prescribe just the requested primes and sieve away the remaining conflicts in an actual short progression. Use independent random partition offsets and delete later collisions across windows. Larger dyadic blocks contribute the ordinary density. See the references in the manuscript for the original parity construction and quantitative estimates.

**Checks.** An internal AI reviewer working from the source and local checks reconstructed the estimates. We clarified the shift range, exceptional event and quantifiers. The independent program uses exact fractions for a truncated Liouville sample and checks 461,241 conditional residue classes, 11,120 variation tests, 7,290 budget scenarios and 9,015 prefixes in a two-band sieve. Omitting the lift factor or simply multiplying lower truncations fails these checks. Neither program proves an asymptotic estimate.

**Next question.** Exploit that $x_b=n$ in every window simultaneously. A budget using that constraint is outside the lower bound. The last example of the note explains why the constraint matters.

## 30 December 2026 · computation through one billion

**Result.** [The finite proof](finite/finite.pdf) gives the complete list with excess at least 9/10 for $7\le n\le10^9$. It includes all 53 fractions. The record at 204 was known in smaller ranges. See [the reproduction notes](finite/README.md) for prior work, code and exact scope.

**Method.** Integer chords and second differences evaluate an upper bound at all shifts. A bound on the sum of logarithms of window lengths gives a near-linear cost for this sweep. The later exact packing stage has a separate cost. A direct branching attempt used too much memory. Charging for prime factors and redistributing those charges along a proposed disjoint family sufficed for every remaining case. The first price vector left 2154, 2934, 3954 and 6390 unresolved. Exact disjoint witnesses and covering prices decided all four. Only 2934 falls below 9/10 among those four.

**Checks.** An independent AI referee reconstructed all rows through one million using another sieve and prime counts and first moments on short intervals. A different grouping of conflicting choices left 54 candidates. Trial division and an exchange argument confirmed all 53 fractions and rejected 2934. A separate direct computation matched the four large numerators in the paper. These point checks have a narrower scope than the full run. The referee identified the missing range in a Möbius inversion and requested clarification of the asymptotic implementation choices. Both were added and rechecked. The analytic manuscripts remain unchanged from version 2.

**Next question.** Can a uniform proof be obtained by bounding the optimum jointly on short windows, with one common budget controlling prime use? The requirement of a single underlying shift across all windows may be essential.

## 30 December 2026 · second manuscript and companion note

**Status.** The [main paper](paper.pdf) improves the exceptional-set estimate at the prime benchmark from $O(X^{19/20})$ to $X^{3/4+o(1)}$. It also treats shifted thresholds and gives a more precise comparison between norms and finite extrema. The [companion note](gaps.pdf) separates all three successive comparisons $L\le M\le T\le U+O(1)$ on a common progression. The question for every integer remains open.

**What changed.** In version 1 we asked whether the degree could be used for induction. On exposing a prime, the polynomial on the new progression has one less prime factor per active monomial. For long progressions the shortened length matters. For primes longer than the interval the factor we use comes from conditional variance. A martingale estimate combines these observations. We then transfer an even moment via frequency separation and use degree-truncated linear sieve weights. The appendix gives another approach using the hypercontractivity theorem of [Keller, Lifshitz and Marcus](https://arxiv.org/abs/2307.01356).

**What failed.** Reversing the parity of the degree cut can turn a pointwise upper bound into an underestimate. The large sieve transfer has a real length restriction. An example in the independent checks gives a ratio above 5,536 without it. This rules out freely increasing the moment order by removing the restriction, although a sharper inequality might be possible for more specific weights.

**Why a second paper.** A first idea put two distances in the upper sum and forced them to share a prime. Counting every such pair can charge one omission several times. Also a certificate that keeps one term per least prime could already account for the whole loss. The stronger construction tests simultaneous proposals and reserves two options for each surviving pair. In the first option the least prime repeats. In the second the two least primes differ, but a larger common prime still forces an omission. Dividing the usable pairs after the tests ensures that a single realization pays for both losses. Setting a short initial segment of the residues to zero gives the remaining gap.

**Checks.** Different AI reviewers were asked to look for counterexamples and missing arguments, with no proposed verdict. The main review covered the centred polynomial, progression lengths, frequency support, linear sieve recursion, summation across scales and growth of the moment order. A further review covered the optional appendix. The companion review covered the sieve in two variables, conditional counts, simultaneous residue assignment and the exact finite maximum. Independent finite scripts are included. The analytic proofs do not rely on these experiments. No claim is made to have excluded every possible earlier result.

**Next step.** The prime threshold requires a sieve level about $H^2$ on the block of length $H$. Our transfer of a moment of order $m$ then needs $H^{2m}\le X$ and still leaves a power of $X$ possible exceptions. One would need to exploit additional relations between blocks generated by the same integer, or some comparable new input. The gap construction shows why replacing the optimum by any one of the three comparisons with only bounded error cannot work in general.

---

## 30 December 2026 · first manuscript

**Question.** Does one absolute constant suffice in $M(n)\le\sum_{p<n}1/p+C$ for every integer $n\ge2$? Compare [Erdős, p. 112](https://users.renyi.hu/~p_erdos/1980-03.pdf#page=24), [Li, Section 1](https://arxiv.org/abs/2606.17955v2) and the [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1210.lean). We use positive integers strictly below $n$ and denominators $n-a$.

**Scope.** The manuscript gives an exceptional-set bound of $O(X^{19/20})$, a power saving for every fixed relative deviation from the normal order, and a description of growing moment norms by finite extrema. It leaves the uniform question unanswered.

**Earlier work.** [Bado](https://doi.org/10.13140/RG.2.2.33043.03361) used distances and a dyadic reduction. [Li](https://arxiv.org/abs/2606.17955v2) proved normal order and a truncated variance estimate. We initially considered the full variance question. [DotCSV 5Y8EJ9](https://erdosproblemaday.com/submission/5y8ej9) already treats it, and establishes the benchmark against which to compare the exception and moment estimates. Its (14) also suggests the lower direction of our moment formula via Jensen on a maximizing progression. [H9KZG4](https://erdosproblemaday.com/submission/h9kzg4) addresses a limiting law. A literature check cannot guarantee priority.

**Obstacles.** Directly discarding the tail in Li's truncated second moment loses a main term. A short Selberg square gives coefficient two instead of one. A union bound with moments of the raw survival events is constrained by how many simultaneous congruences can be handled on a finite interval. The present argument uses a centred polynomial and frequency separation. Clipping is confined to its independent-residue moment. The available orders still leave too many exceptions for a uniform bound.

**Checks.** An AI referee was given the proof without a proposed verdict. It checked the CRT mean, sensitivity and conditional variances, level of the powered polynomial, integral, exponents, accumulation of errors and moment range. It independently bounded the integral in Lemma 7, tested all 30,030 residue systems through distance 13 and compared the discrete certificate against a direct sum over triples. We clarified the historical statement, prior overlap and quantitative steps following that review. The code used for this additional check is included with paths and fingerprints adapted for the public copy. This was internal review with AI and carries no external endorsement.

**Next question.** Can one control a centred polynomial by induction on the number of prime factors in each monomial? When a residue is revealed, split into residue classes and use their actual lengths, including the empty ones. The longer-term obstruction is to eliminate the remaining exceptional integers.
