# When two exact folded Fourier grids can be aligned

On the same publicly recognizable class of semiprimes, the paired
readings at widths 48 and 120 are each available exactly. Aligning them
on their least common multiple 240 is equivalent to deciding whether
10 is a square modulo the input. The question concerns two *labeled*
readings on the same hidden harmonic. Both single-arm folded marginals
are uniform for every input in the class.

Let \(N=pq\) with distinct odd primes, and screen the auxiliary widths
against \(N\) by gcd. For \(B\) coprime to \(N\), the reference pair on
one good, oriented two-sign table is
\[
            X\text{ uniform modulo }B,\qquad Y=vX\bmod B,\quad
            v=q/p=Np^{-2}\bmod B.
\]
Indeed pad the two spatial signals by \(x\mapsto Bx\) and take their
primitive harmonic ordinals to agree at a uniform residue modulo \(B\).
CRT supplies each marginal because \(B\) is coprime to both conductors.
Sampling this pair with the correct slope gives any number of mask
answers on that pair. The named-prime table uses a Jacobi-negative
unit \(d\) and a uniform Jacobi-positive unit \(u\); on each good table
it orders the factors by \((d/p)=+1,(d/q)=-1\). The chance a table is
good is \(1/2\); its rank is hidden. [Padding and coupling](padding-two-character-spectra-and-reading-their-ratio.md) · [Named-prime table](prime-grid-quartic-labels-and-the-width-seven-test.md)

## Exact full readings at composite widths

Write \(G_B=(\mathbb Z/B)^\times\). If \(B\mid24\), every unit squares
to one and the public draw \(Y=NX\bmod B\) is exact in either orientation.
More generally, consider the rule which names a prime by the positive
value of one quadratic character of its residue modulo \(B\).
Its sign suffices to fix \(p^2\) on the entire positive class precisely
when that character's kernel consists of elements squaring to one.
The fixed square must be one since the kernel contains one.

Such a rule exists, including the case where no sign is necessary,
precisely when \(|G_B^2|\le2\). The kernel of squaring has index
\(|G_B^2|\); an index-two character kernel contained there forces that
index to be at most two. Conversely, when the square image has size
two, squaring itself gives the requisite two-valued character.
At odd prime powers \(\ell^a\), the square image has size
\(\ell^{a-1}(\ell-1)/2\) by cyclicity. At \(2^a\) it has size one for
\(a\le3\) and \(2^{a-3}\) for \(a\ge3\), from the structure of the
odd units. Taking products gives exactly \(B\mid48\) or \(B\mid120\).
This classifies this universal one-character rule. Particular input
classes and coarser mask readings can have additional symmetries.

Assume henceforth \(\gcd(N,30)=1\) and
\[
                        (2/N)=(5/N)=-1.
\]
These are public Jacobi-symbol tests. For \(d=2\), the named \(p\)
is \(1\) or \(7\bmod8\), hence \(p^2=1\bmod16\) and
\(p^2=1\bmod48\). For \(d=5\), quadratic reciprocity gives
\((p/5)=+1\), hence \(p^2=1\bmod5\) and \(p^2=1\bmod120\).
Sampling uniform \(X\) and returning \(NX\) as the second coordinate
works at each stated width on every good table for its naming rule.
The two rules can name different primes.

## The alignment decision

Fix the \(d=2\) orientation at \(B=240\), and use coordinates modulo
\((16,3,5)\). Write \(c=(1,1,-1)\) and \(a=(9,1,-1)\); both have
order two and \(N^2=a\). The latter follows from the two Jacobi tests,
using quadratic reciprocity for 5 and the supplementary law for 2.
Since \((2/p)=+1\), we have \((10/p)=(5/p)=(p/5)\). Also
\((10/N)=+1\), so the local signs of 10 coincide. Therefore
\[
 v=\begin{cases}
 N\bmod240, & 10\text{ is a square modulo }N,\\
 cN\bmod240, & 10\text{ is not a square modulo }N .
 \end{cases}
\]
An answer to this single decision thus simulates the entire joint
reading in the \(2\)-named orientation. For the converse the orientation
can even be unknown or swapped between draws. The two possible sets
of slopes are \(\{N,N^{-1}\}\) and \(c\{N,N^{-1}\}\); their disjointness
follows from \(c\notin\{1,a\}\). The two masks
\[
                  1_{\{X=1\}},\qquad 1_{\{Y\in\{N,N^{-1}\}\}}
\]
fire together with probability \(1/240\) in the first case and zero
in the second. If masks must be intervals, use separate singleton
queries for the two possible values of \(Y\) with the same reference
law and add their probabilities. Joint total variation at most
\(1/1920\) per call changes this sum by at most \(1/960\), leaving
a gap of at least \(1/480\) between the branches even for a randomly
swapped orientation. The two-element mask itself needs only one query.

For instance, with accuracy \(1/1920\) per call, use independent repeats
to classify each table with error at most \(1/100\) on good tables.
Draw independent uniform Jacobi-positive units \(u,w\) and use
\((2,u),(2,w),(2,uw)\):
with probability \(3/4\) exactly two are good, and both correct
classifications suffice. Majority is correct with probability at least
\((3/4)(1-2/100)=0.735\). A uniform mean cost bound on good calls can
be turned into a cap by reserving part of the TV budget for timeout;
use the same cap on bad tables. This proves a bounded-error converse
using only the joint masks on good tables. It supplies no general
procedure here for the quadratic decision. [Three-table proof](prime-grid-quartic-labels-and-the-width-seven-test.md)

## How far the quartic information reaches across prime grids

At each eligible odd prime \(\ell\), naming the square factor residue
gives a guaranteed slope coset of size
\(k_\ell=(\ell-1)/\gcd(4,\ell-1)\). Even granting such lists on
*every* prime up to \(Y\), their contribution to the available
multiplicity-weighted CRT criterion satisfies
\[
  \sum_{\ell\le Y}\frac{\log_2\ell}{k_\ell}
      \le4\sum_{\ell\le Y}\frac{\log_2\ell}{\ell-1}
      =O(\log(2Y)).
\]
For the last bound apply Chebyshev's prime-count upper bound on dyadic
intervals: each interval contributes \(O(1)\). Multiplication of a list
by \(N\bmod\ell\) preserves its size; including reciprocal candidates
can only increase it. At \(Y=\exp(O(Q_N))\) this upper bound is
\(o(\log N)\). The current guaranteed-list decoder requires a quantity
of order \(\log N\) for the integer target below \(N\).
Even a favorable subset of the same lists satisfies
\((\sum_{\rm agree}\log_2\ell)^2/
(\sum_{\rm selected}k_\ell\log_2\ell)=O(\log(2Y))\)
by Cauchy–Schwarz. [Weighted criterion](simultaneous-local-labelled-grid-bound.md#what-a-more-informative-label-would-buy)

The public law \(Y'=NX\) also gives exact **coarse** quartic masks on
the Jacobi-negative prime grids. Using it instead for full masks gives
exact-slope agreement in at least one orientation only if
\(\ell\mid (p^2-1)(q^2-1)\). Indeed \(N=q/p\bmod\ell\) precisely
when \(p^2=1\bmod\ell\), and swapping the arms gives the other factor.
Thus all its agreeing distinct primes have total log weight
less than \(2\log_2N\). In the noisy-list decoder's dyadic band,
\(\theta S\le2\log_2N\) if a fraction \(\theta\) of the grids agree,
whereas its sufficient threshold is
\(\theta S\ge256\lceil\log_2(2N)\rceil/(\eta\theta)\).
This measures the shortfall for these lists and this public slope
against the proved sufficient thresholds. Correlations between grids
and other sources of labeled readings remain available questions.
[Noisy slope decoder](noisy-prime-grid-ratios-and-integer-list-decoding.md)
