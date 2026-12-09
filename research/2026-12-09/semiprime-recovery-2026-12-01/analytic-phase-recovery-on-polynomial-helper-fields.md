# Recovering a mixed ramified sign from an approximate phase

Let \(N=pq\) with distinct odd primes and take the three radicands in the [pointwise polynomial-conductor sampler](pointwise-polynomial-conductor-mixed-pell-fields.md). Each is squarefree of the form \(D=cN\), with \((c,N)=1\) and \(\log D=O(\log N)\). Call a field good if it has no norm-minus-one unit and its positive fundamental unit has opposite residues at the two input primes. The sampler gives a good field with probability at least \(1/3072\) for each input. Write \(\Delta\) for the field discriminant, \(h\) for the ordinary class number and \(R=\log\epsilon\) for the ordinary regulator on a good field. All logarithms below are natural except those explicitly marked otherwise.

## A phase measurement sufficient for factoring

Let \(B\ge1\) be a written integer and let \(t\) be a dyadic rational. There is a deterministic search costing \((B+1)\operatorname{poly}(\log\Delta,\operatorname{size}(t),\log(B+1))\) that returns a verified proper factor whenever the field is good and
\[
 |t-hR|\le 2^{v_2(h)}B.                                             \tag{1}
\]
The search needs neither \(h\) nor a certificate of the error. Failure is an allowed output on other inputs. In particular there is no upper bound on \(R\) in (1).

The real quadratic class-number formula gives \(hR=\sqrt{\Delta}L(1,\chi_\Delta)/2\). The elementary bound \(L(1,\chi_\Delta)=O(1+\log\Delta)\) follows by summing through \(\Delta\) and partial summation with the trivial bound \(\Delta\) for every partial character sum. The norm-one trace gap gives \(R\ge\log((3+\sqrt5)/2)\). Thus a computable \(I=O(\log\Delta)\) satisfies \(2^I>h\). For example \(I=4\lceil\log_2(2\Delta)\rceil\) suffices by the same sum bound. Try every \(0\le i\le I\). Place a dyadic mesh of width \(1/32\) across \([t/2^i-B,t/2^i+B]\), padding the endpoints by one mesh width. At \(i=v_2(h)\), some mesh point is within \(1/64\) of the positive logarithm of \(\epsilon^{h/2^i}\).

For each mesh point use the unit ideal, positive sign, and this logarithm with precision index \(3\) in Maurer's logarithm-to-power-product algorithm. On the successful mesh point the centered logarithm and ordinary logarithm agree because the target has norm one. Proposition 7.1.3 returns an actual power product for that unit. Lemma 7.1.2 writes it as small quadratic factors with binary powers. Since the target logarithm is at most \(hR\), the promised computation and its output have polynomial size in \(\log\Delta\) and the written phase. On every input, including invalid guesses, run the algorithm with the same polynomial instruction and output bound from its promised runtime, discarding malformed, oversized or unfinished results. Only a checked proper divisor is ever returned. This use of a promised computation requires no way of recognizing a successful approximation before running it. [Maurer, §7.1, Lemma 7.1.2 and Proposition 7.1.3](https://d-nb.info/962723479/34#page=107)

## Evaluating a compact product at both ramified primes

Write \(\pi=\sqrt D\). For a nonzero written atom \(\beta=(a+b\pi)/d\), with integral coefficients and \(d\ne0\), we compute a signed exponent \(k\) and a unit \(z\bmod N\), or a factor of \(N\). Clear the factor of two in the maximal-order basis into \(d\) when necessary. For each nonzero coefficient \(s\in\{a,b,d\}\), divide out the highest power \(N^{v(s)}\) and take the gcd of the remainder with \(N\). A proper gcd finishes the search. Otherwise \(v_p(s)=v_q(s)=v(s)\). Use \(v(0)=+\infty\).

At each of the two ramified primes the uniformizer is \(\pi\), and the valuation of the numerator is
\[
 u=\min(2v(a),\,2v(b)+1).
\]
The competing finite valuations have opposite parity. Define \(k=u-2v(d)\). The residue of \((a+b\pi)/\pi^u\) at both primes is represented by
\[
 \begin{cases}
 (a/N^j)c^{-j} & u=2j,\\
 (b/N^j)c^{-j} & u=2j+1.
 \end{cases}
\]
In the odd case the other term is a multiple of \(\pi\) locally because \(v(a)\ge j+1\). Divide the displayed residue by the unit \((d/N^{v(d)})c^{-v(d)}\) modulo \(N\) to obtain \(z\). This computes the two reductions of \(\beta/\pi^k\) without knowing either input prime.

For a power product \(\prod \beta_j^{e_j}\), compute \(K=\sum e_j k_j\) and \(\prod z_j^{e_j}\bmod N\) by binary arithmetic. A true unit has \(K=0\). When \(K=0\) take the gcd of the latter product minus one with \(N\). The successful mesh point represents an odd power of the mixed fundamental unit, hence this gcd is proper. All computations cost polynomial work in the representation and \(\log D\). In particular a factor denominator divisible by all of \(N\) never requires inverting zero.

The earlier [period-window search](principal-phase-incidence-2026-12-02/large-regulator-precision-invoice.md) already recovers a unit from a window containing a multiple, with a faster square-root-in-width search under its spacing conditions. The computation here applies directly to the maximal orders of the pointwise sample, including helpers larger than \(N\). Division of the proposed center before testing gives the factor \(2^{v_2(h)}\) in (1), while all \(i\)'s together cost only \(O(\log\Delta)\) searches. The previous [compact square-root descent](compact-square-root-descent-2026-12-03/compact-square-root-descent.md) has different helper-size and congruence hypotheses.

For \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), let a proposed measurement provider return a list of dyadic estimates at total cost and length \(\exp(O(Q_N))\) per sampled field, with \(B\le\exp(O(Q_N))\). Independent repetition would give the desired exponent if the joint probability that a good field also has a candidate satisfying (1) were \(\exp(-O(Q_N))\), uniformly in \(N\). Known accurate evaluations of \(L(1,\chi_\Delta)\) charge for the growing conductor. No such provider with this probability has been obtained here.

## How often a direct, short Pell search reaches this same sample

Choose \(N\) uniformly among distinct products of primes in \([\sqrt X,\sqrt{2X})\). Put \(L=\log X,\ Q_X=L^{1/4}(\log L)^{3/4}\), and \(Y=(8X)^C\) with the fixed sampler exponent \(C\). Let \(\rho_D>1\) denote the least positive norm-one unit of the maximal order, allowing either norm convention for the unrestricted unit group. For \(T>0\) satisfying \(\max(3,3T/L)\le c_0\sqrt{L/\log L}\), one fresh list obeys
\[
 \Pr\big[\min_{D\ {\rm in\ list}}\log\rho_D\le T\big]
 \ll_C L^4\exp[-c_1\min(L,L^3/T^2)]
\]
for a positive absolute \(c_1\) and all sufficiently large \(X\).

Indeed the input has atom \(O(L^2/X)\) by the prime number theorem. Conditional on \(N\), the helper scale is between \(Y\) and \(2^C Y\). The prime number theorem bounds every one-helper atom by \(O_C(L/Y)\), and every ordered pair of distinct helpers by \(O_C((L/Y)^2)\). From \(D\) one uniquely recovers the two small input prime factors as a counting argument, with at most two orderings of the helpers. Thus for \(k=0,1,2\) the \(k\)-helper radicand has atom \(O_C(L^{k+2}/(XY^k))\) on \(O_C(1)\) dyadic intervals of scale \(W\asymp_C XY^k\), with lower endpoints chosen \(\ge X\).

In each such interval the least written Pell unit in \(\mathbf Z[\sqrt D]\) is at most \(\rho_D^3\). The conductor-two calculation in the pointwise source gives this index bound on the norm-one subgroup as well. Use \(\theta=\max(3,3T/\log W)\). The preprint estimate counts \(O(W^{1-2c_0/\theta^2})\) eligible squarefree \(D\)'s. Multiplying by the atom bound and summing the dyads gives the display. The previous [bounded-multiplier estimate](bounded-pell-multipliers-and-balanced-inputs.md) counted an exhaustive range of smaller numerical helpers. The present calculation weights the actual polynomial-size prime draws. [Diao, Proposition 8.1](https://arxiv.org/html/2610.28001v1#S8.SS1)

For fixed \(A,K>0\), choose \(\eta>0\) small enough and set \(T=\eta L^{3/2}/\sqrt{Q_X}\). Even \(e^{KQ_X}\) fresh lists have balanced-input averaged hit probability at most \(e^{-AQ_X}\) at that cap, by the union bound. The allowed quarter-scale cap on \(\log\rho_D\) can be as large as \(e^{O(Q_X)}\), far beyond this estimate. The count also says nothing adverse about recovery from a compact representation of a larger unit. The open acquisition question in (1) concerns precisely such a public representation through its approximate phase.
