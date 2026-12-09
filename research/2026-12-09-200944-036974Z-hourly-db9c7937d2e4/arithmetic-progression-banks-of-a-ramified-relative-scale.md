# Arithmetic-progression banks of a ramified relative scale

Keep the setting of [interval banks at a supplied depth count](interval-banks-at-any-supplied-depth-count-of-a-ramified-line.md): \(M\ge3\) is odd and squarefree, \(h=\omega(M)\) and \(0\le r\le h\) are supplied, \(n=M^3\), and two independent primitive generators on one critical line give unit outputs
\[
 Q_i=u_i^2+M c_i v_i^2\pmod n,\qquad
                  (M,c_1c_2(c_1-c_2))=1 .
\]
The line is conditioned to have exactly \(r\) depth-zero prime bases. The output pair is acquired as two independent uniform square units. Write \(R=Q_2/Q_1\bmod n\), and let \(T=\lambda^2\bmod n\) be the actual relative generator scale.

After seeing the output pair, supply one unit-affine master \(Y=[AT+B]_n\), and a canonical progression mask
\[
 E=\{x\in\mathbb Z: a\le x<b,\ x\equiv c\pmod J\},
 \qquad 0\le a\le b\le n,\quad J\ge1,\quad (J,M)=1.             \tag{1}
\]
There is an exact sampler of the bit \(\mathbf1_{Y\in E}\), with polynomial expected bit work, including only the **bit length** of the binary stride \(J\). There is no numerical \(J\)-term mask expansion.

The result extends to a written finite list of pairwise disjoint masks (1), returning their categorical label or the complement. All bits then refer to the same physical scale. Arbitrary overlaps have the explicit Boolean-atom invoice below. The supplied prime count, the supplied depth count, and the common-power setting remain assumptions.

## One congruence on the mask's own index

Let \(D\mid M\) be the product of the outside, depth-zero prime bases. The base source acquires its exact weighted subset law implicitly. For each unit slope class modulo \(D\), the conditional scale is a uniform \(D\)-point coset on the full \(n\)-grid, with spacing
\[
                              m=n/D .
\]
The complementary value \(T=R\bmod(M/D)^3\) is fixed. A unit-affine map preserves a complete coset and its uniformity, even when its binary coefficient causes many canonical wraps. Thus, conditional on the slope class, the master values are precisely
\[
                  x\equiv x_0\pmod m,\qquad 0\le x<n,          \tag{2}
\]
for a computable \(0\le x_0<m\). No wrap enumeration is required.

Write the mask's own points as \(x=c+Jz\). Their indices \(z\) form one consecutive integer interval of length
\[
             K=|E|
              =\left\lfloor\frac{b-1-c}{J}\right\rfloor
                 -\left\lfloor\frac{a-1-c}{J}\right\rfloor ,
                                                                    \tag{3}
\]
with \(K=0\) for an empty window. The unit-stride assumption gives \((J,m)=1\). Membership of this point in (2) is exactly
\[
                    z\equiv J^{-1}(x_0-c)\pmod m.             \tag{4}
\]
The number \(C\) of such indices is one floor difference, and
\[
                 |C-K/m|<1,\qquad
             \left|\frac CD-\frac Kn\right|<\frac1D.          \tag{5}
\]
This proves the discrepancy from the **actual full-grid mask count** \(K/n\), independently of the numerical stride or the physical window length. Estimating the two interval endpoints separately is unnecessary.

The counts, the inverse in (4), and the affine coset residue all cost polynomial work in the written bit lengths. At a known \(D\), enumerate the at most \(D\) unit slope classes as in the base source, form their cosets, and average these counts. The result is the exact rational conditional probability \(F_D(E)\), with
\[
                  |F_D(E)-K/n|\le1/D.                        \tag{6}
\]
This enumeration costs \(O(D\operatorname{poly}(\text{written bits}))\); it needs no factorization of \(M/D\). The base source schedules it only when its numerical size is paid. A cyclic physical window can be split into its two ordinary pieces, with that written piece count charged.

## The same latent-subset algorithm pays the count

The base source draws its sparse prime flags and accepts them with a binomial ratio, then retains a latent uniform subset of the unflagged primes. Membership decisions are revealed by exact hypergeometric probabilities only when a prime is discovered. This gives precisely the required outside-product law without listing its prime factors.

Use a fresh single uniform comparison tape and cutoffs \(S=2,4,8,\ldots\). Trial division through \(S\) reveals selected labels at this scale. When the full product \(D\) is known and \(D\le S\), compute the exact \(F_D(E)\) and finish by comparison. Otherwise the actual product satisfies \(D>S\), whether it is still unknown or merely too large for numerical enumeration. Equation (6) then puts the true conditional probability in
\[
                         [K/n-1/S,\ K/n+1/S].                \tag{7}
\]
Outside this strip the bit is already decided. Inside it, refine with the same latent subset and comparison tape.

For each fixed latent subset the tape is independent and uniform. Reaching the next stage has probability at most \(2/S\). The next trial division and any terminal class enumeration cost \(O(S\operatorname{poly}(\text{written bits}))\), so their unconditional work is polynomial. There are \(O(\log M)\) stages. The rational comparisons and exact prime-membership coins have polynomial expected precision, as in the base proof. This establishes the binary-stride bit source, including empty masks and zero-probability events, without a supplied mask normalizer.

## Disjoint categories and explicit overlap accounting

Suppose \(E_1,\ldots,E_\ell\) are pairwise disjoint masks of the form (1), for the same master. Their disjointness can be checked in polynomial bit work: intersect their physical windows and use generalized CRT for their two residue congruences, then test whether the resulting progression meets the intersection window. All moduli here are supplied integers; this check needs no factorization.

Add the complement as the final category. The uniform masses are \(K_i/n\) and \(1-\sum_iK_i/n\). For a fixed coset, its exact category counts are nonnegative and sum to \(D\). For every cumulative union of the first \(j\) masks, (5) gives
\[
 \left|\frac{\sum_{i\le j}C_i}{D}
                       -\frac{\sum_{i\le j}K_i}{n}\right|
                                  \le\frac jD\le\frac\ell D. \tag{8}
\]
Averaging over slope classes preserves the bound and the ordered CDF.

At a deferred stage, place strips of radius \(\ell/S\) about the at most \(\ell\) uniform cumulative boundaries. If the one tape lies outside their union, all true CDF comparisons are settled and the categorical label is known. Otherwise refine. Once \(D\le S\) is known, enumerate the same slope classes once and compute their entire exact category vector. The unresolved union has length at most \(2\ell^2/S\), while the stage work is \(O(\ell S\operatorname{poly}(\text{written bits}))\). The resulting expected invoice is polynomial in \(\ell\), \(h\), and the written bit lengths. Zero-mass categories and repeated CDF boundaries cause no difficulty.

For arbitrary overlapping masks, a membership vector instead means a Boolean atom. An intersection of any sublist is one canonical progression window, or empty: intersect the windows and solve the supplied residue congruences by generalized CRT. Its resulting stride is a divisor of \(\operatorname{lcm}(J_1,\ldots,J_\ell)\), hence is still a unit modulo \(M\), and its written length is polynomial in the total input length.

One may explicitly form all \(2^\ell\) atoms by inclusion--exclusion. Across their expressions there are at most \(3^\ell\) signed intersection terms. Their uniform and conditional counts are exact integers despite the signed representation. The total term count bounds every cumulative discrepancy by \(3^\ell/D\). Thus the same cutoff proof supplies a safe \(\operatorname{poly}(3^\ell,\text{written bits})\) invoice. A supplied smaller disjoint or Boolean-atom decomposition may be used with its actual term count instead. There is no assertion of polynomial work in an arbitrary overlapping list's length alone.

Several pieces with the same desired output label may be grouped after a disjoint categorical sample. This prices a written AP union; it does not generate the entire numerical \(J\)-vector of residue classes for free.

## What is and is not normalized

The conditioned depth sector and the output pair are acquired by the base source without rejection into that sector. An additional AP event is different. Let its actual conditional mass, after the output pair is fixed, be \(\pi\). Repeating a paid joint bank until that event occurs gives a finite-bank law conditioned on it, with expected cost equal to the unconditioned expected work divided by \(\pi\). Each attempt here holds the output pair fixed but restarts fresh independent flags, latent outside subset, and comparison tape. This regenerative identity does not require the cost of one attempt to be independent of its success. Retaining the old outside subset instead gives trials conditional on that fixed \(D\), with mass \(\pi_D\) and the uniform per-call work bound divided by \(\pi_D\); it is a different conditioning procedure and cannot use the mixture mass \(\pi\). If the relevant mass is zero, it provides no normalized law. The AP theorem supplies neither a positivity certificate for every class nor a relative normalizer at a tiny mass.

For a fixed outside product, (6) gives the concrete bound
\[
                       F_D(E)\le |E|/n+1/D.                 \tag{9}
\]
For \(\ell\) disjoint masks their union has probability at most
 \(\sum_i|E_i|/n+\ell/D\). For example, on balanced \(M=pq\) in the single-outside sector, \(D\asymp\sqrt M\). A named AP mask of full-grid mass at most \(M^{-1/2}\) then has actual probability \(O(M^{-1/2})\), uniformly in its supplied address and in the unit-affine master. A subpower list does not turn this estimate into a constant-probability hit.

The full relative scale would expose the hidden support: since \(T\equiv R\pmod M\), its canonical representatives satisfy
\[
             \gcd\!\left(M,\frac{T-R}{M}\right)=M/D.          \tag{10}
\]
At an outside prime, (5) of the base source makes \(T-R\) have valuation exactly one; on a positive-depth component it vanishes modulo \(p^3\). Thus (10) is proper when \(0<r<h\). The AP source does not return the argument of this gcd. A supplied singleton candidate can already be gcd-tested directly; a long addressed window still needs a paid operation selecting or testing its relevant candidate. The bit does not acquire that operation by itself.

In particular, fresh AP-bit calls do not retain one \(T\) for successive binary refinements. A coherent finite bank retains one scale only for its written mask collection. If an adaptive decision tree is expanded in advance, its full atom or mask inventory is charged. Conditioning on earlier answers changes the comparison tape, so the unconditional \(O(\ell^2/S)\) reach bound cannot be applied anew to a retained path.

The base source's optional retained outside-support state can be reused across **fresh physical records** with fresh tapes, and these AP masks may be selected after earlier records. For each fixed retained subset, (6)--(8) hold uniformly for the new written masks, so the same per-call expected invoice applies. This retains the outside support, not an old generator scale. Likewise, an ambient \(M^a\), \(a\ge3\), is allowed with the base source's modified flags when the observed scale is reduced modulo \(M^3\); the full written ambient modulus remains charged.

This is an exact binary-stride observation source on the stated supplied-count family. It does not provide a full scale, a tiny-class normalized sampler without its mass charge, or all-input \(L_M[1/4,O(1)]\) factorization. The own-mask index proof and the latent-subset transfer were developed with ROOT and the ramified-bank author.
