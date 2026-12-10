# Supplied principal relations and a polynomial marked-factor readout

In the marked nonmonic order, a supplied full-rank lattice of principal ideal profiles can be saturated only at two and then read modulo the original integer. The readout is polynomial in the number and written lengths of the relation vectors; it does not enumerate an exponential-size residue group. If the supplied prime support generates an odd-index subgroup of the Picard group, the procedure necessarily finds a proper factor. These are explicit supplier conditions, not claims that such support and relations have been acquired on every input.

The [one-prime denominator source](one-prime-denominators-and-marked-absolute-unit-images.md) supplies the hidden ramified classes and the bounded-profile interpretation. The [binary ideal-product source](binary-ideal-powers-and-absolute-unit-marks-at-one-prime.md) supplies a principality test returning generator marks without expanding generators or numerical ideal powers. The present reduction combines those operations across several rational primes. ROOT proposed the odd-index refinement and the small-image closure; the paired discussion supplied the valuation-span invariant and the two-primary-only reduction. The all-input \(L[1/4,O(1)]\) existence and acquisition target remains open.

## 1. The supplied data and the exact relation lattice

Use the field \(K\), equation order \(O=\mathbb Z[U]\), involution \(\iota\), mark \(\psi(U)=1\bmod N\), and degree \(d=2h\) of the cited sources. The original integer \(N\) is odd and has at least two distinct prime divisors. The field-size and irreducibility guards of those sources are retained. In particular
\[
 \psi(O^\times)=\{1,-1\},\qquad
 \mathrm N_{K/\mathbb Q}(u)=1\quad(u\in O^\times).
 \tag{1}
\]
For every element with denominators coprime to \(N\),
\[
               \mathrm N(x)\equiv\psi(x)^d\pmod N .
 \tag{2}
\]
The congruence is interpreted by modular inversion of the denominator.

Supply distinct primes \(P_1,\ldots,P_s\) coprime to \(N\operatorname{disc}(O)\). Factor the equation polynomial modulo each \(P_i\) to obtain every invertible prime ideal \(\mathfrak p_{ij}\) above it and its residue degree \(f_{ij}\). Let \(g_i\) be their number, and put
\[
 V=\left\{v\in\bigoplus_i\mathbb Z^{g_i}:
                   \sum_j f_{ij}v_{ij}=0\text{ for every }i\right\},
 \qquad r=\operatorname{rank}V=\sum_i(g_i-1).
 \tag{3}
\]
A basis is obtained by integer normal form. The product
\[
             J_v=\prod_{i,j}\mathfrak p_{ij}^{v_{ij}}
 \tag{4}
\]
has absolute ideal norm one. Let
\[
                 L=\{v\in V:J_v\text{ is principal}\}.
 \tag{5}
\]
The Picard group is finite, so \(L\) has finite index in \(V\). Each principal ideal \(J_v\) has generators of field norm \(+1\) or \(-1\). These lie in \(O[1/(P_1\cdots P_s)]^\times\), and have exactly two possible marks, differing by the global sign in (1).

The extra supplied object is a full-rank lattice \(W\subseteq V\), given by a binary integer basis. Run the binary ideal-product contractor on each basis vector. If a vector is nonprincipal, return that failed profile rather than assert completeness. Otherwise \(W\subseteq L\), and the contractor returns its generator marks. No expanded principalizer is requested. A common-multiple proposal \(W=MV\), with \(M\) written in binary, is one concrete input; its principalities are tested, not assumed.

## 2. Only two-primary relation saturation is required

Maintain a basis \(w_1,\ldots,w_r\) of the current principal lattice \(W\). Enumerate the nonzero vectors \(c\in\{0,1\}^r\). Whenever
\[
                    v=\tfrac12\sum_j c_jw_j
 \tag{6}
\]
belongs to \(V\), test its ideal for principality with the binary contractor. If it is principal, adjoin \(v\), update to Hermite normal form, and restart. Each enlargement has index two. There are at most
\[
                         \log_2[V:W_{\rm initial}]
 \tag{7}
\]
enlargements. The basis coordinates have polynomial bit length in the initial integer data and this index's bit length.

When no test succeeds, \([L:W]\) is odd. Indeed, any nontrivial two-primary part of the finite group \(L/W\) contains a coset of order two. Reducing twice its representative in the displayed basis gives a nonzero vector \(c\) in (6), up to addition of \(W\). Principal membership is unchanged by that addition, so the test would have found it. This argument needs no class-group presentation and does not saturate at odd primes dividing \(4h\).

Obtain the two marks for every final basis ideal, and choose one, \(x_j\). By (2),
\[
                         x_j^d\equiv \sigma_j\pmod N,
                         \qquad \sigma_j\in\{1,-1\}.
 \tag{8}
\]
Since \(N>2\), this determines the signed norm of its generator without reconstructing that generator. Set \(s_j=0\) or \(1\) according as \(\sigma_j=1\) or \(-1\). Compute the parity kernel
\[
                   \{a\in\mathbb Z^r:\ \sum_j s_ja_j=0\bmod2\}.
 \tag{9}
\]
For each integer basis column \(a\), form \(\prod_j x_j^{a_j}\bmod N\) by modular binary powering; negative exponents use modular inverses. Include \(-1\). These are precisely generators for the marks of norm-positive principal profiles in \(W\), together with the original-order units. Squaring all generators is not a substitute for (9): it would erase the mixed signs being sought.

All operations after the principal-profile queries are polynomial in the written data. In particular large binary kernel coefficients are never expanded as products of field elements.

## 3. A small image or an immediate factor

Every resulting generator \(x\) satisfies \(x^d=1\bmod N\). Process these generators one at a time, maintaining the distinct residues in the subgroup generated so far. Start with \(1,-1\). On adjoining \(x\), freeze the old subgroup and form \(a x^j\) for its stored \(a\) and \(0\le j<d\). Discard duplicates modulo \(N\). For each new residue \(b\), compute \(\gcd(b-a,N)\) against the previously stored distinct residues. A proper gcd is returned immediately.

If no proper gcd occurs, at most \(d\) distinct residues can have been stored. For every \(p\mid N\), reduction injects the stored set into the roots of \(X^d-1\) in \(\mathbb F_p^\times\): two distinct residues equal modulo \(p\) would have a proper difference gcd, since they are unequal modulo \(N\). There are at most \(d\) such roots, even when \(p\mid d\). Thus a \((d+1)\)-st distinct residue forces a proper gcd with an earlier one.

A successful insertion pass therefore uses at most \(d^2\) modular products and \(O(d^2)\) difference gcds; repeated candidates are recognized by their literal residue before any gcd work. If it finishes without a factor, the resulting set is the whole generated subgroup. It is cyclic, has order dividing \(d\), and injects into \(\mathbb F_p^\times\) for every \(p\mid N\). This proves a polynomial readout for arbitrarily many supplied generators. No factorization of \(N\), discrete logarithm, or enumeration of \(d^{\text{number of generators}}\) elements is used. Prime powers cause no exception: the injection argument deliberately reduces to the underlying prime fields.

## 4. Why odd-index support forces success

Let \(C\subseteq\operatorname{Pic}(O)\) be generated by the classes of all the supplied \(\mathfrak p_{ij}\). Suppose that \(C\) has odd index. The one-prime source constructs, for each nonempty proper set \(D\) of primary prime divisors of \(N\), an invertible ideal
\[
 I_D=\prod_{p\in D}(p^{e_p},U-1)^hO,
 \qquad [I_D]\in\operatorname{Pic}(O)[2].
 \tag{10}
\]
This formula is used only in the existence proof; the algorithm is not given the factors. Since an odd-order quotient kills every two-torsion image, \([I_D]\in C\). Choose a fractional ideal \(J\) supported on the supplied primes with \([J]=[I_D]^{-1}\), and write \(I_DJ=(\beta)\). Then
\[
                         \gamma=\beta/\beta^\iota
 \tag{11}
\]
has norm one and finite valuations supported on the supplied prime set, which is stable under \(\iota\). Its profile \(v\) lies in \(L\). At the input primes its mark is \(-1\) on \(D\) and \(+1\) on the complement, by the local \(T^h\) calculation in the one-prime source.

After Section 2, let \(a=[L:W]\), an odd integer. Then \(av\in W\). Any generator of \(J_{av}\) differs from \(\gamma^a\) by an original-order unit. By (1) it has norm positive and the same mixed sign pattern up to a global sign. Hence the subgroup read in Section 3 contains a nonglobal square root of one. Comparing that residue with 1 gives a proper factor, so the small cyclic no-factor outcome is impossible.

The argument only needs the supplied support to contain one such \([I_D]\); odd Picard index is a sufficient all-primary condition. Neither property is inferred from the number of primes, a distribution heuristic, or the existence of many unramified characters.

## 5. Work, individual principal tests, and the remaining acquisition

Let \(s_0\) denote the dense field, log-basis, and supplied prime-ideal data, excluding profile exponents. The cited binary contractor uses \(s_0^{O(d)}\) work for its bounded norm search, with additional polynomial work in the total binary exponent length. It preserves generator marks by reducing ideals using principal factors of mark one. Combining it with (6)--(9) gives
\[
  2^r\,s_0^{O(d)}
       \operatorname{poly}\!\left(r,\log(2[V:W_{\rm initial}]),
                                    \text{initial exponent lengths}\right)
 \tag{12}
\]
expected bit work, followed by polynomial modular readout. Empty rank is permitted, but cannot meet the odd-support-index success condition for an input with a proper primary split.

Discarding inert prime blocks changes neither the class support nor \(V\): their sole prime ideal is \(P_iO\), a principal ideal, and their profile block has rank zero. At native \(d=O((\log N/\log\log N)^{1/4})\), with total dense active field and prime-ideal data of polynomial size in \(\log(2N)\), and \(r=O(Q_N)\), where
\(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), this is \(\exp(O(Q_N))\) whenever the remaining displayed input lengths are at most \(\exp(O(Q_N))\). Thus logarithmically many fully split auxiliary primes can fit the target rank budget. The dependence on those supplied lengths is explicit. There is no numerical denominator-depth scan.

A single written invertible ideal coprime to \(N\) is already testable at the target cost: reduce it by the binary primitive, then use the norm bound equal to its index. Neutral-unit logarithm reduction supplies a complete height cap, and the norm/index listing multiplier is two. Having this membership test does not by itself acquire a full-rank lattice of principal profiles or an odd-index Picard support.

There is a precise obstruction to attempting that acquisition only by roots of the public units and rational auxiliary primes. At every unramified \(P_i\), the valuation vector of the rational element \(P_i\) is constant on all \(\mathfrak p_{ij}\). The original units have zero valuation. Taking products, inverses, and any roots that happen to lie in \(K\) preserves the rational span of these block-constant vectors. Every resulting valuation is an integer; imposing norm magnitude one forces each block constant to be zero, because its weighted total is \(d\) times that constant. Therefore this procedure can recover maximal-order units, but it cannot create a nonzero denominator profile. More generally root saturation never enlarges the rational valuation span of its seeds.

What remains unacquired is a support with the required Picard coverage and enough actual principal relations to start with full rank. A tested binary multiple \(MV\) may supply the latter on a named instance; the existence of a short successful multiplier or productive support is not proved here. A number-field relation collector could supply its verified principal ideal profiles to this receiver; the PR currently verifies rational square relations and does not supply the required field-ideal labels or either completeness condition. No uniform class distribution or free principalization is used.
