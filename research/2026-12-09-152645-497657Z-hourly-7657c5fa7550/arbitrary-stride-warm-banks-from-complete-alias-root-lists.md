# Arbitrary-stride warm banks from complete alias root lists

The [direct public warm source](direct-public-banks-of-warm-unsquared-replica-lags.md) requires a bound on the actual frequencies. A unit stride can destroy that bound. Here a complete small-root list either discovers a useful arithmetic split or certifies that the entire requested bank still has the public law. This is an actual warm source, with a numerical \(O(m)\) label cost; it does not supply the cold power needed by the factor receiver.

Let \(n>1\) be odd, \(\ell=\operatorname{bitlen}(n)\), and suppose every prime divisor exceeds \(2m\), where \(m\ge1\) is supplied. Supply a unit stride \(s\bmod n\). The target latent variable is the unsquared lag \(W=2(J_1-J_2)\bmod n\) in the globally normalized common-unit-low law
\[
 \Pr(u,J_1,J_2)\propto|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m},\qquad
 F_n(z)=\sum_{v^2=1\bmod n^2}e_{n^2}(zv).                    \tag{1}
\]
For \(j\in\{2,3\}\), put
\[
 H_j=\left\lfloor\frac{\ell-1}{j}\right\rfloor,\qquad
 q_j=\max\{0,\lfloor H_j^2/\ell\rfloor-3\},\qquad B_j=2^{q_j}.
                                                               \tag{2}
\]
Thus \(B_2\asymp n^{1/4}\) and \(B_3\asymp n^{1/9}\), with absolute constant factors as \(n\) grows.

**Two-prime source.** If \(n\) is promised to have exactly two distinct prime divisors, then for every \(1\le B\le B_2\) the following bank has an exact sampler in
\[
             O((m+1)\operatorname{poly}(\ell,\log(2m),R)).       \tag{3}
\]
Here \(R\) bounds the number of output signs and the bit work and output length of a supplied sequential policy. At each step the policy chooses an integer \(v_i\) and a rational rotation \(\phi_i\), possibly from preceding signs, and on every path satisfies \(\sum_i|v_i|\le B-1\). The returned transcript has the same law as successive conditional coins
\[
          \Pr(b_i\mid W,\text{preceding signs})
           =\frac{1+b_i\cos(2\pi(sv_iW/n+\phi_i))}{2}.          \tag{4}
\]
No factors are supplied, no rare factorization gate is used, and no list of \(B\) frequencies is generated. On one possible deterministic branch the algorithm obtains the full factorization from a unitary split and the two-prime promise. It then samples the target directly. On the other branch the public surrogate is proved exact for the entire bank.

For a power of two \(B\), descending dyadic \(v_i\) and the established feedback rotations give an exact Fejér label at the arbitrary unit stride \(s\). Permuting those carriers is allowed. No bound on \(|s|(B-1)\) is needed. The promises about the prime bases and their number remain explicit. Testing all primes through \(2m\), if desired, already costs \(O(m\operatorname{poly}(\ell))\); any found factor is separate verified progress.

## What a non-public Fourier coefficient forces

Put \(r=\omega(n)\), and define
\[
 h_a=\binom{2m}{m+a}/\binom{2m}{m}\quad(|a|\le m),
 \qquad h_a=0\quad(|a|>m).
\]
For \(D=p^e\parallel n\), the cosine expansion in the direct public source has constant row normalizer because \(D>2m\). At any frequency \(k\), its conditional difference characteristic is \(h_{a_D}^2\) if there is a label \(a_D\in[-m,m]\) congruent to \(k\pmod D\), and zero otherwise. The label is unique and the characteristic is independent of the common low. Consequently
\[
           \Phi_W(k)=\prod_{D\parallel n}h_{a_D}^2,             \tag{5}
\]
with value zero if any label is missing. The public sum of \(r\) independent cosine differences on modulus \(n\), denoted \(T_r\), has characteristic \(h_a^{2r}\) when \(k\equiv a\pmod n\) for \(|a|\le m\), and zero otherwise. Its component sampler is the polynomial-bit dyadic-envelope routine in the direct source.

Suppose (5) is nonzero. Group the whole prime powers by their labels and write
\[
                G_a=\prod_{D:a_D=a}D.
\]
These are pairwise coprime and their product is \(n\). In fact
\[
                         (n,k-a)=G_a.                         \tag{6}
\]
For if a prime assigned to another label divided \(k-a\), it would divide a nonzero difference of two labels of absolute value at most \(2m<p\). Thus (6) is a product of whole prime powers and is a unitary divisor: \((G_a,n/G_a)=1\).

If there is only one nonempty group, \(k\equiv a\pmod n\) and the target and public characteristics agree. Otherwise the largest group is proper and at least \(n^{1/2}\) when \(r=2\). When \(m=1\) it is at least \(n^{1/3}\), regardless of \(r\), since there are only three labels. Conversely a nonzero public coefficient always agrees with the target. It is therefore enough to find all frequencies \(k=st\), \(0<|t|<B\), having a proper unitary gcd in (6) above the applicable threshold.

## Complete root lists, with no frequency scan

For every integer \(-m\le a\le m\) and each sign \(\epsilon\in\{-1,1\}\), form the monic polynomial
\[
                  F_{a,\epsilon}(U)=U-a(\epsilon s)^{-1}\pmod n.
                                                               \tag{7}
\]
We list every integer \(0\le t<B\) for which this polynomial vanishes modulo some divisor \(d\mid n\) with \(d\ge2^{H_j}\). Use \(j=2\) for the two-prime source. The \(B=1\) case has no nonzero frequency and needs no root search. Otherwise (2) gives \(B\le2^{\lfloor H_j^2/\ell\rfloor-3}\).

Here is the exact existing small-root certificate. Set dimension \(d_0=4\ell\), multiplicity \(v=4H_j\), and \(X=2^{\lfloor H_j^2/\ell\rfloor-3}\). Use the scaled coefficient vectors of
\[
 n^{v-i}F(U)^i\quad(0\le i<v),\qquad
 U^iF(U)^v\quad(0\le i<d_0-v),
 \qquad U\mapsto XU.
\]
Their triangular determinant is \(n^{v(v+1)/2}X^{d_0(d_0-1)/2}\). The explicit LLL bound in the [exact-length divisor-window proof](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof) gives a nonzero integer polynomial \(g\) with \(|g(t)|<d^v\) at every such target \(t\); each basis row is divisible by \(d^v\) there. Hence \(g(t)=0\) over the integers. Extract all integer roots of \(g\), keep \(0<t<B\), compute \((n,\epsilon st-a)\), and retain only proper unitary gcds. The lattice has dimension \(O(\ell)\), coefficient bit lengths \(O(\ell^2)\), and at most \(4\ell-1\) candidate roots. The divisor \(d\) need not be prime, and its upper size is irrelevant to the certificate. All failed candidates have the same polynomial work bound.

The thresholds cover the groups above, since \(n^{1/j}\ge2^{H_j}\). Thus after \(2(2m+1)\) polynomial root-list calls, either a proper unitary gcd was found or
\[
              \Phi_W(st)=\mathbb E e_n(stT_r)
                         \qquad(|t|<B).                      \tag{8}
\]
A returned root with a proper nonunitary gcd is not treated as a complete factorization. It may be recorded as progress, but is ignored for the exact-source branching rule. Public cases with gcd \(n\) are likewise ignored: their coefficients are already represented by \(T_r\).

## Completing the exact source

Under the two-prime promise, a found proper unitary gcd partitions \(n\) into two prime powers with different prime bases. Integer-root tests and primality certification recover those bases and exponents in polynomial bit work. No general factoring routine is invoked. For each now known \(D\), draw two independent public cosine integers on modulus \(D\), take their difference \(\delta_D\), and set \(W=\sum_D(n/D)\delta_D\pmod n\). Their full local characteristic is exactly the one in (5), so this draws the actual lag law. Run the policy on that lag.

If no unitary gcd was found, draw the public \(T_2\) on modulus \(n\) and run the policy on it. At a fixed complete transcript, its probability is a trigonometric polynomial with frequencies \(st\), \(|t|<B\), because \(\sum_i|v_i|\le B-1\). Equation (8) therefore proves equality of the full transcript law, even when the policy is adaptive. The public \(T_2\) is not reported as an actual lag. The deterministic root-list stage and the polynomial expected cosine draws prove (3).

The exact number of labels \(2m+1\) is charged. In particular \(m\le\exp(CQ_n)\), \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\), gives \(\exp(O(Q_n))\) work on the promised two-prime inputs and permits \(B\asymp n^{1/4}\) at any supplied unit stride. This remains a warm result. At the visibility power \(m\asymp D_*^2\log\log n\), both the prime-size promise and this numerical-label invoice fail to give the required target source.

## A generic first-power source or split

For arbitrary odd \(n\), supply its exact \(r=\omega(n)\), take \(m=1\), and let \(B\le B_3\). Use the same root-list procedure with \(j=3\), now only six calls. If a proper unitary gcd is found, return that verified split as the output of this source-or-split operation. It is not automatically a complete factorization when \(r>2\). If none is found, (8) holds and the public \(T_r\) yields the exact bank in polynomial expected bit work. The output type distinguishes these two outcomes. An unknown \(r\) supplies at most a menu of candidate public laws; no exact sampler is asserted without it.

The split search itself is deterministic and has a public \(O((m+1)\operatorname{poly}(\ell,\log(2m)))\) cap for every written instance; it is polynomial in the written length at \(m=1\). The cosine samplers and sign coins have polynomial expected work, including binary-power and phase guards, as in the direct public source. A false promise about the prime bases or \(r\) supplies no correctness guarantee. These warm contractors do not establish all-input \(L_n[1/4,O(1)]\) factorization.
