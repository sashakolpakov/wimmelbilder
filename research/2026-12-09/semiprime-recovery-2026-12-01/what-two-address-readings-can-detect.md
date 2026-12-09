# What two address readings can detect

A public experiment can test a proposed joint score on two numerical addresses without knowing either prime divisor. Its output measures how much of the score depends on the two addresses having the same four local signs. On the registered address distribution, every score of one linear combination with unit coefficients has negligible contrast at the quarter scale. The ratio of the two addresses preserves a square-class constraint exactly. Obtaining a divisor this way with inverse-quarter probability across all inputs remains open.

## Public pair experiment

Let \(N=pq\) with distinct odd primes. Fix a progression of representatives \(I=\{0\le x<N:x\equiv v\bmod B\}\), with \(B\) coprime to \(N\), and fix the two public Jacobi symbols of \(x/2,x-1\). Let \(P\) be the addresses in the progression with those symbols and with \(x,x-1,x-2\) units. Two addresses in \(P\) have the *same sector* when their two Legendre symbols agree at each of the two primes. There are four possible sectors since the public Jacobi symbols are fixed. We use \(B\le L_N[1/4,O(1)]\) and balanced primes for the asymptotic estimates. [Registered address distribution](registering-a-third-anchor-on-a-small-grid.md)

Choose two units \(c_1,c_2\). Draw independent uniform residues \(u,v'\bmod N\) and compute

\[
 A=c_1u^2,\quad D=c_2(v')^2,\qquad X=(1-D)/(A-D),\qquad Y=AX\pmod N.
\]

Score the pair only when the denominator is a unit, \(X,Y\in P\), and \(X-Y\) is a unit. Score every other draw zero. A proper gcd during these tests can also be returned as a divisor. The formulas impose \(Y-1=D(X-1)\). Conversely, each eligible pair uniquely specifies \(A=Y/X\) and \(D=(Y-1)/(X-1)\). Their difference is \((X-Y)/(X(X-1))\). If both required square ratios \(A/c_1,D/c_2\) exist, there are four choices for each root modulo \(N\), hence exactly **16 preimages**. These are raw per-draw counts, including the cost of rejection. This uses the same elementary conic parametrization principle as the earlier single-address dilation. [Earlier dilation measurement](dilated-conic-correlation-and-character-test.md)

Let \(K(x,y)\in[-1,1]\) be any public score that can be evaluated from the two addresses. Define \(S\) as its raw expectation for \((c_1,c_2)=(1,1)\). Define \(M\) as four times its raw expectation for independent uniform residues \(X,Y\), with the same eligibility checks. Then

\[
 S-M=\frac4{N^2}
 \sum_{\substack{x,y\in P\\(x-y,N)=1}}
 (4\mathbf 1_{\rm same}(x,y)-1)K(x,y).
\]

Both expectations on the left can be estimated using only public inputs. The indicator on the right is for the proof. In the same-sector population, \(Y/X\) and \((Y-1)/(X-1)\) are actual squares modulo \(N\). In the independent population both ratios already have positive *Jacobi* symbol; their named local signs can still vary. This distinction is lost if one keeps only their Jacobi symbols.

There is an exact check of what a measurable difference buys. Let \(a\) be any positive-Jacobi unit to be tested, draw independent fair bits \(i,j\), and use \((c_1,c_2)=(a^i,a^j)\). If \(a\) is a square, the raw expectation is exactly \(S\). Otherwise it is exactly \(M\): for every eligible ordered pair precisely one of the four choices gives the required square ratios. This equality includes all the deletions above. The score must use only information also available for the independent pair, or average over extra public randomness with the same law. In particular, a score receiving the generating roots for only one arm would implement a different experiment.

Put \(\lambda=|P|/N\). For \(|S-M|\ge\lambda^2\epsilon\), all three expectations can be distinguished to the necessary precision with \(O(\lambda^{-2}\epsilon^{-2}\log(1/\eta))\) raw draws at error probability \(\eta\). Indeed each scaled score has variance \(O(\lambda^2)\), by the preimage counts, so independent blocks and a median suffice. An upper bound on \(B\) and the registered density \(\lambda\asymp1/B\) suffice for choosing the sample budget. Fresh calibration is required for a score selected by screening data. This yields fixed-modulus square *decision* under a contrast promise. A separate algorithm or a measured proper-gcd event is needed to output a divisor. The earlier single-address reduction obtains named signs from a detectable sector mean. [Chosen-query reduction and its scope](what-a-full-address-contrast-recovers.md)

## Reading one linear projection

For units \(u_0,v_0\bmod N\), let \(K(x,y)=k(u_0x+v_0y\bmod N)\) for an arbitrary bounded public function \(k\). Uniformly over the function and slopes,

\[
 \frac{|S-M|}{4\lambda^2}
  \ll \frac{B^2(2+\log N)^2}{\sqrt{\min(p,q)}}.
\]

Here is the calculation, which also permits a different fixed sector for each address. For a prescribed projection value \(h\), put \(y=(h-u_0x)/v_0\). At a prime \(\ell\mid N\), the four simple roots of \(x,x-1,y,y-1\) are distinct except when \(h\in\{0,u_0,v_0,u_0+v_0\}\bmod\ell\). For any other \(h\), expand the four specified sign indicators as a product of factors \((1\pm\chi)/2\). Each nonempty subset gives a nonsquare polynomial with at most four distinct roots. The complete multiplicative and mixed additive character bounds give a normalized zero-frequency coefficient \(1/16+O(1/\sqrt\ell)\) and nonzero coefficients \(O(1/\sqrt\ell)\). Enforcing the other exclusions removes only a bounded number of points. The condition \(x=y\) can hold identically only at an already exceptional \(h\). [Character bounds and progression completion used for the registered sampler](full-address-polynomial-jacobi-controls.md)

For a good \(h\) at both primes, CRT therefore gives constant coefficient \(1/256+O(1/\sqrt{\min(p,q)})\) for a prescribed ordered sector pair and the latter error bound at every other frequency. The normalized Fourier coefficients of each progression indicator have absolute sum \(O(2+\log N)\). The same holds after an invertible affine change of variables. Multiplying the two indicators for \(x,y\) costs at most the product of their absolute sums. Thus the raw mass at \(h\) for that ordered sector pair is

\[
 \frac{\#\{x\in I:(h-u_0x)/v_0\in I\}}{256N^2}
 +O\!\left(\frac{(2+\log N)^2}{N\sqrt{\min(p,q)}}\right).
\]

The exceptional \(h\)'s have total raw mass \(O(1/p+1/q)\) because each fiber contains at most \(N\) pairs. The displayed main term cancels pointwise when taking four times the sum for the four equal sector pairs minus the sum for all sixteen ordered sector pairs. Summing absolute errors over \(h\) proves the bound, including for an arbitrarily selected subset of projection values. It bounds one projection of a pair; two invertible linear measurements of the same pair can retain the entire pair.

## Which mask features could register

For illustration take the *full*, unpunctured pair sum over \(P^2\) and \(K(x,y)=\langle f(x),f(y)\rangle\) with real vectors of norm at most one. If \(m=|P|\) and \(G\) is their Gram matrix, its normalized contrast is

\[
 e=\frac1{m^2}\sum_{\chi\ne1}v_\chi^{\mathsf T}Gv_\chi
 \le\frac{3\|G\|_{\rm op}}m.
\]

The three vectors \(v_\chi\) evaluate the three nontrivial sign characters of the two hidden bits. Their squared lengths are all \(m\). The identity follows from \(4\mathbf1_{\rm same}-1=\sum_{\chi\ne1}v_\chi(x)v_\chi(y)\), without any assumption that sector sizes are equal. Orthonormal feature rows give exactly \(3/m\); in the actual punctured experiment their kernel vanishes on every eligible pair. A bounded operator norm likewise cannot provide a large unpunctured contrast. The normalized difference from removing pairs with a nonunit difference is at most \(3(1/p+1/q)/\lambda^2\), negligible on the stated scales. Applying this statement to a proposed mask bank requires specifying its *address feature vectors* and their normalization. A near-flat optical mask theorem alone does not specify them.

## Finite check

The [replay script](check_paired_address_scores.py) checks the raw multiplicities at modulus 77. The following examples use \(B=5\), cell 2, and public signs \((+,-)\). The entries are exact integers \(4\sum_{\rm same}K-\sum_{\rm all}K\) on the eligible ordered pairs. To compare inputs divide by \(|P|^2\).

| Modulus | Addresses in the cell and public class | Eligible pairs | Additive defect | Trace difference | Difference-only control |
|---:|---:|---:|---:|---:|---:|
| 14,039 | 694 | 473,074 | −10,376 | 70 | 1,910 |
| 67,591 | 3,336 | 11,042,114 | −46,586 | 3,342 | 16,882 |

The scores are the public Jacobi symbols of \((x+y)^N-x^N-y^N\), \((x-y)(D_N(x)-D_N(y))\), and \((x-y)^2+1\) respectively, where \(D_m(x)=(1+T_m(2x-1))/2\) and \(T_m\) is the first-kind Chebyshev polynomial. The additive defect is homogeneous; on the fixed public class its symbol depends only on \(y/x\). The trace score uses both addresses. For odd \(m\), the half-angle identities give \(D_m(x)=xA_m(x)^2\) and \(D_m(x)-1=(x-1)B_m(x)^2\) over \(\mathbb Z[1/2]\). They follow by writing \(A_m=T_m(\sqrt{x})/\sqrt{x}\) and \(B_m=U_{m-1}(\sqrt{x})\) with \(U\) the second-kind polynomial. Consequently this transformation preserves the four signs wherever both outputs are regular. Binary doubling for Chebyshev polynomials evaluates the score with \(O(\log N)\) ring operations. The trace construction and its permutation criterion are classical. [Dickson polynomial criterion](https://doi.org/10.1016/j.ffa.2014.08.002)

The trace difference illustrates why a nonzero contrast and a divisor count must be recorded separately. If \(p<q<2p-1\), neither prime divides the other prime's square minus one. Hence \(N\) is coprime to both \(p^2-1\) and \(q^2-1\), and \(D_N\) is a permutation at each prime. For every eligible pair, \((x-y)(D_N(x)-D_N(y))\) is a unit. This includes both examples in the table, despite their nonzero trace contrasts. The permutation property also follows directly by parametrizing \(2x-1=(z+z^{-1})/2\) over the quadratic extension and raising \(z\) to the \(N\)-th power.

The additive defect does produce **actual proper divisors**. At 14,039 it did so for 5,250 of the 112,436 eligible same-sector pairs, compared with 14,500 of all 473,074 eligible pairs. At 67,591 the counts are 21,514 of 2,696,788 and 85,708 of 11,042,114. These are conditional frequencies; each arm also pays its eligibility cost.

## Direct divisor test for the additive defect

Homogeneity gives a way to remove both the label sampler and the second address from this particular gcd test. In a reference pair \(z=Y/X=u^2\). The factor test is exactly

\[
 \gcd\big((1+z)^N-1-z^N,\,N\big),
\]

because the discarded multiplier \(X^N\) is a unit. Screening the address pair can change the distribution of \(z\), so the following formula is for a fresh uniform **unit** \(u\) and \(z=u^2\). It does not transfer a conditional frequency from the table.

At \(\ell\mid N\) let \(r=N/\ell\) and let \(d_\ell\) be the fraction of nonzero squares \(z\bmod\ell\) satisfying \((1+z)^r=1+z^r\). The local Frobenius identity and CRT give the exact probability of a proper divisor per trial as

\[
 d_p(1-d_q)+d_q(1-d_p).
\]

Drawing a unit can itself reveal a divisor. The gcd and modular powers take polynomial bit time. For an example of a rigorously favorable input class, suppose \(p<q\) and \(q-1=k(p-1)\) with integer \(k\ge2\). Then \(d_p=1\). For \(k\ge3\) the polynomial \((1+z)^p-1-z^p\bmod q\) is nonzero of degree \(p-1\), so \(d_q\le 2/k\le2/3\). For \(k=2\), \(p=(q+1)/2\), and on nonzero squares the equation just tests whether \(1+z\) is zero or a square. Its acceptance is exactly \(1/2\): over these \(z\) the sum of \(\chi_q(1+z)\) is \((-1-1)/2=-1\), and there is one zero since \(q\equiv1\bmod4\). Thus the test returns \(p\) with probability at least \(1/3\) throughout this class. Ordinary exponentiation already handles it, since \(p-1\mid N-1\) and \(\gcd(N-1,q-1)=p-1\). No labels are needed for that earlier method either.

For perspective, when \(q=p+h\) with \(2\le h<p-1\), the two local fractions are at most \(2h/(p-1)\) and \(2(2h-1)/(q-1)\). At \(p\) reduce the exponent to \(1+h\) and use the degree-\(h\) bound. At \(q\), away from \(z=-1\), reduce to \(1-h\) and clear the powers of \(z(z+1)\). The resulting polynomial has degree \(2(h-1)\) with nonzero leading coefficient. The additional root \(-1\) costs at most one. These estimates explain why a few percent on a small pair of close primes need not persist as the primes grow. Close primes also admit independent factoring methods.

Exhaustion is used only to check the finite examples. There is no lower bound here of inverse quarter size for the displayed divisor probability on the remaining inputs, or for a different genuinely joint address test.
