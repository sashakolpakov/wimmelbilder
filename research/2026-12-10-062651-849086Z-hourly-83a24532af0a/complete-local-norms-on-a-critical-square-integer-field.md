# Complete local norm tests on one integer polynomial with a square critical value

An exact sampler can impose the full polynomial norm identity at many odd primes on one integer polynomial \(F\), retain its positive integral critical square root, and return all its coefficients and local witnesses. It preserves every rational split in the support of its input field law. A second pack of primes gives a frequency bound for that same integer output. At the native radix, even after the first pack has been imposed, the probability of a rational split is at most \(\exp[-\Omega((\log n)/(k\log\log n))]\). Both packs fit within the height allowance for the original critical-square sampler. The uniform-pair construction here builds on independent derivations of the critical-value coordinates, local factor counts and obstruction estimates with ROOT and the divisor-coverage reviewer. [Critical-square coordinates](sampling-an-integral-square-at-the-critical-value-of-a-quadratic-norm.md) · [Local multiplicity count](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#complete-local-identities-in-expected-polynomial-work) · [Finite-pool obstruction](simple-nonsquare-roots-in-finite-prime-pools.md)

## The integer law and its size guards

Use the consecutive-evaluation construction for an odd nonsquare composite \(n\). Let \(d=2k\ge4\), \(s\) be a positive even integer, \(b=s(s+1)\), \(C=2s+1\), \(c=C^2=4b+1\), and \(P(X)=X^2-CX\). The values for the field are \(y_0=-b=P(s)=P(s+1)\) and \(y_*=-c/4=y_0-1/4\). Use the prescribed irreducible binary polynomial \(f_h\) of degree \(d\), the public monic \(F_0\) with \(F_0\bmod2=f_h\), \(F_0(y_0)=n\) and height \(A_0\le4b+3\), and any permitted height \(B\). The integer law is uniform on monic \(F\) of degree \(d\) satisfying
\[
 \|F\|_\infty\le B,\qquad F\bmod2=f_h,\qquad F(y_0)=n,\qquad 4^d F(y_*)=t^2,\quad t\in\mathbb Z_{>0}.
\]
Optionally keep the clean reduction condition of the original-input construction at a specified prime \(\ell\). Write \(q_0=\ell\) in this case and \(q_0=1\) otherwise. The clean condition gives a proper divisor of \(n\) from every rational split in its support. [Original-input condition and factor readout](removing-trivial-factors-from-consecutive-evaluation-norms.md#reading-the-integer-factor-and-preserving-every-planted-split)

Let \(\mathcal P\) be a written list of distinct odd primes prime to \(nq_0\). Require at each \(p\in\mathcal P\) that \(F(P(X))\bmod p\) be \(G_p(X)G_p(C-X)\) for some monic \(G_p\) of degree \(d\). For the sampler put \(Q=q_0\prod_{p\in\mathcal P}p\). For the frequency bound below include the second pack in \(Q\) as well. With \(R=d-2\), use the public bounds
\[
 U=\left\lfloor\frac{B+A_0}{2(b-1)}\right\rfloor,\quad
 V=\left\lfloor\frac{B-A_0}{2(b+1)}\right\rfloor,\quad
 b\ge100d,\quad U\ge100d\max(c^2,Qc),\quad \sqrt{Uc^R}\ge16Q.                 \tag{1}
\]
Expected bit work is polynomial in \(d\) and the total written input length. The expected number of local trials per integer proposal is the sum of the per-prime expectations.

## The complete finite-field test

For an odd prime \(p\nmid n\), write \(J^\iota(X)=(-1)^{\deg J}J(C-X)\) for the monic reflection. Factor the monic polynomial \(F(P(X))\) over \(\mathbb F_p\). This polynomial is invariant under reflection. In a two-element orbit the multiplicities agree, and if the common multiplicity is \(e\), it can be divided between \(G_p\) and \(G_p^\iota\) in \(e+1\) ways. Every irreducible fixed by reflection must have even multiplicity, in which case exactly half belongs to \(G_p\). These conditions suffice by unique factorization. Every resulting \(G_p\) has degree \(d\), so \(G_p^\iota(X)=G_p(C-X)\). This test includes inseparable reductions and repeated factors. Independent uniform choices in the two-element orbits give a uniform monic local witness conditional on \(F\bmod p\). [Finite-field factorization algorithms, Shoup, Chapter 20](https://www.shoup.net/ntb/ntb-v2_0.pdf#page=584)

Draw \(t_p\) uniformly in \(\mathbb F_p\) and draw \(F_p\) uniformly among monic degree-\(d\) polynomials with \(F_p(y_0)=n,\ 4^dF_p(y_*)=t_p^2\). The two sites are distinct in every odd characteristic, so interpolation gives \(p^{d-2}\) fields per \(t_p\), or \(p^{d-1}\) equally likely pairs. Test the full norm identity. On failure redraw both entries at this prime. This samples the uniform eligible **pair**, including the one root class of a zero critical value and the two classes of a nonzero square.

To price this test, count the \((p-1)p^{d-2}\) monic \(G\) with \(G(s)G(s+1)=n\). Each gives a unique monic field \(F_p\) because the invariant ring of reflection is \(\mathbb F_p[(X-C/2)^2]=\mathbb F_p[P(X)]\). Its critical value gives at least one allowed root, \(2^dG(C/2)\). For this field the number \(W(F_p)\) of such \(G\) is the product of the \(e+1\) above. If the two multiplicities in \(G\) are \(a,b'\) then \(e+1=a+b'+1\le(a+1)(b'+1)\), so \(W(F_p)\le\tau(G)\), the number of monic divisors of \(G\).

Condition on the two nonzero named values of \(G\). A monic divisor \(D\) of degree \(j\le\lfloor d/2\rfloor\) containing \(X-s\) or \(X-(s+1)\) is impossible. For any other \(D\), the monic quotient \(G/D\) has two prescribed values and degree \(d-j\ge2\), hence \(\Pr(D\mid G)=p^{-j}\). The expected number of degree-\(j\) divisors is at most one. Pairing divisors with their complements yields \(\mathbb E\tau(G)\le2(1+\lfloor d/2\rfloor)\), also after averaging the two values. Weighting each \(G\) by \(1/W(F_p)\) counts each eligible field once. By Jensen's inequality, the pass probability for a uniform pair is at least
\[
 \frac{(p-1)p^{d-2}}{p^{d-1}}\mathbb E[1/W(F_p)]
 \ \ge\ \frac{1-1/p}{2(1+\lfloor d/2\rfloor)} .                               \tag{2}
\]
Thus each prime takes \(O(d)\) trials in expectation. This argument allows \(p\le d\) and \(p\mid C\). The norm identity of a planted field itself gives an admissible local witness at \(p\).

## One common integer lift

The critical-square parametrization writes every field uniquely as
\[
 F=F_0+2(Y-y_0)\{E_{\rm can}(t)+(c+4Y)Z\},\qquad \deg Z\le R-1 .
\]
Here \(t\) is its positive odd critical root. The canonical integral \(E_{\rm can}(t)\) is computed by Bézout on the extreme coefficients in \(4^R E(-c/4)\), followed by coefficient rounding in the kernel generated by \(c+4Y\). The corresponding outer and inner bounds are
\[
 T=\lceil4\sqrt{Uc^R}\rceil,\qquad U_Z=\left\lfloor\frac{U+c}{c-4}\right\rfloor,\qquad
 V_Z=\left\lfloor\frac{V-c}{c+4}\right\rfloor .
\]
Every height-eligible field has \(t\le T,\ \|Z\|_\infty\le U_Z\). Every odd \(1\le t\le\sqrt{Uc^R}\) together with \(\|Z\|_\infty\le V_Z\) satisfies the height bound. [Canonical solution and inner bounds](sampling-an-integral-square-at-the-critical-value-of-a-quadratic-norm.md#a-uniform-proposal-with-constant-acceptance)

Draw all accepted local pairs independently. At the optional clean prime draw the uniform eligible reduction and one of its two critical roots uniformly, as in the original sampler. Use CRT to choose \(t\) uniformly among positive ranks in its combined odd class modulo \(2Q\), through \(2Q\lceil T/(2Q)\rceil\). At every prime, polynomial division yields \(E_p=(F_p-F_0)/(2(Y-y_0))\). The critical evaluation implies \(E_p-E_{\rm can}(t)\) is divisible by \(c+4Y\), giving a unique residue vector \(Z_p\). Combine these vectors by CRT. For each coordinate draw its rank uniformly in its prescribed class in the interval starting at \(-U_Z\) of length \(Q\lceil(2U_Z+1)/Q\rceil\). Construct \(F\) and retain \(F,t\) and any requested witnesses when \(t\le T\) and the height bound holds. On failure redraw the entire proposal, including the local pairs.

The number of integer ranks per local choice is constant. A successful integer field determines a unique \(t\), reduction tuple, and coefficient vector. Consequently every eligible field receives equal mass once local witnesses are marginalized. Witnesses remain independent and uniform over their local possibilities conditional on the output \(F\). By (1), every root class hits the inner range with probability bounded below by an absolute constant. In each coordinate and each residue class the inner fraction is at least
\[
 \frac{\lfloor(2V_Z+1)/Q\rfloor}{\lceil(2U_Z+1)/Q\rceil}.
\]
Here \(V/U=1-O(1/d)\), \(V_Z/U_Z=1-O(1/d)\), and \(Q/U_Z=O(1/d)\). The guards in (1) keep the fraction bounded away from zero at small \(d\) as well. Its \(R\)-th power is bounded below by an absolute constant. Thus for **every** tuple of local pairs, the chance of surviving the integer height test belongs to \([a_0,1]\) for a single absolute \(a_0>0\). Consequently any event of the local tuple with independent proposal probability \(z\) has integer-law probability between \(a_0z\) and \(z/a_0\). In particular (2) prices each filter in a product lower bound for joint survival when the added primes are initially unrestricted.

## A second pack bounds the global split frequency

Use any further disjoint set \(\mathcal S\) of odd primes prime to \(nq_0\), with (1) for \(Q=q_0\prod_{p\in\mathcal P\cup\mathcal S}p\). At these new primes draw the unrestricted uniform pairs before the common lift. If their records are ignored the integer output is exactly the law filtered at \(\mathcal P\) alone, by the same unique representation and equal rank counts.

For a new prime \(p\) call \(y\) an obstruction if \(F_p\) has a simple root there and \(C^2+4y\) is a nonsquare. Such a root yields the self-reflected irreducible \(P(X)-y\) with multiplicity one in \(F_p(P(X))\). There are \(a=(p-1)/2\) candidate \(y\)'s, as \(C^2+4y\) ranges over the nonsquares. Neither prescribed site is a candidate, their discriminants being \(1,0\). Conditional on every \(t_p\), a named candidate is a simple root with probability \(1/p-1/p^2\), and two distinct candidates are both roots with probability \(1/p^2\). These follow by imposing divisibility by the named linear factors or their square, using interpolation at \(y_0,y_*\) on the monic quotient of degree at least \(d-2\ge2\). Bonferroni therefore gives
\[
 \Pr(\text{some obstruction}\mid t_p)
 \ \ge\ a(1/p-1/p^2)-\binom a2/p^2\ \ge\ 1/8 .
\]
Every rational split of \(F(P)\) is an integral monic norm identity by the irreducible binary reduction and the quadratic composition. It passes all full local tests and avoids every obstruction. Independence of the new primes in the proposal and the uniform lower bound \(a_0\) for the integer lift give
\[
 \Pr(\text{rational split under the law filtered at }\mathcal P)
 \ \le\ a_0^{-1}(7/8)^{|\mathcal S|}.                                       \tag{3}
\]
The same bound holds at each fixed eligible pair tuple in the first pack, including the clean prime if present. Adding any specified full norm tests preserves each already supported global split, since its own monic integer factors reduce at all the added primes.

For explicit native sizes set \(L=\lceil\log_2(2n)\rceil\), \(k\asymp(L/\log L)^{1/4}\), and take the least eligible even \(s\) with \(b^k\ge n\) as in the original-input construction. Then \(\log c\asymp L/k\). Let \(Y\asymp L^4\) be the clean-prime search scale, use \(q_0=1\) or \(\ell\le2Y\), and put \(j=\lfloor\log c/(4\log(2Y))\rfloor\). For all sufficiently large inputs choose \(j\) primes for each of two disjoint packs in \([Y,2Y]\), skipping primes dividing \(2nq_0\). The interval contains \(\gg Y/\log Y\) primes and \(O(L/\log Y)\) can divide \(n\). Enumeration takes polynomial bit work. The combined \(Q\le 2Y\sqrt c\le c\). Thus a height already satisfying the unfiltered critical guard \(U\ge100dc^2\) pays both packs, with \(\sqrt{Uc^R}\ge16Q\) automatically. Equation (3) gives \(\exp[-\Omega(L/(k\log L))]\) after \(j\) full tests have been imposed, and also with the first pack omitted. This is an upper bound under the stated sampler. The support guarantee for a particular planted split still uses the original clean-prime eligibility if that optional condition is present. [Native parameters and prime menu](removing-trivial-factors-from-consecutive-evaluation-norms.md#choice-of-the-integer-fiber)
