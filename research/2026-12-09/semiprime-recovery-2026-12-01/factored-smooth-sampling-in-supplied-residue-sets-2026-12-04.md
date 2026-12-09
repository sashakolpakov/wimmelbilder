# Exact factored smooth sampling in supplied residue sets

One can sample a factored smooth integer in a prescribed unit residue class in polynomial expected bit work under the size guards below. The output is uniform over an explicit subset defined by the existence of a short prime or semiprime divisor. Its cardinality is at least the ambient smooth count divided by the modulus and a polynomial in the input bit length. The method avoids rejection with probability of order the reciprocal modulus.

## Inputs and output law

Let \(X,B,q\) be integers with \(q\ge2\), let \(k=\operatorname{bitlength}(X)\), and let \(h=\operatorname{bitlength}(k)\). Use the absolute constant \(c\ge32\) in the [blind progression sampler](../wimmelbilder/notes/two-prime-target-record-source.md#2-a-blind-one-or-two-prime-sampler). Put \(U=q^c\) and \(Y=U^2\). Assume
\[
k^4\le B,\qquad B^h\le X,\qquad Y\le B,
\]
and that every prime divisor of \(q\) exceeds \(k^{10}\). The algorithm needs only gcds with \(q\). The last condition is a hypothesis for its time bound, without a supplied factorization of the modulus.

Let \(\mathcal A\ne\varnothing\) be a supplied set of unit residue classes modulo \(q\), with an acquired exact uniform sampler of polynomial expected bit cost. A single given unit class is the special case \(|\mathcal A|=1\). Let \(\mathcal U\) consist of the \(B\)-smooth integers \(s\in(X,2X]\) with \((s,q)=1\). Call a positive integer \(w\) eligible if \(Y/2<w\le Y\) and either \(w\) is prime or \(w=uv\) for primes \(u,v\) with \(U/2<u\le U\). Repeated primes are allowed. Define
\[
 \mathcal T_{\mathcal A}=\{sw:s\in\mathcal U,\ w\text{ eligible},\ sw\bmod q\in\mathcal A\}.
\]
The claimed law is exactly uniform on the distinct integers in \(\mathcal T_{\mathcal A}\), with their full prime factorizations. They are \(B\)-smooth and lie in \((XY/2,2XY]\). The factored cofactor acquisition uses the [exact tilted shell sampler](../wimmelbilder/notes/tilted-smooth-shell-source.md), under its stated guards.

## Sampling a coprime smooth cofactor

Run the smooth shell sampler and reject outputs with \((s,q)>1\). To bound the additional rejection, use the raw law of the existing sampler. For each of its tilts \(\alpha\in[1/2,1]\), a prime \(p\le B\) divides the untruncated product with probability \(p^{-\alpha}\). Any early abort or subsequent thinning can only decrease the probability of both accepting and being divisible by \(p\). The original full trial accepts with probability at least \(c_1 k^{-3}\) for all sufficiently large \(k\), with an absolute \(c_1>0\). Since \(q\le X\) and its prime divisors exceed \(k^{10}\),
\[
 \Pr\bigl((s,q)>1\mid\text{raw shell trial accepts}\bigr)
 \le \frac{k^3}{c_1}\sum_{p\mid q}p^{-1/2}=O(k^{-1}).
\]
The sum is a proof bound and is not computed. Coprime cofactor draws therefore have polynomial expected cost and are uniform on \(\mathcal U\). For the bounded exceptional bit lengths, there is always a power of two in \((X,2X]\), and \(q\) is odd under the guard, so the additional rejection still has finite mean. This absorbs those sizes into the same asymptotic cost bound.

## Equalizing one raw progression trial

In each outer trial sample \(a\) uniformly from \(\mathcal A\) and \(s\) uniformly from \(\mathcal U\), independently. Set \(r=as^{-1}\bmod q\). Run **one raw trial** of the blind one-or-two-prime sampler for \(r\), with parameters \(U,Y\). A failure restarts the entire outer trial. A successful trial returns an eligible \(w\equiv r\pmod q\) with its factors. Conversely every eligible \(w\) in this unit class has positive raw probability. The old prime estimate bounds the raw success probability below by \(1/(64(\log U)^2)\), uniformly in \(r\). [Analytic input to that sampler](https://doi.org/10.1007/s00209-023-03414-3)

Here is the exact probability calculation for a raw value \(w\). For a prime \(w\), it is one half divided by the number of integers in the first branch's progression. For a semiprime \(w\), sum the contributions of its distinct prime divisors \(u\in(U/2,U]\). Each contribution is one half divided by the number of integers in \((U/2,U]\) and by the number in the second progression in \((Y/(2u),Y/u]\). With \(v=w/u\), that progression has residue \(ru^{-1}\bmod q\), so every eligible representation is counted. A square has just one first prime choice. Integer division computes the counts without enumerating the intervals. The arithmetic of these atoms also appears in the [prior AP law](quarter-anchor-admission-screens-2026-12-04/final-ap-law.md).

An interval \((x/2,x]\) in one residue class has between \(x/(4q)\) and \(x/q\) eligible integers when \(x\ge4q\). The initial unrestricted interval contains between \(U/2\) and \(U\) integers. Since \(U\le Y/u<2U\), each semiprime contribution is between \(q/(4Y)\) and \(4q/Y\). The one-prime contribution is between \(q/(2Y)\) and \(2q/Y\). Thus the exact raw probability \(p_r(w)\) lies in \([q/(4Y),8q/Y]\) on its support. Accept the raw value with probability \(q/(4Yp_r(w))\). This gives every eligible \(w\) in its class exactly the same raw mass \(q/(4Y)\). The thinning retains at least \(1/32\) of the raw success probability. All the probabilities are rational and can be sampled exactly with fair bits in polynomial expected bit cost.

## Removing multiplicity after multiplication

Form \(t=sw\) and merge the two prime lists. Let \(d(t)\) be the number of eligible divisors \(w'\) of \(t\) such that \(t/w'\in\mathcal U\). The residue class used by every such representation is the unique residue of \(t\) modulo \(q\). Given the factors of \(t\), enumerate its one-prime and two-prime divisors, allowing a repeated factor only when the exponents permit it. This gives \(d(t)\) in polynomial work. In particular, \(1\le d(t)\le O(k^2)\), since \(Y\le B\le X\).

Before the last thinning, each accepted triple \((a,s,w)\) has raw mass \(q/(4Y|\mathcal A||\mathcal U|)\). The raw mass of \(t\) is this quantity times \(d(t)\). Retain \(t\) with probability \(1/d(t)\) to get the same raw mass for every integer in \(\mathcal T_{\mathcal A}\). Restarts yield the claimed uniform law. Running the progression sampler to completion inside a selected class would introduce a class-dependent normalization. The single raw trial and outer retry are what make the joint uniform law hold.

The last thinning loses at most a polynomial factor in \(k\). Combining the cofactor, AP, and thinning invoices gives polynomial expected bit work for a full output. This counts discarded trials, and allows the time of a trial to be correlated with its success. Neither \(d(t)\) nor the AP atom calculation requires a wide enumeration or a prime count.

## Count and scope

For a fixed unit residue \(a\) and each \(s\in\mathcal U\), the AP trial has at least \(\gg Y/(q(\log U)^2)\) distinct successful values. This follows by dividing its total success probability by the upper atom bound. A product has at most \(O(k^2)\) representations. Thus
\[
 |\mathcal T_{\{a\}}|\gg \frac{Y|\mathcal U|}{q(\log U)^2 k^2}.
\]
The existing shell saddle-point estimate gives \(|\mathcal U|\gg X^{\alpha_*} Z_B(\alpha_*)/k\) for large \(k\), with \(Z_B\) the smooth Euler product and \(\alpha_*\in(1/2,1)\) its saddle at \(X\). Indeed its shell main term has variance scale \(O(k)\), and the coprime rejection loses \(O(k^{-1})\). Rankin gives \(\Psi(2XY,B)\le (2XY)^{\alpha_*}Z_B(\alpha_*)\le 2Y X^{\alpha_*}Z_B(\alpha_*)\). Since \(\log U=O(k)\), for every unit residue
\[
 |\mathcal T_{\{a\}}|\gg \frac{\Psi(2XY,B)}{q k^5}.
\]
The saddle-point bounds here are the ones used in the shell proof. [Hildebrand–Tenenbaum, Theorems 1 and 3](https://tenenb.perso.math.cnrs.fr/PPP/Psi%2B.pdf)

This counts and samples an explicit product-supported subset, whose definition is the same in every unit class. It does not identify that subset with all smooth integers in the class, nor give its conditional law under other restrictions imposed on the cofactor. The crucial guard is \(q^{2c}\le B\). The [retained rational mask](../wimmelbilder/notes/smooth-value-modular-window.md) has modulus \(Q\ell>B\) at its smoothness cutoff and also imposes a rough-denominator restriction. That mask is outside this theorem. Applying the sampler to a factoring exponent would require an arithmetic source satisfying its guards and a proof of the necessary joint law. The all-input \(L_N[1/4]\) goal remains open.
