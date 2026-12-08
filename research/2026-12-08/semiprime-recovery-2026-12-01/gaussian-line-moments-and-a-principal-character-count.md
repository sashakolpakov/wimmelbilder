# Gaussian line moments and a principal-character count

The number of ordinary addresses at which \(x^2+1\) is a unit, reduced modulo sixteen, determines the parity of the distinct primes \(5\pmod8\) dividing an odd integer. This gives another exact count receiver. Its pointwise test is cheap; its aggregate is not yet acquired at the required cost. The full Gaussian quartic symbol on the same line has an exact distribution, which separates that count from its nontrivial character moments. [Full Gaussian symbols](full-gaussian-quartic-symbols-on-rational-moduli.md) · [Squarefree determinant digit](orbit-parity-of-the-binary-norm-count.md)

Let \(N>1\) be odd and put
\[
 s(N)=\#\{p\mid N:p\equiv5\pmod8\}\pmod2,\qquad
 K_N=\#\{x\bmod N:\gcd(x^2+1,N)=1\}.
\]
Write \([\alpha/N]_4\) for the full Gaussian quartic Jacobi symbol, with value zero when \(\alpha\) is not a unit modulo the Gaussian ideal \((N)\). Define \(f_N(x)=[x+i/N]_4\). Thus \(K_N\) is precisely the number of nonzero values of \(f_N\). It is also \(\sum_{x\bmod N}( (x^2+1)/N)^2\), using the ordinary Jacobi symbol.

## A four-bit receiver without a supplied factor-count parity

For an odd prime \(p\), let \(r_p=1+(-1/p)\), the number of roots of \(x^2+1\) modulo \(p\). If \(p^e\parallel N\), the excluded addresses modulo \(p^e\) are the \(r_p p^{e-1}\) residues reducing to those roots. The Chinese remainder theorem gives
\[
 K_N=\prod_{p^e\parallel N}p^{e-1}(p-r_p),\qquad
 \frac{K_N}{N}=\prod_{p\mid N,\ p\equiv1\pmod4}(1-2/p).       \tag{1}
\]
The quotient is a dyadic unit and \(K_N\) is odd. Each factor on the right is \(-1\pmod{16}\) when \(p\equiv1\pmod8\), and \(7=-9\pmod{16}\) when \(p\equiv5\pmod8\). Consequently, if \(r_+\) counts the distinct primes one modulo four,
\[
 v:=K_N N^{-1}\equiv(-1)^{r_+}9^{s(N)}\pmod{16}.
\]
There is no need to supply \(r_+\) or a Möbius value. Choose \(\varepsilon(v)=1\) for \(v\equiv1\pmod4\) and \(-1\) for \(v\equiv3\pmod4\). Then
\[
             \varepsilon(v)v\equiv1+8s(N)\pmod{16}.             \tag{2}
\]
In particular, \(s(N)=1\) exactly when \(v\) is seven or nine modulo sixteen. This receiver holds with arbitrary prime multiplicities. Its identification with the previously studied determinant digit remains a squarefree statement.

For distinct-prime semiprimes \(N\equiv5\pmod8\), the two prime-class pairs are \(\{1,5\}\) and \(\{3,7\}\). The former gives \(K_N=(p-2)(q-2)\), and the latter gives \(K_N=N\). On this promise,
\[
       N-K_N\equiv8s(N)\pmod{16}.                              \tag{3}
\]
Indeed the split pair has \(p+q\equiv6\pmod8\), so \(N-K_N=2(p+q)-4\equiv8\pmod{16}\). Exact knowledge of \(K_N<N\) additionally recovers that factor sum.

## Exact local moments

At a split prime, choose one of the two Gaussian primes above \(p\), and use its embedding of \(i\) in \(\mathbb F_p\). Conjugation of the other local symbol gives
\[
 [x+i/p]_4=\left[\frac{x+i}{x-i}\biggm/\pi\right]_4
\]
away from the two roots. The Cayley map on those \(p-2\) addresses is a bijection to \(\mathbb F_p^\times\setminus\{1\}\). The character on this cyclic group has order four. Each of its three nontrivial powers therefore sums to minus one over the displayed image.

At an inert prime, conjugation is the \(p\)-power Frobenius, so
\[
 [x+i/p]_4=\left(\frac{x-i}{x+i}\right)^{(p+1)/4}.
\]
The Cayley map now bijects the \(p\) rational addresses with the norm-one subgroup of \(\mathbb F_{p^2}^\times\), with its identity removed. Its order is \(p+1\), and the displayed character again has order four. There are no zero addresses. This proves the same three sums, without choosing a square root of minus one modulo the input.

More generally define \(M_0=K_N\), and \(M_j=\sum_{x\bmod N}f_N(x)^j\) for \(j=1,2,3\). On a prime-power component the denominator multiplicity raises the local phase to its \(e\)-th power, and each address modulo \(p\) has \(p^{e-1}\) lifts. Thus, including \(j=0\) as the nonzero-support moment,
\[
 M_j=\prod_{p^e\parallel N}p^{e-1}
 \begin{cases}
 p-r_p,&4\mid je,\\
 -1,&4\nmid je.
 \end{cases}                                                  \tag{4}
\]
The product follows from CRT and multiplication of the local Gaussian symbols. Fourier inversion on the four phases gives the number of addresses of phase \(i^k\):
\[
                 C_k=\frac14\sum_{j=0}^3i^{-kj}M_j.            \tag{5}
\]
Zero has \(N-K_N\) addresses. In the squarefree case \(M_1=M_2=M_3=\mu(N)\), so
\[
 C_0=(K_N+3\mu(N))/4,\qquad
 C_1=C_2=C_3=(K_N-\mu(N))/4.                                   \tag{6}
\]
The informative unit count is distinct from these three moment sums.

## Nondegenerate affine Gaussian lines

Let \(u,v\in\mathbb Z[i]\), with \(\operatorname{Nm}(u)\) and \(\operatorname{Im}(\bar u v)\) both units modulo \(N\). Write \(a+bi=\bar u v/\operatorname{Nm}(u)\) modulo \(N\); then \(b\) is a rational unit. The identity
\[
 ux+v=ub\bigl((x+a)/b+i\bigr)
\]
shows that a uniform rational \(x\bmod N\) gives the same distribution as \(f_N\), multiplied by the known phase \([u/N]_4\). Here \([b/N]_4=1\) for every rational unit, and \(x\mapsto(x+a)/b\) is a bijection. The phase, the gcd conditions and the affine coordinates have polynomial written-bit cost by Gaussian reciprocity and ordinary modular arithmetic.

Consequently, even if such line parameters are selected from past observations, fresh uniform addresses give the same conditional law for the normalized phase. This statement concerns the phase projection. The joint record containing the actual address and line parameters is additional data and is not replaced by this marginal law.

## A public comparison law on the semiprime branch

For \(N=pq\equiv5\pmod8\), define a public phase law \(Q_N\) by probabilities \((N+3)/(4N)\) at one and \((N-1)/(4N)\) at each other fourth root of unity, and zero probability at zero. These are integer counts out of \(N\), so this law can be sampled by one uniform integer draw and public threshold comparisons. Put \(\delta=1-K_N/N\). Equations (5) and (6) give exactly
\[
 \|\mathcal L(f_N(x))-Q_N\|_{\rm TV}=\delta.                    \tag{7}
\]
The zero mass is \(\delta\); each of the four nonzero phases has \(\delta/4\) less mass than under \(Q_N\). For the two inert primes, \(\delta=0\). For two split primes, \(\delta=2/p+2/q-4/N\). If \(Y\le p<q\le2Y\), it is at most \(4/Y\). The product laws of \(t\) fresh normalized phase samples differ from the public comparison law by at most \(t\delta\), by coupling one draw at a time. This bounds that statistical departure, not the power of computation using the complete integer input and address records.

If only nonzero phases are retained, their conditional law has distance
\[
 \left\|\mathcal L(f_N(x)\mid f_N(x)\ne0)-Q_N\right\|_{\rm TV}
       =\frac{3(N-K_N)}{4NK_N}=\frac{3\delta}{4K_N}.             \tag{8}
\]
For balanced split primes and \(Y>2\), this is at most \(3/[Y(Y-2)^2]\). The number of rejected draws and their addresses retain the zero-event information; (8) does not discard their cost or bound an algorithm that observes them.

## Acquisition cost

At one address the unit test is a gcd of \(x^2+1\) with \(N\), of polynomial bit cost in \(\log N\). Directly accumulating \(K_N\pmod{16}\) visits \(N\) addresses and costs \(O(N\operatorname{poly}(\log N))\) bit operations. A proper gcd encountered along the way can of course be returned. Neither the count receiver nor the exact phase law supplies a faster complete aggregate.

On the distinct-prime semiprime branch \(N\equiv5\pmod8\), the [Gaussian interval-product test](gaussian-interval-products-and-local-zero-removal.md#interval-products-and-the-cost-of-a-root-hit) already evaluates \(s(N)\), and hence \(K_N\bmod16\) by (3), in \(\widetilde O(N^{1/4}\operatorname{poly}(\log N))\) bit work. This is a paid evaluation on that promise. Its cost still exceeds \(L_N[1/4,O(1)]\).

There is a finite algebraic truncation of (1): expand it over squarefree divisors composed of split primes, with term \((-2)^{\omega(d)}/d\). Modulo sixteen only \(\omega(d)\le3\) survives. This prices the truncation depth, but evaluating those terms still requires the relevant prime products or an independently acquired equivalent sum. The full all-input classical expected \(L_N[1/4,O(1)]\) goal remains open.

A fixed exact fixture evaluated the local Euler definition of the quartic symbol on 22 odd moduli, including prime powers through exponent four. All moment sums, phase histograms and normalized count receivers agreed. It also checked 27 affine lines at 2,241 individual addresses and four exact pairs of total-variation distances. The fixture uses supplied toy prime decompositions only for its reference evaluation; the local-moment proof and the stated acquisition invoice do not assume those factors are available on a general input.
