# Truncating principal quadratic unit counts

The squarefull correction in the exact principal-count recurrence can be omitted on squarefree inputs. Omitting it on repeated-prime inputs can change the count by order \(N^{1/3}\) and can change its parity. Replacing the quadratic character by a bounded low-frequency Fourier surrogate can change the count by order \(\sqrt N\) even if the rest of the recurrence is evaluated exactly. These statements concern the specified truncations. [Exact recurrence](quadratic-unit-counts-from-batched-character-prefixes.md) · [Precision required by the Walsh receiver](precision-and-walsh-receivers-for-quadratic-unit-counts.md)

Let \(N\) be odd, \(a\) a unit modulo \(N\), and \(\chi(d)=(a/d)\) on odd integers, extended by zero on even integers. Use odd Dirichlet convolution. Recall \(K_a=\operatorname{id}*\lambda\), \(\eta=\mathbf1*\chi\), and \(\lambda*\eta=\delta\), where \(\delta\) is supported on squarefull integers and \(\delta(p^2)=-\chi(p)\). Put \(B_a=\varphi*(\mu\chi)\). Complete multiplicativity of \(\chi\) gives \(\chi^{-1}=\mu\chi\) for Dirichlet inversion, and hence
\[
                         K_a=B_a*\delta.                       \tag{1}
\]

## Omitting the squarefull correction

If \(N\) is squarefree, only \(\delta(1)=1\) contributes to (1), so \(K_a(N)=B_a(N)\) exactly. This applies when omitting the squarefull correction within the compatible summatory recurrence and then differencing. Individual summatory states for \(N\) and \(N-1\) can change.

For arbitrary odd \(N\), the normalized local factors of \(B_a\) and \(K_a\) are in \([0,1]\). At \(p^e\Vert N\), they agree for \(e=1\). For \(e\ge2\),
\[
B_a(p^e)=p^{e-2}(p-1)(p-\chi(p)),\qquad
B_a(p^e)-K_a(p^e)=\chi(p)p^{e-2}.
\]
Telescoping the normalized products gives the sufficient absolute bound
\[
                |B_a(N)-K_a(N)|\le N\sum_{p^2\mid N}p^{-2}.     \tag{2}
\]
Only the repeated primes enter this bound. It permits dropping the correction at the desired precision whenever that sum is sufficiently small, provided \(B_a(N)\) is acquired.

Now put \(N=p^2q\) with distinct comparable odd primes and truncate \(\delta\) to \(1\le d\le Y<p^2\). The only squarefull divisors are \(1,p^2\). Even if the truncated recurrence is evaluated exactly, the difference of the true and truncated counts is
\[
                   -\chi(p)(q-1-\chi(q)).                       \tag{3}
\]
This is odd and has magnitude \(\asymp N^{1/3}\) for every unit parameter. In particular a cutoff \(Y=\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), does not give the Walsh accuracy \(N^{1/4}\exp(O(Q_N))\) on this family, or even the residue modulo two. Other corrections for repeated primes are outside this calculation.

## Propagating a low-band character surrogate

Let \(\widetilde\chi\) be a surrogate sequence on odd integers with \(\widetilde\chi(1)=1\). Compute the recurrence using the prefixes of \(\widetilde\eta=\mathbf1*\widetilde\chi\), keeping the original squarefull correction \(\delta\). The resulting count is \((\varphi*\delta*\widetilde\chi^{-1})(N)\). On a distinct-prime semiprime, \(\delta\) contributes only at one, and inversion at \(p,q,pq\) gives
\[
\begin{split}
 \widetilde K_a(pq)={}&\varphi(pq)-(q-1)\widetilde\chi(p)-(p-1)\widetilde\chi(q)\\
                    &\quad+2\widetilde\chi(p)\widetilde\chi(q)-\widetilde\chi(pq).
\end{split}                                                     \tag{4}
\]
This already incorporates the differencing of the two summatory values, including their correlated errors.

Use the complete Fourier coefficients of \(\chi\) at period \(f=4a\) in any set of at most \(J\) modes, with each retained coefficient multiplied by a number of modulus at most one. Outside an exact repair for integers \(n\le Y\), use this Fourier polynomial as \(\widetilde\chi(n)\). This covers the low-band part of the smoothing procedure when used alone, with its exact interval boundary corrections omitted. The calculation even allows resetting \(\widetilde\chi(N)\) to the public Jacobi value.

Suppose \(a\ge N/256\) is squarefree. Write \(a=2^\epsilon v\) with \(\epsilon\le1\). By reciprocity the odd part of the character is the product of primitive Legendre symbols modulo the primes dividing \(v\). Its complete transform has amplitude at most \(\sqrt v\) by CRT and the quadratic Gauss identity. The two-part modulus of \(f\) is at most eight, so the unnormalized full Fourier coefficients satisfy \(|\widehat\chi(m)|\le8\sqrt v\). Consequently the Fourier polynomial is uniformly \(O(J/\sqrt N)\). For balanced semiprimes with \(Y,J=\exp(O(Q_N))\), the values at \(p,q\) are of this size. Formula (4) gives
\[
                         \widetilde K_a(N)=\varphi(N)+O(J+1).    \tag{5}
\]
The estimate holds even if every subsequent operation is exact. The four actual differences from \(\varphi(N)\) are
\[
               -(p+q)+3,\qquad p-q-1,\qquad q-p-1,\qquad p+q-1.
\tag{6}
\]
When the local signs agree the difference is \(\Omega(\sqrt N)\). If the prime ratio is bounded above and stays away from one, then all four differences have that magnitude. In either case (5) gives an error larger than the Walsh tolerance.

Rounding the real parts of the Fourier values to integers before substitution also gives a scoped residue failure. At \(p,q,N\) the uncorrected values round to zero, so the resulting count is \(\varphi(N)\) and fails modulo two. If \(\chi(N)\) is supplied exactly, the rounded surrogate gives \(\varphi(N)-\chi(N)\), which still differs from \(K_a(N)\bmod4\) when \(N\equiv1\bmod4\). In that case the sum of the two true linear terms is zero modulo four, while changing \(\chi(p)\chi(q)\) to \(-\chi(N)\) changes the residue by two.

These large squarefree parameters occur with a fixed positive probability in the actual unit distribution. The number of nonsquarefree integers below \(N\) is at most \(N\sum_p p^{-2}\), and
\[
 \sum_p p^{-2}\le \tfrac14+\sum_{n\ge3,\,n\ {\rm odd}}n^{-2}
               =\tfrac14+\pi^2/8-1<0.49.
\]
Fewer than \(N/256\) integers are below the other cutoff. Balanced semiprimes have \(\varphi(N)=N-O(\sqrt N)\) units, and half of their units have agreeing local signs. Subtracting the two exceptional sets therefore leaves a fixed positive proportion of those units satisfying the lower bound from (5) and (6). For a prime ratio bounded away from one, both agreeing and disagreeing signs work, leaving more than half of all unit parameters for sufficiently large \(N\). These statements concern the count error on the specified surrogate, including input-dependent choices of its retained modes. They do not bound the success of other receivers on those numerical outputs.

The arithmetic mean of the true count over uniform unit parameters is exactly \(\varphi(N)\) for any odd \(N\), since each independent local sign gives mean normalized factor \(1-1/p\). Thus the appearance of \(\varphi(N)\) in (5) represents the loss of the parameter-dependent linear terms. Exact or independently controlled interval boundary corrections fall outside the low-band surrogate, as does any method supplying prefix errors that do not come from substitution of one such sequence. Equations (2) and (4) give specific approximation reductions, with no claim of a quarter-cost way to compute the still-missing linear data.

Fixed checks compared 24 exact squarefull omissions with direct gcd counts, 24 exact surrogate recurrences with (4), and 12 exact rounded-output differences modulo four. On 18 low-band examples, numerical calculations also checked the retained Fourier amplitude and rounded values. The latter computations are diagnostics; the bounds above use the exact Gauss identities and integer counts.
