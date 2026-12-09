# Fejér labels from dyadic banks and divisor-window receivers

Reordering the carriers in the acquired [dyadic phase-bank sampler](sampling-a-dyadic-phase-bank-from-one-squared-replica-lag.md) gives a Fejér-distributed label of the same squared lag. Descending feedback and the nearest-label bound below preserve its actual warm-regime invoice. The later factor-window statements are conditional receivers at a useful cold power; that label source remains unacquired.

## An actual label from the warm bank

Let \(B=2^q<n\), let \(s\) be a supplied unit modulo \(n\), and put \(e(t)=e^{2\pi it}\). A supplied permutation of the bank's carriers \(s,2s,\ldots,2^{q-1}s\) is harmless. For a fixed complete path, attach its sign and rotation to the corresponding binary position in \(g_b(x)\). Its coefficients still have modulus one, and averaging over a public uniform latent residue still leaves only the \(B\) diagonal terms. The sampled-pair proposal, bounded Gauss observation and fresh-path rejection apply unchanged. Adaptive rotations are computed only along a generated path under the original public bit-work bound.

Specifically, start with \(a_0=0\). At step \(i=0,\ldots,q-1\), use carrier \(s2^{q-1-i}\), rotation and update
\[
 \phi_i=-a_i/2^{i+1},\qquad
 \epsilon_i=(1-b_i)/2,\qquad a_{i+1}=a_i+\epsilon_i2^i.          \tag{1}
\]
Return \(a=a_q\in\{0,\ldots,B-1\}\). Along a fixed path,
\(b_i e(\phi_i)=e(-a/2^{i+1})\), because later bits are multiples of \(2^{i+1}\). Thus \(g_a(x)=e(-ax/B)\), and for its latent residue \(A\) the exact conditional label law is
\[
 \Pr(a\mid A)=\frac1{B^2}
 \left|\sum_{x=0}^{B-1}e\bigl(x(sA/n-a/B)\bigr)\right|^2.      \tag{2}
\]
All rotations have \(O(q)\) bits. This gives one returned label, not an oracle for later queries at its latent value.

Write \(\alpha=[sA]_n/n\). For a closest circular label, take the circular difference \(|\delta|=|\alpha-a/B|\le1/(2B)\). Its probability satisfies
\[
 \frac{\sin^2(\pi B\delta)}{B^2\sin^2(\pi\delta)}\ge4/\pi^2,               \tag{3}
\]
using \(\sin(\pi B|\delta|)\ge2B|\delta|\) and \(\sin(\pi|\delta|)\le\pi|\delta|\); the value at zero is one. Either label may be chosen at a tie.

For the warm square \(A=W^2\bmod n\), \(W=2(J_1-J_2)\bmod n\), this is an exact sampler with the bank source's expected work
\[
 [1+\min(1,B\kappa)n^{1/4}]\operatorname{poly}(L,q,\log(2m),
                                             \text{bound bits}),         \tag{4}
\]
where its public \(\kappa\) bounds \(2Z_nC_m^{\omega(n)}/\sqrt n\). Its hypothesis \(p>2m\), small-component CRT reduction and remaining-modulus length conditions remain in force. In particular its polynomial trial rule gives an almost-quarter-length label at fixed \(m\). The marginal label is close to public uniform in that polynomial-work range. Correlation (3) with its latent square does not establish factor bias or supply a cold sampler.

## The existing divisor-window operation

Put \(\ell_n=\operatorname{bitlen}(n)\). On a band \(X=2^h\le d<2X\), every supplied block of \(2^{\lfloor h^2/\ell_n\rfloor}\) consecutive integers admits a complete divisor list in polynomial bit work. The cited lattice proof uses at most eight shorter intervals, extracts all integer roots of its vanishing polynomials, and verifies divisibility. Therefore a constant number of intervals of total length \(O(1+X/B)\) costs
\[
 O\!\left(1+\frac{X}{B\,2^{\lfloor h^2/\ell_n\rfloor}}\right)
       \operatorname{poly}(\ell_n)
 \le O(1+n^{1/4}/B)\operatorname{poly}(\ell_n).                 \tag{5}
\]
Indeed \(h-h^2/\ell_n\le\ell_n/4\), with constant allowances for integer parts. This invokes the established algorithm, not an experimental lattice computation. [Complete divisor lists on length bands](sharp-divisor-heat-sums-in-supplied-operand-residues.md#listing-the-marked-divisors-of-a-retained-product)

## A squared cold label when the heavy cofactor is small enough

Use the globally normalized common-unit-low law at a useful binary power \(m\) from [global heavy cofactors](heavy-cofactors-in-globally-normalized-same-low-replicas.md). Remove primes through \((2L)^{128}\), with \(L=\lceil\log_2(2n)\rceil\) at the current residual. Write \(D_*\) for its largest whole prime power and \(P=n/D_*\). At one entry of a public \(O(L)\) temperature menu, the event \(W=P\bmod n\) has probability at least \(\gamma=(2L)^{-90}\). Suppose in this section that \(P\le\sqrt n\), so its latent square is the ordinary integer \(P^2\).

For each dyadic band \(X\le P<2X\), choose
\[
                 s=\max\{1,\lfloor n/(16X^2)\rfloor\}.        \tag{6}
\]
It lies in \([1,n-1]\); a nonunit gcd with \(n\) is already a proper verified factor. Otherwise request (2) at this unit stride. If \(n/(16X^2)\ge2\), then \(sP^2/n<1/4\) throughout the band and \(s\ge n/(32X^2)\). If the quotient is below two, then \(s=1\), \(n<32X^2\), and \(P^2\le n\). In either case a nearest label implies
\[
               |sP^2/n-a/B-j|\le1/(2B)                       \tag{7}
\]
for \(j\) in the fixed list \(-1,0,1\). Intersect these inequalities with \(X\le P<2X\) and \(P\le\sqrt n\). They give at most three ordinary intervals. Since the derivative of \(sP^2/n\) is at least \(2sX/n\), their total length is \(O(X/B)\). Rational square-root comparisons and outward integer rounding construct them in polynomial bit work. Apply (5) and check every candidate divisor.

At a correct temperature and size band, success has probability at least \(4\gamma/\pi^2\). Polynomially many repetitions over the public menus give a verified split if those cold labels are actually supplied. Taking a power of two \(B\) within a constant factor of
\[
 n^{1/4}\exp(-C Q_n),\qquad
 Q_n=(\log n)^{1/4}(\log\log n)^{3/4},                         \tag{8}
\]
puts all window work in \(\exp(O(Q_n))\). Small inputs and \(q=0\) can be handled separately. A label law within total variation \(\gamma/10\) at the valid entry still gives constant-times-\(\gamma\) success.

This receiver includes balanced semiprimes. It is not an all-input claim about the square alone. For \(P>\sqrt n\), \(P^2\bmod n\) loses an integer sheet. On \(P\asymp X\), the elementary lifting procedure has \(O(1+X^2/n)\) possible sheets; at \(P=n/D_*\) this can be numerical in \(n/D_*^2\). The label and (3) do not price that inventory.

## An unsquared label gives an all-input conditional receiver

Instead suppose (2) is supplied with latent \(W\), rather than \(A=W^2\). This is a different operation; the acquired warm square-bank theorem does not supply it. On every band \(X\le P<2X\), take
\[
                         s=\lfloor n/(8X)\rfloor.             \tag{9}
\]
Skip bands with \(s<2\). The roughness above gives \(P\le n/(2L)^{128}\), so none of those bands contains the heavy cofactor. On every retained band \(2\le s<n\); again a nonunit gcd is a verified factor. Otherwise \(s\ge n/(16X)\) and
\(sP\in[n/16,n/4]\) when \(P\) is in that band. A nearest label therefore specifies \(P\) in a constant number of intervals of total length \(O(X/B)\), with no quadratic sheet. Their endpoints follow by rational division.

Equation (5) holds at every size, since \(\beta-\beta^2\le1/4\) for \(0\le\beta\le1\). An unsquared cold-label source at (8) with uniform \(\exp(O(Q_n))\) work consequently gives the all-input \(L_n[1/4,O(1)]\) receiver. The \(O(L)\) bands and temperature menu, \(\gamma^{-1}\) repetitions, integer arithmetic and verified recursive splits add only polynomial factors. Use primality and perfect-power tests at recursive nodes. All source instances use the current integer itself, without conductor inflation.

For both conditional receivers, the sampler must have a public uniform cap at **every** queried temperature, including unknown incorrect entries. Correctness is required at the useful entry; incorrect entries may return arbitrary labels and can only generate verified or rejected candidates. A uniform expected-time source can be capped by the same Markov/union-bound construction used in the [five-state scalar receiver](five-state-scalars-of-globally-normalized-replica-differences.md#a-uniformly-capped-scalar-source-would-suffice). Mere good work at the unrecognized useful temperature is insufficient.

Thus the permutation extension really supplies a Fejér label of one warm squared lag. A comparably priced cold squared label pays the window receiver when its visible cofactor is at most \(\sqrt n\); a cold unsquared label removes the sheet issue on all inputs. Neither missing cold law is supplied here.
