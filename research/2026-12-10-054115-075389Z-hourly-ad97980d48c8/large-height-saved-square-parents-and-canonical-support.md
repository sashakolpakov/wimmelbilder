# Large-height saved-square parents and their canonical support census

The saved-square parent and exact conditional selector below are acquired at quarter cost. Their specific bounded-CRT source has numerically small global-square support, proved here for the same algorithm. No useful all-input factor probability follows.

The dependencies are [exact norm squares](exact-norm-squares-in-replacement-fields.md), the [norm-preserving parity-pencil selector](complete-square-searches-on-norm-preserving-replacement-field-pencils.md), and the [finite conditional compiler](finite-support-conditioning-and-squareclass-tests-for-replacement-fields.md). Larger integer rows are permitted because these routines charge written bit lengths and do not factor their integer norms. No arithmetic experiments are used.

## 1. Canonical parent and an actual saved-root fiber

Let \(N>1\) be composite and \(L=\lceil\log_2N\rceil\). Handle even inputs, primality, perfect powers, and \(5\mid N\) by exact polynomial-bit routines; a nontrivial perfect power gives a proper divisor. A fixed bounded initial range can use trial division. Choose an odd prime \(p\ge5\) within a constant factor of \((\log N/\log\log N)^{1/4}\), set \(d=p+3\), and \(m=\lceil N^{1/d}\rceil\). Bertrand's interval and exact primality testing give this choice in polynomial written work. The initial range may be chosen so that \(m\ge4d\), \(N<m^d\), and the explicit \(c<N\) inequality below hold. Check these deterministic conditions rather than assuming them on small inputs.

Draw \(Y\) uniformly from \(\{1,\ldots,N-1\}\). A proper \(\gcd(Y,N)\) already factors. Otherwise retain the unit \(Y\) privately and use only \(y=Y^2\bmod N\) publicly. Conditional on this branch and \(y\), \(Y\) is uniform among all unit roots of \(y\), including for nonsquarefree \(N\).

Set \(q=5\). Choose the unique \(k\in\{41,\ldots,80\}\) such that
\[
 U=y-kN\equiv1\pmod {40}.
\]
One inverse modulo forty computes it. Then \(U<0\), \(40N<|U|<80N\), and \(\gcd(U,N)=1\). This range, not \(1,\ldots,40\), is essential for the bounded-multiplier census. Put \(b=1,\ A=m+U\).

Let \(c_0\) be the least integer at least \(\sqrt m\) with \(c_0\equiv1\bmod10\). If \(25\mid U-c_0^2\), set \(c=c_0+10\); otherwise set \(c=c_0\). Thus
\[
 \sqrt m\le c<\sqrt m+20,\qquad v_5(U-c^2)=1.                 \tag{1}
\]
The square changes by \(20c_0+100\not\equiv0\bmod25\). There are only two possible \(c\)'s for each \(N\). Test \(\gcd(c,N)\); a nonunit gcd is proper because \(c<N\). On the unit branch set
\[
 s=c^2,\quad a=m+c^2,\quad V=A-a=U-s.                       \tag{2}
\]
Then \(A<m<a,\ a\ge2m,\ a=O(m)\), \(s\) is odd, \(5\nmid sU\), \(v_5V=1\), and \(\gcd(sU,N)=1\). Also \(A\equiv a\bmod8\), \(8\mid V\), and \(b=1\) is \(1\bmod8\) and a square modulo five. All inherited-root, dyadic, primitive-row, and square-denominator parent guards of the exact-norm source hold. The genuine saved-square image is \(A-m=U\equiv Y^2\bmod N\). Its row height is \(O(N)\), with logarithm \(O(L)\).

## 2. Compatible unit cofactor and the FIRST public EMPTY test

Choose
\[
 5t\equiv N\pmod {|sU|},\qquad t\equiv1\bmod2,\qquad M_t=2s|U|.
                                                                  \tag{3}
\]
Here \(\gcd(M_t,5N)=1\). Let \(t_0\ge s\) be the least representative; add \(M_t\) once if \(5\mid t_0\), obtaining \(t_1<s+2M_t\) with \(5\nmid t_1\). Test \(\gcd(t_1,N)\). A proper gcd factors; gcd one needs no change. If it is \(N\), add the first \(jM_t,\ j\in\{1,2\}\), for which \(5\nmid t_1+jM_t\). At most one choice is zero modulo five, and both are units modulo odd \(N\). The resulting cofactor obeys
\[
 s\le t<s+4M_t,\qquad 5\nmid t,\qquad T=5t\text{ unit modulo }N.
                                                                  \tag{4}
\]
This is an explicit modification of the earlier canonical rule, preserving all its CRT/parity conditions and changing only a constant in its bound. It is not that former source conditioned on a hidden event.

Before ANY field coefficient construction, derivative test, or curve listing, repeatedly divide \(t\) by its gcd with \(|V|\) until the remainder is coprime to \(V\). If the remainder is not a perfect square, return FAIL. The exact-norm source proves this condition necessary for every global square of \((A-\alpha)/(a-\alpha)\) in the fixed-value family. Each division at least halves the integer, so this is polynomial-bit work without factoring \(t,V\).

The order is part of the algorithm: all later incidental derivative-factor discoveries occur only after this test passes. Without it, the census below would bound square-list incidence, but not unrelated incidental factor discoveries.

## 3. Paid conditional fields and readable squares

For every irreducible binary degree-\(d\) polynomial \(h\), the exact-norm construction gives
\[
 F_h(m)=N,\quad F_h(a)=T,\quad F_h(A)=TR_h^2,\quad
 R_h\in\mathbb Z\setminus\{0\},\quad F_h\bmod2=h.             \tag{5}
\]
Its product-CRT, half-modulus parity, simple-five-adic-root, and homogeneous lifting steps apply literally; the local target can use \(z=2\), since \(2^2\ne b=1\bmod5\). No factorization of \(t,U,V\) is used. A proper base derivative gcd gives a factor. A whole-\(N\) derivative gcd can be repaired by \(2q(X-m)(X-a)(X-A)\), whose derivative change at \(m\) is the unit \(2qsU\). It preserves (5) and all requisite local data. A common protected-value positive barrier can then be used.

The actual written bounds are
\[
 |A|,|U|,|V|=O(N),\quad t=O(mN),\quad
 \log t,\log|R_h|=O(L),\quad \log(1+\|F_h\|_\infty)=O(dL).   \tag{6}
\]
For example the norm-source root representative has modulus \(5|U(V/5)|=O(N^2)\). Evaluating a degree-\(d\) polynomial at \(A=O(N)\) explains the coefficient-length bound after its lift. These are bit lengths, not small numerical norms.

For a common written \(J_{\max}\ge1\) with \(\log(J_{\max}+1)\le L^C\), fixed \(C\), apply the norm-preserving selector to every \(h\) and all \(|J|\le J_{\max}\). Its positive bases and cleared polynomials have polynomial bit lengths. Its complete list and exact field-square tests cost
\[
 2^d\max(2,J_{\max})^{1/2^{d-1}}\exp(O(d))\operatorname{poly}(L)
                                  =L_N[1/4,O(1)].         \tag{7}
\]
The \(J_{\max}\) factor is eventually bounded. No integer-factor subroutine is applied to the larger norms.

Cubic perturbation changes \(F_{h,J}'(m)\). For every global-square candidate, a proper derivative gcd factors; gcd one gives a readable candidate; gcd \(N\) must be excluded. Moving to a neighboring parameter is invalid. Since \(T\) is a unit, the established trace identity reads \(\xi^2=(A-\alpha)/(a-\alpha)\) modulo \(N\) using only \(TF_{h,J}'(m)\). Set \(Z=c\xi(m)\); then \(Z^2=y\bmod N\).

A nonempty readable list can be sampled uniformly, counting each pair \((h,J)\) once, independently of its trace/root encodings. All choices, including root-selection random bits, depend only on \(N,y\) and fresh randomness independent of \(Y\). The actual saved-root fiber survives. After perfect-power preprocessing \(N\) has at least two distinct odd prime divisors. With \(\omega\) such primes, each unit square has \(2^\omega\) roots; only the two choices \(Y=\pm Z\) fail to give a proper divisor by the two gcds with \(Z\). Thus factor probability GIVEN a readable square is \(1-2^{1-\omega}\ge1/2\). No bound on list nonemptiness is implicit.

## 4. The same canonical source has sparse support

Define the integer multiplier \(j_*\) by
\[
                         5t=N-j_*sU.                     \tag{8}
\]
It is not the field parameter or the binary polynomial \(h\). Since \(|U|>40N\) and \(t<s+8s|U|\),
\[
                              1\le j_*\le40.
\]
Indeed \(j_*=(5t-N)/(s|U|)>-1\) and \(j_*<40+5/|U|<41\). Zero would imply \(5t=N\), excluded. This includes all repairs in (4).

Fix one of the two \(c\)'s and one \(j_*\). Put \(D_{j_*}=N-j_*s^2\), positive and comparable to \(N\) for large inputs. If a prime divides both \(t\) and \(V=U-s\), (8) implies that it divides \(D_{j_*}\). Passing the necessary EMPTY test therefore forces
\[
 t=e z^2,\qquad e\text{ squarefree},\qquad
                            e\mid\operatorname{rad}(D_{j_*}).    \tag{9}
\]
No factorization of \(D_{j_*}\) is used by the algorithm. For \(t\le T_0=O(Nm)\), the number of such integers is at most
\[
 \sqrt{T_0}\prod_{\ell\mid D_{j_*}}(1+\ell^{-1/2})
                         \le\sqrt{T_0}\exp(O(\sqrt L)).     \tag{10}
\]
For the uniform last bound, order the distinct primes as \(\ell_i\ge i+1\). There are \(O(L)\) of them, and the logarithm of the product is at most \(\sum_i(i+1)^{-1/2}=O(\sqrt L)\).

For fixed \(c,j_*,k\), (8) and \(U=y-kN\) make \(t\) an injective affine function of \(y\). Only two choices of \(c\), forty multipliers, and forty \(k\)'s occur. Hence at most \(N^{1/2+1/(2d)+o(1)}\) public residues can pass. Conditional on the initial unit branch, \(y\) is uniform on the \(\varphi(N)/2^\omega=N^{1-o(1)}\) unit squares. Indeed \((\omega+1)!\le N\) gives \(\omega=O(L/\log L)\), and telescoping \(\ell_i/(\ell_i-1)\le(i+1)/i\) gives \(\varphi(N)\ge N/(\omega+1)\). Consequently
\[
 \Pr(\text{necessary test passes}\mid Y\text{ unit})
                           \le N^{-1/2+1/(2d)+o(1)}.       \tag{11}
\]
Every nonempty global-square or readable list is covered.

For balanced semiprimes with both primes larger than forty and larger than \(c\), the \(c\)-gcd cannot factor. Also \(\gcd(t,N)=\gcd(j_*,N)=1\) by (8), so the cofactor has no exceptional factor branch. The initial random-\(Y\) gcd factors with probability \(O(N^{-1/2})\). Because the EMPTY test is FIRST, (11) also bounds access to every later incidental factor test. The success probability of this entire concrete attempt is at most \(N^{-1/2+1/(2d)+o(1)}\). Fresh repetition therefore needs a numerical number of attempts, despite the target-priced conditional search.

This is a bound for this precise source and test order, not for arbitrary factoring algorithms, arbitrary parent distributions, or unrelated early factor routines.

## 5. Subpower CRT ranges and remaining scope

The same census covers ALL multipliers \(1\le j_*\le H\) when \(H=N^{o(1)}\), with the same two \(c\)'s and \(k\in[41,80]\). Then \(D_{j_*}\) remains comparable to \(N\), \(t=O(j_*Nm)\), and summing (10) gives
\[
                      O(H^{3/2}\sqrt{Nm})\exp(O(\sqrt L)).
\]
Thus even input-dependent selection from this entire subpower initial CRT range has the exponent (11). This upper bound assumes no free algorithm for that selection. Larger binary multipliers, different denominator radii, and other parent couplings are outside it.

The constructive result is that the large-height parent, saved-root fiber, exact conditional field law, and conditional readout are paid. The quantitative result is that this particular bounded-CRT construction does not supply useful incidence. A future closure still needs an actually acquired parent or coupling with sufficient global-square/readout probability; local squares, exact norm squares, real positivity, and complete enumeration alone do not provide it.
