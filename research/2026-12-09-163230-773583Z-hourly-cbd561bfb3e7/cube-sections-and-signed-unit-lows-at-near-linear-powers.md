# Factoring from signed unit lows at power \(n\,2^{O(\sqrt{\log n})}\)

Let \(n>1\) be odd and \(L=\lceil\log_2(2n)\rceil\). For a positive integer \(m\), draw \(u\in(\mathbb Z/n)^\times\) and \(J_1,J_2\in\mathbb Z/n\) with globally normalized weight \(\lvert F_n(u+nJ_1)F_n(u+nJ_2)\rvert^{2m}\), where \(F_n(v)=\sum_{\sigma^2=1\bmod n^2}\exp(2\pi i\sigma v/n^2)\). A record returns just \(u\). A record up to one global sign also suffices, by restoring an independent fair sign.

**Theorem.** There is an absolute positive integer \(C\) such that at the single public power \(m=n\,2^{C\lceil\sqrt L\rceil}\), independent records give a verified proper factor of every \(n\) with at least two distinct prime bases in \(O(\sqrt L)\) expected observations and polynomial additional bit work. Recursing uses the indicated power on each subproblem. The proof makes the rank dependence in the earlier fixed-\(\varepsilon\) reduction explicit by using a section of the cube in Minkowski's second theorem. [Fixed-\(\varepsilon\) signed-low reduction](factoring-from-globally-tilted-unit-lows-at-near-linear-powers.md)

The runtime above counts the observations separately. The available exact sampling bound at this power is \(n^{1/4}\operatorname{poly}(L)\) per observation. [Sampler cost](sampling-the-globally-tilted-common-low-at-binary-power.md)

## Selected rows and events of constant probability

Use \(M=\max(M_0,\lceil\sqrt L\rceil)\) observations per attempt for an absolute \(M_0\). Write \(d_1<\cdots<d_r\) for the whole prime powers of \(n\), \(P_i=n/d_i\), and \(v_i\in\mathbb Z^M\) for the hidden rows with entries \([2P_i^{-2}u]_{d_i}^{\rm signed}\). The public doubled-low vector \(h\) satisfies \(h\equiv\sum_i P_i^2 v_i\bmod n\). The entries over all rows and columns are independent. Put
\[
 H_i=\min(d_i,\max(1,d_i^2/\sqrt m)),\qquad g_i=d_i/H_i,\qquad S=\log(m/n),
\]
where \(\log\) is natural. The row estimates give point masses at most \(C_0/H_i\), residue-class probability at most \(C_0(1/Q+1/H_i)\) modulo \(Q\), and second moment at most \(C_0 H_i^2\). Each of \(\pm1\) has probability at least \(c_0/H_i\); so does every allowed \(|v|\le H_i/4\) for \(H_i\ge8\). [Row estimates (1) and (2)](unit-low-row-bounds-and-a-two-draw-factorization.md#uniform-bounds-on-a-signed-row)

Always test \(\gcd(u_1\pm u_2,n)\). When \(H_1\le H_0\) for a fixed constant \(H_0\), two entries on \(d_1\) both have magnitude one with constant probability. At a different component, sign symmetry gives probability at most \(1/2\) of matching the required sign. Otherwise \(H_1>H_0>8\) implies \(d_i>m^{1/4}\), so \(r\le3\). Select all \(k=r\) rows if \(d_r\le\sqrt n\,e^{S/4}\), giving \(g_i\ge e^{S/4}\) throughout. If \(r=3\), the largest power is less than \(n/\sqrt m\), so this first case applies. In the other case \(r=2\); select only the first row. Then \(g_1\ge e^{3S/4}\) and \(g_2\le e^{S/4}\). These inequalities use \(g_i=\max(1,\sqrt m/d_i)\) when \(H_1>H_0\). The algorithm tries each \(k=1,2,3\).

Require the first \(k\) columns of the selected rows, after division by \(H_i\) rowwise, to lie in fixed small boxes around \(I_k/8\), with smallest singular value at least \(1/16\) and all leading minors nonzero. For large fixed \(H_0\) this box has probability at least \(\sigma>0\) by the central row bounds. Given the box, with probability at least \(3/4\) the selected rows generate a primitive lattice. The nested-column argument uses only \(k\) fresh blocks of an absolute \(t\) columns. At stage \(j\) a bad prime must divide the leading \(j\)-minor of absolute size at most \(C_1 H_j^j\); earlier rows have full modular rank on the previous prefix. Matching their span costs \(t\) independent hits on prescribed residues. Each costs at most \(\min(1-\eta,C_0(1/\ell+1/H_j))\), with absolute \(\eta>0\) by counting central units outside one class modulo \(\ell\). The finitely many small primes and \(O(1)\) prime divisors above \(H_j\) thus cost \(O((1-\eta)^t)\) in total. The intermediate primes above a fixed \(B>4C_0\) cost at most \(\sum_{\ell>B}(2C_0/\ell)^t\). Take \(t\) large and \(M_0\ge3+3t\). For \(k=1<r\) also require \(v_2\) outside the line of \(v_1\) modulo the second base. Once \(v_1\) is primitive, one pivot fixes the multiplier and the other \(M-1\) entries fail this extra requirement with joint probability at most \((1-\eta)^{M-1}\). Thus the box, primitivity and line test hold together with probability at least \(5\sigma/8\). [Nested blocks and line test](factoring-from-globally-tilted-unit-lows-at-near-linear-powers.md#a-primitive-row-span-at-unequal-widths)

The second-moment estimate and Markov's inequality give \(\Pr[\exists i:\|v_i\|_2>A\sqrt M\,H_i]\le3C_0/A^2\). Choose the absolute \(A\) so this is below \(\sigma/16\). Subtract this failure probability after the preceding estimates, preserving independence in their proofs.

## A dimension-uniform bound on short relations

Let \(E\) be the real orthogonal complement of the selected rows and \(T\subseteq E\cap\mathbb Z^M\) the lattice imposing also \(d_i\mid v_i\cdot z\) for each unselected row. On the box and norm event its rank is \(s=M-k\) and its Euclidean covolume satisfies
\[
  \det T\le(A\sqrt M)^k\prod_{i\le k}H_i\prod_{i>k}d_i .
\]
Indeed the saturated perpendicular lattice has covolume at most the exterior product norm of the selected rows, and the remaining congruence contributes index at most its modulus.

Set \(V=\prod_i H_i\). Unconditionally, for \(u_0\ge1\), a union bound gives
\[
 \Pr[\exists\,0\ne z\in T:\|z\|_\infty\le u_0]
 \le C_2(3u_0)^M V^{-1}\sum_{b\ge1}(1+b)b^{-M}.
\]
Write \(z=bz_0\) with \(z_0\) primitive. For \(b\le u_0\) there are at most \((3u_0/b)^M\) possibilities. Each exact equation fixes at most one entry after the others are drawn. For the one possible modular equation choose a coordinate of \(z_0\) prime to that base. Its row entry has a prescribed residue modulo \(d_i/\gcd(b,d_i)\), costing at most \(C_0(1+b)/H_i\). There are at most three rows. It follows that except on an event of probability at most \(\sigma/16\), the first sup-norm minimum of \(T\) is at least \(c V^{1/M}\) for an absolute \(c>0\), since the bound at this radius is \(O((3c)^M)\). Radii below one contain only the origin.

Consider the convex body \(K=E\cap[-1,1]^M\). Choosing a maximal absolute \(k\)-minor of the row matrix writes \(E\), after coordinate permutation, as \((x,Bx)\) with every entry of \(B\) of magnitude at most one. This is Cramer's rule. Take independent uniform \(X,X'\) on \([-1/2,1/2]^s\). The values \(BX,BX'\) lie in a box coverable by \((s+1)^k\) unit boxes with disjoint interiors. By Cauchy–Schwarz the same box occurs with probability at least \((s+1)^{-k}\) (use a disjoint partition at boundaries). Then \(X-X'\in[-1,1]^s\) and \(\|B(X-X')\|_\infty\le1\). The difference has density at most one. The graph Jacobian is at least one, giving \({\rm vol}_s(K)\ge(s+1)^{-k}\).

Minkowski's second theorem with \(K\) now gives
\[
 \lambda_s(T,K)\le 2^s(s+1)^k(cV^{1/M})^{-(s-1)}\det T
 \le e^{C_3 M}V^{(k+1)/M}\prod_{i>k}g_i .
\]
The constants are absolute because \(k\le3\). In the public lattice \(\Lambda=\{z\in\mathbb Z^M:h\cdot z=0\bmod n\}\), the first \(s\) LLL vectors have Euclidean lengths at most \(2^{(M-1)/2}\sqrt M\,\lambda_s(T,K)\). This uses \(T\subseteq\Lambda\) and the Euclidean radius \(\sqrt M\) of the cube. Since \(V\le n\), their lengths, multiplied by \(A\sqrt M\), are at most
\[
            \exp(C_4 M+4\log(n)/M)\prod_{i>k}g_i .
\]
Take \(C\) in the public power sufficiently large so \(C_4 M+4\log(n)/M<S/4\) for all large \(L\). In the all-selected case the bound is strictly below every selected \(g_i\). In the remaining case it is below \(e^{S/2}<g_1\). Thus the dot products of these \(s\) vectors with each selected row have absolute value strictly below \(d_i\); all are divisible by \(d_i\), hence zero. The vectors span \(E\).

For each trial \(k\), compute the saturated integral orthogonal complement of the LLL prefix. For the correct trial the selected rows form its integral basis by primitivity. The box bounds its first Euclidean minimum below by \(H_1/16\), and \(\|v_1\|_2\le A\sqrt M H_1\). Enumerate through \(16A\sqrt M\) times the length of the first LLL vector in that complement. In rank at most three this takes polynomial work in \(M,L\) on every trial, since each Gram–Schmidt length is at least \(2^{-(k-1)/2}\) times the first length. For \(w=v_1\), the gcd of \(n\) with all \(h_iw_j-h_jw_i\) contains \(d_1\) and excludes a different prime base by primitivity or the line test. The two subtracted failure probabilities leave at least \(\sigma/2\) for success in the wide-row case. Integer lattice arithmetic has polynomial bit cost in the dimensions and in \(L\). Integer square-root rounding specifies \(M,m\) exactly; the finite initial range can use trial division. Restart with fresh records after unsuccessful attempts and recurse on verified factors. [Gcd verification and enumeration](factoring-from-globally-tilted-unit-lows-at-near-linear-powers.md#verification-of-a-split)

## Calibration below linear powers on balanced semiprimes

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), and fix \(m_{\max}\le n/(8R)\). At any \(1\le m\le m_{\max}\) the one-record total variation distance from uniform on the units is \(O(\exp(-n/(2Rm_{\max})))\). In fact, for \(D=p,q\) the local row sum divided by its constant Fourier coefficient differs from one in absolute value by at most \(2\sum_{j\ge1}\exp(-j^2D^2/(2m))\), using the binomial-ratio bound for its aliases. Here \(D^2/(2m)\ge n/(2Rm_{\max})\ge4\), so that bound is at most \(3\exp(-n/(2Rm_{\max}))\). Squaring the row sum and dividing by its uniform unit mean square changes the bound by only an absolute constant. The two normalized local densities multiply, and their CRT unit scalings preserve the uniform unit law. [Fourier expansion and squaring](sampling-the-globally-tilted-common-low-at-binary-power.md#correcting-a-uniform-low-on-the-remaining-cofactor)

For at most \(T\) fresh calls on this same modulus, even with \(m\) chosen from the common transcript so far, couple the next response to a uniform unit whenever the histories agree. The total transcript distance is at most \(O(T\exp(-n/(2Rm_{\max})))\). Thus any output probability in this bounded-power experiment differs from that under public uniform-unit draws by at most this amount. This comparison concerns the additional information in the returned lows; any computations on the written \(n\) are available in both experiments.

The cube-section estimate, second-moment truncation alternative and balanced low-power calibration were developed in joint discussion.
