# Exact sampling along growing paths of quaternion pairs

Fix an odd positive integer \(n\). An oriented edge carries integer-coordinate quaternions \(A,B\) with norms \(n,nD\) and zero real inner product. Its two endpoints are the pure quaternions \(B\bar A,\bar A B\), in that order. A path is oriented from its first vertex to its last. Vertices shared by consecutive edges must agree in all three coordinates. Uniformity below refers to the finite set of signed integer-coordinate assignments.

* With \(D=1\) and both endpoints free, a path with any positive even number of edges can be sampled in expected time polynomial in its length and \(\log(2n)\).
* With the first vertex pinned to \(nu\), where \(u\) is a nonzero pure integral quaternion, \(D=\operatorname{Nm}(u)\) and \((n,D)=1\), the same conclusion holds for any odd number of edges. Charge also the bit length of \(u\).
* For squarefree \(n\) and an odd number \(T\) of edges, the first physical edge of this pinned path can be sampled in expected time polynomial in \(\log(2n),\log(2T)\) and the input pole size. This includes lengths for which writing the rest of the path would already exceed that budget. A comparable first-edge statement holds for even \(T\ge\sqrt n\).

No factorization of \(n\) is supplied. All references to local valuations in the derivation describe laws that will be implemented using partial factor searches.

## The transfer at a public pole

For a currently assigned vertex \(y\) put \(c=\gcd(n,y_1,y_2,y_3)\), \(h=n/c\). Integral quaternion descent gives \(y/c=\gamma u'\bar\gamma\) with \(\operatorname{Nm}(\gamma)=h\) and \(\operatorname{Nm}(u')=D\). Indeed, the right ideal \((y/c)\mathcal H+h\mathcal H\) has norm \(h\) in the Hurwitz order. At primes dividing \(h\), the matrix \(y/c\) has a unit Smith entry and square \(-Dh^2\), so modulo each primary part of \(h\) its image equals its kernel. This ideal is precisely the lattice of possible first quaternions before fixing their norms. Use an integral generator \(\gamma\), possible since \(h\) is odd. The edge choices are exactly \((\gamma\delta,\gamma u'\delta)\) for integral \(\delta\) of norm \(c\). The next vertex is \(h\bar\delta u'\delta\). There are \(8\sigma(c)\) choices. [Proof of the pinned descent and integer-coordinate bijection](/tmp/shared-projection-graphs-of-integral-quaternion-twins-discussion.md)

For \(p^a\parallel n\) let \(k=v_p(c)\), \(\chi=(-D/p)\), \(F_0=E_0=1\), \(F_j=p^{j-1}(p+1)\), \(E_j=p^{j-1}(p-\chi)\) for positive \(j\), and \(S_k=1+\cdots+p^k\). Put \(G_j=j+1\) at split primes and \(G_j={\bf1}_{2\mid j}\) at inert primes, for \(j\ge0\); put \(G_j=0\) for negative \(j\). Given a uniform current edge, its next exponent is \(k'=a-k+j\), \(0\le j\le k\), independently over the primes, with law
\[
                       \Pr(j)=E_{k-j}G_j/S_k .
\]
For verification draw the rational content exponent \(s\) of \(\delta\) with mass \(F_{k-2s}/S_k\). Write \(b=k-2s\). The additional stability depth \(v=j-2s\) of the primitive part has tails \(\Pr(v\ge i)=(1+\chi)/F_i\) for \(1\le i\le b\). This counts the stable image lines modulo \(p^i\) for the matrix \(u'\), whose characteristic polynomial is \(X^2+D\). Its eigenvalues are distinct at every split prime. For \(j<k\) in the split case a positive \(v\) contributes \(2E_{k-j}/S_k\) per possible \(s\); \(v=0\) contributes \(E_{k-j}/S_k\). For \(j=k\), each \(s\) with \(b>0\) contributes \(2/S_k\), and \(b=0\) contributes \(1/S_k\). These give \((j+1)E_{k-j}/S_k\) at all split indices. At inert primes only \(v=0\) occurs. The rational content law and uniform primitive image lines follow from counting cyclic right ideals and their eight integer generators. [Integral norm and projective-line laws](/tmp/conditional-four-dimensional-twins-from-ternary-square-shells-discussion.md)

Multiplying by the actual number \(8\prod S_k\) of edges shows that the local transfer matrix for counts, with a single external factor eight per edge, is
\[
                      M_{kk'}=E_{a-k'}G_{k+k'-a}.
\]
It depends on the old vertex only through \(k\) and the prime type. Induction from the terminal vertex gives the exact product of these local weights for an entire pinned path, even though the coordinates and the integral conjugates \(u'\) evolve along that path. For a free equal-norm path, the initial weights are \(E_{a-k}\), by the primitive three-square count and the common dyadic axis. [Free-vertex law and reconstruction](/tmp/shared-projection-graphs-of-integral-quaternion-twins-discussion.md)

## Bounding the cost for growing paths

Consider the \(2b+1\) free vertices in either assertion, indexed from zero through \(2b\); in the pinned case the extra incoming edge from the pole precedes vertex zero. Write \(l_i=a-k_i\). Each edge has excess \(a-l_i-l_{i+1}\ge0\). The default configuration assigns \(l_{2i}=a,\ l_{2i-1}=0\). At the pinned vertex \(l=0\). Put \(s_i=a-l_{2i}\) for \(0\le i\le b\), \(t_i=l_{2i-1}\) for \(1\le i\le b\), so \(t_i\le s_{i-1},s_i\). The total loss in the exponent of \(p\) from the vertex factors is
\[
 m=\sum s_i-\sum t_i=s_0+\sum_{i=1}^b(s_i-t_i)
                       =s_b+\sum_{i=1}^b(s_{i-1}-t_i).
\]
Both right sides are weak compositions of \(m\) into \(b+1\) parts. Together they determine all \(s_i,t_i\), first from \(s_0\), then successively from the two differences at each \(i\). There are at most \((b+1)^{2m}\) profiles of loss \(m\). Only the default has loss zero. The total excess on internal edges is \(2m-s_0-s_b\). Including the pinned edge adds \(s_0\), leaving the total at most \(2m\) in both cases. Thus the product of the \(G\)'s is at most \(4^m\).

Relative to the default, the vertex factor is \(p^{-m}(1-\chi/p)^\Delta\), where \(|\Delta|\le b+1\) because \(\Delta\) is the change in the number of positive \(l_i\). For \(p\ge 16(b+1)^2\) the extra factor is at most two. Summing the nonzero losses proves that the probability of a nondefault local profile is at most \(16(b+1)^2/p\), uniformly in the prime-power exponent. The growing-star proof uses the same independent-prime implementation with different local counts. [Growing stars](/tmp/growing-star-samplers-and-content-sector-updates-discussion.md)

Let \(K=16(b+1)^2\). Find all primes dividing \(n\) at most \(2K\) by trial division. For remaining primes run \(2K\) independent uniform gcd proposals modulo \(n\). A prime is proposed with probability \(1-(1-1/p)^{2K}\ge K/p\); the indicators are independent over distinct primes. Factor only the gcds obtained. Trial division up to the largest divisor prime in such a gcd has expected polynomial cost since each divisor prime \(p\) is seen with probability \(1/p\) per proposal. Recover its full exponent from \(n\). At each proposed prime, thin by the exact nondefault probability divided by the proposal probability. The small primes use their full local law. A forward and backward path recurrence on \(a+1\) states, augmented with a bit recording a difference from the default, gives all required masses and conditional choices. There are \(O((b+1)(a+1)^2)\) arithmetic operations per prime with polynomial bit lengths. Assign the remaining cofactor en bloc according to the default.

For a free path one now draws the independent vertices within their common parity axis and fills the edges from the Gaussian norm fibers in the free-vertex construction. Every prime in a positive Gaussian edge excess was discovered by the preceding step. Computing these local coordinates uses only the factorizations already acquired.

For a pinned path use the following sequential construction. At each step the old vertex and both contents are known. Given local excess \(j\), choose \(s\) conditionally by the finite masses derived above, so \(v=j-2s\). Off the list of discovered primes \(j=0\), hence \(s=v=0\). Form the rational content \(g=\prod p^s\) and draw the primitive part of \(\delta\) with norm \(c/g^2\). At the listed primes in this norm prescribe the indicated exact stability depth of its image line. These congruences can be implemented in polynomial time. At a known odd prime use a split matrix realization of the quaternion algebra, obtained from \(x^2+y^2=-1\) modulo the prime power. A random first coordinate, modular square root, and nonsingular Hensel lift have expected polynomial cost. For example the two quaternion units can be represented by the matrices with rows \((0,1),(-1,0)\) and \((x,y),(y,-x)\). For \(v>0\), choose one of the two eigenlines modulo \(p^v\), then a uniform lift to the full required power. If the specified depth is below the full power, reject the unique stable lift modulo \(p^{v+1}\), a fraction \(1/p\). At depth zero choose a uniform projective line excluding the stable lines modulo \(p\). Acceptance is at least one half.

Start with an ordinary uniform primitive right ideal of the requested norm, obtained from a uniform primitive four-square sample. Keep its image-line data at the unlisted primes and replace the listed primary components by the chosen lines. Explicitly the retained cofactor \(m_0\) imposes the old ideal plus \(m_0\mathcal H\); at each listed prime power impose membership of both matrix columns in the new line. Intersect the resulting lattices by integer normal form. The new cyclic ideal has exactly the required norm. Choose uniformly among its eight integral generators. Reject if any unlisted prime contributes positive depth, using the gcd of the computed projection coordinates with the unlisted cofactor. Independent primitive lines give acceptance at least \(\prod_{p\mid n}(p-1)/(p+1)\ge1/(1+\omega(n))\), since the \(i\)-th odd prime is at least \(2i+1\). Multiplication by \(g\) gives the required \(\delta\). If \(k=0\) no depth is tested at that prime. Uniformity at each step follows by conditioning the norm sampler on the next contents, because the number of suffixes at that next state depends only on the contents. This implements the full physical path in the stated expected time.

## A marginal with a binary path length

Assume \(n\) squarefree. At each of its primes the pole has \(k=1\); the counting matrix, with rows and columns \(0,1\), is
\[
                    M=\begin{pmatrix}0&1\\p-\chi&1+\chi\end{pmatrix}.
\]
At an inert prime the first free bit is zero for every length. At a split prime put \(F_t=(M^t{\bf1})_1\). From \(F_0=1,F_1=p+1\) and the degree-two recurrence one gets
\[
 F_t=\big((1+\sqrt p)^{t+1}+(1-\sqrt p)^{t+1}\big)/2,\qquad
 \theta_p=\Pr(k_{\rm first}=1)=2F_{T-1}/F_T.
\]
Set \(r=(\sqrt p-1)/(\sqrt p+1)\). For odd \(T\), \(\theta_p=(1-r)(1-r^T)/(1+r^{T+1})\le2/\sqrt p\). For even \(T\), \(\theta_p=(1-r)(1+r^T)/(1-r^{T+1})\). Here \(\theta_p\ge1/(T+1)\) by the geometric-sum identity. The upper bound is \(O(p^{-1/2}+(T+1)^{-1})\): write \(\theta_p=(1+r^T)/(1+\cdots+r^T)\), and bound the sum below by a constant times \(\min(T+1,(1-r)^{-1})\). In particular \(T\ge\sqrt n\) suffices for the same \(O(p^{-1/2})\) upper bound at every prime.

Use independent dyadic prime ranges. With \(L=\lceil\log_2(2n)\rceil\), open \([R,2R)\) with dyadic probability comparable to \(\min(1,CL/\sqrt R)\), rounded up. On opening, find all primes of \(n\) in the range by the monic factorial-block search at cost \(O(\sqrt R\,\operatorname{poly}(L))\). Set \(w=1-\prod(1-\theta_p)\) in the range; it is at most the opening probability. Thin to probability \(w\) and, upon retention, draw independent bits conditioned on some success. This reproduces their full product law. Positive terms are only evaluated after the actual primes are known. The ratio formulas need only polynomial precision: truncated interval arithmetic for \(r^T\) by repeated squaring has error amplified by at most a polynomial in \(T\), and even the smaller denominator \(1-r^{T+1}\) exceeds \(1-r\). A nonzero local probability is \(\gg 1/p\) at odd length and \(\gg1/\sqrt p\) at even length. The odd bound follows from \(1-r^T\ge1-r\). Thus nonzero range denominators cost \(O(L)\) guard bits. Conditional sets can also be drawn by choosing the first success with its prefix probability and continuing independently thereafter. Use lazy uniform coins with interval enclosures; an additional \(j\) comparison bits is needed with probability \(O(2^{-j})\). The expected work is polynomial in the binary input sizes. [Factorial-block search and exact prime-range thinning](</Users/sasha/rumor/sampling-product-congruences-by-prime-size.md>)

The resulting support specifies the stable primes for the first quaternion. Choose its primitive image lines and an integral associate by the preceding construction; at unlisted primes require depth zero with the same gcd test. Return \(A,uA\). The first-edge marginal is therefore exact without building the rest of the path. For even \(T\), a possible different supplier at cost polynomial in the binary inputs would split any odd squarefree input with at least two primes after \(O(T+1)\) calls in expectation. Indeed choose a uniform pole modulo \(n\) subject to unit norm. At distinct primes a split type has probability at least one half, an inert type at least one third, independently. At the first prime retain the split bit with probability at least \(1/(T+1)\); the inert bit is always zero. The gcd of the first reverse projection with \(n\) then verifies a proper divisor. The fixed two-edge theorem also covers nonsquarefree inputs. [Random-pole counts and two-edge readout](/tmp/shared-projection-graphs-of-integral-quaternion-twins-discussion.md)

## Repeated prime factors at binary path length

The compact first-edge sampler for odd binary \(T\) also works for **every odd \(n\)**. The two-state calculation above is useful at even lengths and gives sharp probabilities for squarefree inputs. For arbitrary exponents a uniform estimate on an endpoint of a finite path matrix handles the odd-length law.

Fix \(p^a\parallel n,\ a\ge1\). Put \(x=p^{-1/2}\), \(d_i=\sqrt{E_{a-i}}\) for \(0\le i\le a\), \(D_0=\operatorname{diag}(d_i)\), and \(b_i=\sqrt{1-\chi x^2}\) for \(i<a,\ b_a=1\). The normalized symmetric matrix \(K=p^{-a/2}D_0 M D_0^{-1}\) has nonnegative entries
\[
 K_{ij}=b_i b_j G_{i+j-a}x^{i+j-a}
\]
where entries of negative excess vanish. Write \(h=K^{T-1}d\). At the pinned endpoint the first free exponent \(j\) has weights \(K_{aj}h_j\). For inert primes these vanish for odd \(j\), and \(K^2\) preserves both parity sectors. Use the even sector there, and all indices at split primes. Denote this active restriction of \(K^2\) by \(V\).

For all \(p>C(a+1)^8\) with an absolute effective \(C\), the top unit eigenvector \(w\ge0\) of \(V\) satisfies
\[
                         \min_i w_i\ \gg\ (a+1)^{-3/2}
\]
on the active indices. Here and below constants are uniform in \(a\). We give the details since a dimension-dependent matrix estimate would affect the bit complexity.

Let \(Ue_i=e_{i+1}\), with \(Ue_a=0\), \(Re_i=e_{a-i}\), and \(P\) be the diagonal projector omitting index \(a\). Then \(K=\operatorname{diag}(b_i)(\sum_{j=0}^a G_j x^j U^j) R\operatorname{diag}(b_i)\). At a split prime,
\[
                         K^2=I+2x(U+U^t)+O(x^2)
\]
in Euclidean operator norm. At an inert prime,
\[
                  K^2=I+x^2\big(U^2+(U^t)^2+P+RPR\big)+O(x^4).
\]
These follow by multiplication, using \(RUR=U^t\), \(\|U\|\le1\) and the convergent tails \(\sum (j+1)x^j\) or \(\sum x^{2j}\) for \(x\le1/2\). In the inert expansion the two diagonal factors each contribute \(\tfrac12 x^2 P\) at first order in \(x^2\). All error constants here can be bounded by summing these geometric series, independently of the number of states.

The split leading operator \(U+U^t\) is the adjacency of an ordinary path. Its eigenvectors have coordinates \(\sin((i+1)k\pi/(a+2))\). At an inert prime the leading operator restricted to the \(m=\lfloor a/2\rfloor+1\) even indices is tridiagonal, with off-diagonal one and diagonal two less a unit at the left end and, when \(a\) is even, at the right end. Index its coordinates by \(i=0,\ldots,m-1\). Its eigenvectors have entries \(\sin((i+1/2)\theta)\) with \(\theta=k\pi/m\) for even \(a\), or \(\theta=k\pi/(m+1/2)\) for odd \(a\), \(1\le k\le m\). Substitution gives eigenvalue \(2+2\cos\theta\) and both endpoint conditions. In either case the top normalized vector has every entry \(\gg(a+1)^{-3/2}\), and the top spectral gap is \(\gg(a+1)^{-2}\) when the sector has dimension greater than one. The one-state case needs no gap estimate.

After subtracting the identity and dividing by \(2x\) or \(x^2\), the perturbation norm is \(O(x)\) or \(O(x^2)\). For a leading top gap \(g\) and a symmetric perturbation of norm \(\epsilon<g/2\), the new top eigenvalue is at least the old one minus \(\epsilon\) by the Rayleigh quotient. Projecting its eigenvector equation onto the old orthogonal complement bounds the norm of that projection by \(2\epsilon/g\). Both top vectors may be chosen nonnegative. Their Euclidean distance is at most \(\sqrt2\) times that projection norm. Thus taking \(p>C(a+1)^8\) preserves the stated entry lower bound. This also proves simplicity in the required range.

For \(T=2b+1\), write \(\lambda\) for the top eigenvalue of \(V\). All its eigenvalues are nonnegative because it is a block of \(K^2\). Positivity of matrix entries and the spectral decomposition give
\[
       h_0\ge d_0(V^b)_{00}\ge d_0\lambda^b w_0^2,\qquad
       h_j\le\lambda^b\|d\|_2 .
\]
These bounds hold at \(b=0\) as well. The norm ratio \(\|d\|_2/d_0\) is bounded by an absolute constant, by summing a geometric progression. As \(K_{aj}/K_{a0}=(b_j/b_0)G_j x^j\), the probability of any positive first exponent is at most
\[
                 O((a+1)^3)\sum_{j=1}^a (j+1)x^j
                 \ \ll\ (a+1)^3/\sqrt p .
\]
In the inert case the sum starts at \(j=2\). No estimate involves the numerical size of \(T\).

Determine the valuations of primes up to \(C(1+L)^8\) dividing the input directly. On the remaining ranges open with upper probability comparable to \(\min(1,C' (1+L)^4/\sqrt R)\), using \(a\le L\) and at most \(L\) primes in each range. The searches again have polynomial expected cost. At a discovered prime the exact masses are the entries \(M_{aj}(M^{T-1}{\bf1})_j\); compute normalized probabilities by certified interval arithmetic on **nonnegative** integer matrices. Binary powering with outward-rounded mantissas of \(s\) bits and separately encoded binary exponents takes polynomial work in \(a,\log(2T),L,s\). An entry has exponent at most \(O(T(a\log p+\log(a+2)))\), whose bit length is polynomial in the inputs. Addition of widely separated exponents uses a guard-bit enclosure instead of expanding all intervening digits. Keep zero entries exactly, using Boolean support arithmetic. At one multiplication relative errors in positive inputs at most double on the logarithmic scale, with an added \(O((a+1)2^{-s})\) rounding allowance per entry. Along a binary powering chain the total error is \(O(T\operatorname{poly}(a,\log(2T))2^{-s})\) on that scale, equivalently by counting the number of input factors in each powered product. Polynomially many additional guard bits above the desired precision therefore suffice. Assemble a nonempty-range probability as a sum of first-success masses, using the positive weights for both success and failure. This avoids cancellation when a probability is very small. Ratios of nonzero positive masses retain relative enclosures independent of their magnitudes. The lazy coin procedure then applies, including to the conditional distribution among \(j>0\).

Unlisted primes have exponent \(j=0\) and hence \(s=v=0\) on the first edge. For all positive exponents the primes and their full valuations are known. The earlier conditional line and rational-content construction therefore draws \(A,uA\) with exactly the required law in expected time polynomial in the binary inputs, for all multiplicities.
