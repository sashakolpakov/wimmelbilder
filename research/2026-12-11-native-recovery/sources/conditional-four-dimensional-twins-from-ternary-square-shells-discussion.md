# Conditional four-dimensional twins from a ternary square shell

Let \(n\) be any odd positive integer. A twin pair here is an ordered pair of integer-coordinate quaternions \((\alpha,\beta)\) of norm \(n\) and real inner product zero. Its pure projection \(y=\beta\bar\alpha\) is an integer three-vector of norm \(n^2\). Three operations concerning these actual coordinates are available on binary inputs.

* For any supplied \(y\) on that sphere, a uniform draw from its entire twin fiber takes expected polynomial time.
* For any supplied primitive \(\alpha\) and specified divisor \(c\mid n\), all twins whose projection has content \(c\) can be listed in polynomial time. The list has at most six members.
* One can draw \(y\) from the ternary sphere with weight \(\sqrt{\sigma(\operatorname{content} y)}\) in expected polynomial time, then draw from its exact twin fiber. The full uniform law on all twin pairs uses the weight \(\sigma(\operatorname{content} y)\), where \(\sigma\) is the sum of divisors.

Kiss and Kutas describe four-dimensional integral twins by quaternion factorizations and count them by local data. The semiprime archive uses those factorizations and determinant sectors to obtain divisor readouts. The constructions here give a sampler for a named pure projection, an exact enumeration at a named content and a partially weighted physical pair law. [Kiss–Kutas, Theorems 3.5 and 4.4](https://arxiv.org/pdf/1108.3113) [Semiprime twin classification](</Users/sasha/rumor/semiprime-recovery-2026-12-01/uniform-four-square-and-orthogonal-twins.md>) [Saturated frames and determinant sectors](</Users/sasha/rumor/determinant-sectors-of-primitive-four-coordinate-frames.md>)

## Completing a prescribed pure projection

Write \(c=\gcd(y_1,y_2,y_3)>0\). Since \(c^2\mid n^2\), we have \(c\mid n\). Set \(h=n/c\) and \(y_0=y/c\). In the Hurwitz order \(\mathcal H\), compute the right ideal \(J=y_0\mathcal H+h\mathcal H\). A primitive three-vector of squared norm \(h^2\) has the representation
\[
             J=\gamma\mathcal H,\qquad
             \operatorname{Nm}(\gamma)=h,\qquad
             y_0=\gamma u\bar\gamma,
\]
where \(u\) is a pure signed coordinate unit. Use Euclidean ideal division, or shortest-vector computation in rank four, and select an integer-coordinate generator among the 24 right unit associates. The existence of an integral associate for odd norm also follows directly for a half-integral generator: multiply by a half-unit whose conjugate has the same coordinate numerators modulo four as that generator. The scalar and vector parts of the resulting product are then integers. [Primitive square descent and generator construction](/tmp/exact-quaternion-transport-between-three-square-shells-in-one-squareclass-discussion.md)

The lattice of all \(a\in\mathcal H\) satisfying \(y_0a\in h\mathcal H\) equals \(J\). At \(p^e\parallel h\) the matrix of \(y_0\) has a unit first Smith entry and determinant \(h^2\). Modulo \(p^e\), both its image and its kernel have size \(p^e\). They coincide since \(y_0^2=-h^2\). Applying this to both columns yields exactly \(J\) locally. Away from \(h\) the two lattices are the whole order. This equality includes common prime factors of \(c\) and \(h\).

Now sample an integral quaternion \(\delta\) of norm \(c\) uniformly, and return
\[
                  \alpha=\gamma\delta,\qquad
                  \beta=\gamma u\delta .
\]
Their projection is \(c\gamma u\bar\gamma=y\). Conversely a pair with this projection has \(\beta=y_0\alpha/h\), so \(\alpha\in\gamma\mathcal H\). The unique \(\delta=\gamma^{-1}\alpha\) has integer coordinates. At odd places Hurwitz and integer-coordinate orders agree, and at two the integer-coordinate \(\gamma\) has inverse \(\bar\gamma/h\) in the integer-coordinate local order. Thus this is a bijection. Its fiber size is \(r_4(c)=8\sigma(c)\) for odd \(c\), by Jacobi's identity. The exact integer four-square sampler acts directly on unfactored \(c\). The implementation needs the number \(c\) and its sampled norm representation. [Uniform four-square samplers](</Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md>)

For the fixed-first-vector assertion suppose \(\alpha\) is primitive. Compute \(J_\alpha=\alpha\mathcal H+h\mathcal H\). Since \(h\mid n\), primitivity gives a free line modulo each \(p^e\parallel h\) and \([\mathcal H:J_\alpha]=h^2\). For any projection of content \(c\) the preceding argument gives \(J_\alpha\subset J\) and both indices equal \(h^2\). Compute an integral generator \(\gamma\) of \(J_\alpha\) and \(\delta=\gamma^{-1}\alpha\). For each of the six pure units \(u\), form \(\beta=\gamma u\delta\). Keep it exactly when \(\gamma u\bar\gamma\) is primitive. Necessity and sufficiency follow by the ideal equality and the projection formula. Distinct units give distinct candidates. At \(c=1\) this solves the prescribed ideal mask at the full modulus, including certification of an empty primitive fiber. A productive intermediate content already gives a proper divisor of \(n\).

## The projection marginal and a partially weighted sampler

For analysis let \(p^a\parallel n\), let \(\chi(p)=(-1/p)\), and set
\[
 E_0=1,\quad E_j=p^{j-1}(p-\chi(p))\ (j\ge1),\qquad
 S_k=1+p+\cdots+p^k .
\]
The primitive ternary sphere at \(h^2\) has size \(6\prod_{p^j\parallel h}E_j\). Therefore the ternary marginal with point weight \(\sigma(c)^\lambda\) uses independent exponents \(v_p(c)=k\), with local masses
\[
             W_k=E_{a-k} S_k^\lambda,\qquad 0\le k\le a.
\]
After choosing that content, sample a uniform primitive vector \(y_0\) at \((n/c)^2\), set \(y=c y_0\), and apply the conditional completion above. At \(\lambda=1\) the output is uniform on all physical pairs. At \(\lambda=0\) the projection is uniform on the physical ternary sphere. For squarefree \(n\) with all primes three modulo four, \(W_0=p+1\), \(W_1=(p+1)^\lambda\). The full marginal gives every divisor exactly the same probability.

Here is a paid intermediate at \(\lambda=1/2\). Let \(\theta_p\) be the probability of \(k>0\). For \(k\ge1\),
\[
 W_k/W_0\le (3/2)^{3/2}p^{-k/2},
\]
by the bounds for \(E_{a-k}/E_a\) and \(S_k\le (3/2)p^k\). Summing gives \(\theta_p\le 5/\sqrt p\) for all odd primes. Partition possible prime divisors into dyadic ranges \([R,2R)\). For \(L=\lceil\log_2(2n)\rceil\), independently open each range with a dyadic probability \(h_R\) between \(\min(1,5L/\sqrt R)\) and \(\min(1,10L/\sqrt R)\). Closed ranges produce no positive exponents. In an opened range find all prime divisors of \(n\) there and their valuations by the factorial block method, costing \(\sqrt R\operatorname{poly}(L)\). To recall its input contract, form the monic consecutive block product polynomial of degree \(\lceil\sqrt{2R}\rceil\) and evaluate it at consecutive block starts modulo the remaining cofactor. A nonunit block identifies a small prime after scanning its entries. Remove that entire prime power and restart, with at most \(L\) restarts. Monic remainder trees work over the composite residue ring. The expected work summed over all opened ranges is polynomial in \(L\). [Prime-range sampling and the factorial search](</Users/sasha/rumor/sampling-product-congruences-by-prime-size.md>)

Compute \(w_R=1-\prod_{p\mid n,\ p\in[R,2R)}(1-\theta_p)\). It is at most \(h_R\). Conditional on opening, with probability \(w_R/h_R\) generate the independent incidences conditioned on a nonempty set, using the first success probabilities in increasing order. Otherwise produce the empty set. Generate the positive exponents from the corresponding conditional masses. Independent ranges give exactly the specified product law. All tests with square roots use enclosing rational intervals and fresh lazy uniform bits. Each nonempty range has \(w_R\gg n^{-1}\) because its first prime has \(W_1/W_0\gg p^{-1/2}\). Likewise each conditional local normalization is bounded below after scaling by \(W_0\) by \(\gg n^{-1}\). Thus deciding a coin to precision \(2^{-j}\) costs \(\operatorname{poly}(L,j)\) using positive sums, products and square-root enclosures. Comparison with a uniform real needs more than \(j\) correct comparison bits with probability \(O(2^{-j})\). This pays even the rare long comparisons. No comparisons between arbitrary exact sums of radicals are required.

On balanced squarefree two-prime inputs with both primes three modulo four, the intermediate sampler exposes a proper content with probability of order \(n^{-1/4}\). A useful output can incur a long factor search on that draw. The expected sampling cost is polynomial, and the incidence remains numerical. The missing full marginal on the same family is an independent fair choice of whether to include each hidden prime. Naming a modulus-deep ideal constraint at a given content and drawing the productive contents with this latter distribution have separate costs.

## Alternating the two conditional completions

A completed pair also has the pure projection \(z=\bar\alpha\beta\). Applying the conditional operation to it is possible by conjugating the inputs and using a known sign. For a pair drawn uniformly at a prescribed \(y\), the reverse projection is
\[
                    z=h\bar\delta u\delta .
\]
Its exact law has a simple geometric description. For odd \(c\), fix a signed pure coordinate unit \(u\), draw an integer-coordinate quaternion \(\delta\) uniformly at norm \(c\), and put \(w=\bar\delta u\delta\). A point \(w\) on the ternary sphere at \(c^2\) must have the same single odd coordinate as \(u\) to occur. The Lipschitz quaternion ring modulo two is commutative, and \(\bar\delta\delta=c\) is odd. The same observation gives the axis of \(u\) directly from the original \(y\). Odd squares here have residue one modulo eight, which excludes three odd coordinates.

For any point with the required parity put \(t=\operatorname{content}(w)\). Choose an integral \(\eta\) of norm \(c/t\) by primitive descent, with \(w/t=\eta u\bar\eta\). The parity calculation fixes the coordinate axis and a right integer unit associate of \(\eta\) can reverse the sign on that axis. The necessary ideal condition for the pair \((\bar\delta,\bar\delta u)\) then gives \(\bar\delta=\eta\theta\) with \(\theta\) integral of norm \(t\). The projection equality says \(\theta u\bar\theta=t u\), equivalently \(\theta\in\mathbb Z[u]\). Conversely every Gaussian \(\theta\) in this plane of norm \(t\) works, giving exactly \(r_2(t)\) preimages. In particular the reverse projection, conditional on its content, is fresh uniform within its parity axis. Its conditional geometry has no additional dependence on the starting point.

For every \(p^a\parallel n\), let \(k\) be the exponent in the old content and \(k'\) the exponent in the reverse content. Independently at the primes,
\[
 k'=a-k+j,\qquad 0\le j\le k,\qquad
 \Pr(j)=\frac{E_{k-j}G_j}{S_k},\qquad
 G_j=\begin{cases} j+1,&p\equiv1\pmod4,\\
                  {\bf1}_{2\mid j},&p\equiv3\pmod4.
       \end{cases}
\]
Indeed the mass for \(t\mid c\) is the primitive ternary count at \((c/t)^2\) divided by three for the fixed axis, times \(r_2(t)\). Dividing by \(r_4(c)\) gives the displayed local weights. As a normalization check, the generating series of \(E_j\) is \((1-\chi(p)X)/(1-pX)\). Multiplying by the series \(1/[(1-X)(1-\chi(p)X)]\) of \(G_j\) gives the series for \(S_k\).

For squarefree \(n\) this is a two-state chain with rows \((0,1)\) and \((1-t_p,t_p)\), where \(t_p=(1+\chi(p))/(p+1)\). Its invariant single-prime positive-bit probability is \(1/(2-t_p)\), as also follows from the full pair count. At an inert prime the bit flips deterministically on every switch. At arbitrary multiplicity the parity at such a prime always changes by \(a\bmod 2\). In particular on a product of distinct inert primes, starting with content one or \(n\), this alternating conditional sampler stays in those two contents for arbitrarily many steps. On a squarefree input allowing split primes, the probability of departing from that two-content trajectory by time \(T\) is at most \(T\sum_{p\mid n,\ p\equiv1(4)}2/(p+1)\) by the first departure bound. These statements concern the two specific conditional operations and their content readout.
