# Uniformly conditioned prime products and a hidden modular root

Fix the integer to be factored, \(N\). Consider a public challenge in which the two inputs \(b,t\) are ordinary rational primes. They are chosen independently and uniformly from one interval and residue class, conditional on being distinct and on \(bt\) being a square modulo \(N\). The generator below samples that exact public law in expected polynomial bit time. It also retains a uniformly random square root of \(bt\) modulo \(N\). It needs neither the factorization of \(N\) nor an oracle deciding the conditioning event.

Consequently an algorithm which finds **any** square root on a fraction \(\eta_N\) of these public challenges gives a verified factor in \(O(1/\eta_N)\) expected calls. The prime factors of the radicand are given to the algorithm. This specifies an average over radicands for each individual \(N\), including inputs with repeated prime factors. The corresponding public ternary conics are rationally soluble, and finding any rational point gives the same reduction. We give a separate bound on the fraction admitting a point with small denominator.

## The public distribution

Remove 2 and 3, recognize primes, and test perfect powers in the factoring application. Take \(N\) odd and nonsquare, prime to six, with \(w=\omega(N)\ge2\). Let
\[
 T=\lfloor\sqrt N/8\rfloor,\qquad
 \mathcal P=\{\ell\ {\rm prime}:T<\ell\le2T,\ \ell\equiv5\bmod24,\ (\ell,N)=1\},\qquad m=|\mathcal P|.
\]
All asymptotic statements concern sufficiently large \(N\). The prime number theorem in this fixed arithmetic progression gives \(m\gg\sqrt N/\log N\) after the \(O(\log N)\) possible native prime divisors are removed. An exact uniform prime in \(\mathcal P\) is obtained by interval rejection, gcd and primality testing. Its expected cost is polynomial in \(\log N\). [Prime number theorem in arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf)

The public distribution is uniform on the ordered pairs
\[
 \mathcal E=\{(b,t)\in\mathcal P^2:b\ne t,\quad bt\in ((\mathbb Z/N)^\times)^2\}.       \tag{1}
\]
The modular root delivered privately is uniform conditional on each ordered pair. The public transcript consists of \(N,b,t\). Private class representatives, rejection history and running time are excluded. Both orders and any desired public orientation at each prime can be determined from these three numbers.

The units modulo odd \(N\) have \(2^w\) square cosets by CRT. For \(u\) in the pool, its coset is determined by its vector of Legendre symbols at the distinct native primes. A pair satisfies the modular condition in (1) exactly when both primes lie in the same coset. No values of those hidden symbols are needed to count the cells abstractly.

If the cell populations are \(n_j\), then \(\sum_j n_j=m\), and at most \(2^w\) cells occur. Hence
\[
                |\mathcal E|=\sum_j n_j(n_j-1)\ge m^2/2^w-m.
                                                               \tag{2}
\]
The subtraction removes every diagonal pair. Since each native prime is at least five, \(2^w\le N^{\log 2/\log 5}=o(m)\). In particular the challenge is nonempty for all sufficiently large inputs in its domain.

## A direct sampler by rational reconstruction

This algorithm, contributed in the research discussion, only uses arithmetic modulo \(N\), the extended Euclidean algorithm, and primality tests. It also randomizes **any prescribed unit square** \(x\bmod N\), without needing a root of \(x\). Set \(x=1\) to generate an ordinary challenge and a private answer.

Draw \(v\) uniformly from the units modulo \(N\) by gcd rejection, and set \(y=xv^2\bmod N\), with the least nonnegative representative. When \(x\) is a square, \(y\) is uniform on the square subgroup \(H\), of size \(\varphi(N)/2^w\). Look for
\[
                         yb\equiv t \pmod N,\qquad b,t\in\mathcal P,\quad b\ne t .
\]
The distinct prime fractions \(t/b\) have distinct residues: a difference of cross-products is less than \(N\) in absolute value and the fractions are reduced. For a solution, \(k=(yb-t)/N\) is an integer with \((k,b)=1\) and \(2tb<N\). Therefore \(k/b\) is a continued-fraction convergent of \(y/N\), since \(|y/N-k/b|=t/(Nb)<1/(2b^2)\). Inspect the convergents, compute \(t=yb-kN\), verify both prime and interval tests, and restart with a fresh \(v\) if none passes. Scanning the Euclidean quotients takes polynomial bit work. [Bounded rational reconstruction by extended Euclid](https://flintlib.org/doc/algorithms/number-theory/rational-reconstruction.html)

For square \(x\) the successful residues \(y\) are in bijection with (1). Each therefore has raw mass \(1/|H|\), and acceptance has probability
\[
            \frac{|\mathcal E|}{|H|}\ \ge\
            \frac{m(m-2^w)}{\varphi(N)}\ \gg\ (\log N)^{-2}.
\]
Generating a uniform unit likewise takes polynomial expected bit work, for example \(N/\varphi(N)\le1+\log_2N\) by ordering its distinct prime divisors. The ordered pair is exactly uniform under (1). With \(x=1\), the private value \(bv\bmod N\) is a uniform root of \(bt\) given the pair. More generally \(x(bv)^2=bt\bmod N\). Any independently computed answer \(z^2=bt\bmod N\) gives \(z/(bv)\), uniform over the roots of the originally prescribed \(x\), even conditional on this successful public answer. In particular the ordinary challenge reduction requires no ideal-class oracle or conic solver in its generator. This direct argument extends to other recognizable sets of distinct primes of the same height and density; the particular residue class below supplies the additional ideal and conic structure.

## The same event in two quadratic orders

For \(s=2,6\) set \(O_s=\mathbb Z[\theta_s]\), \(\theta_s^2=-sN\), \(D_s=4sN\), and \(G_s=\mathrm{Pic}(O_s)\), the group of proper invertible ideal classes. If \(N=n f^2\) with \(n\) squarefree, the written order has discriminant \(-D_s\) and odd conductor \(f\) in the field of discriminant \(-4sn\). These decompositions are used only in the proof. For a prime \(v\mid sN\), \(v\) odd, the map
\[
                 [I]\longmapsto \left(\frac{\operatorname{Nm} I}{v}\right)
\]
is well defined on classes represented by integral ideals of norm coprime to \(6N\). Such representatives exist in every class. A principal multiplier relating two such representatives is a unit of the local order at \(v\). Its norm reduces to a nonzero square because the norm form there is \(x^2+sNy^2\). This also covers primes of the conductor. The characters are trivial on \(G_s^2\).

These characters, one per distinct odd prime of \(sN\), distinguish all genera. For a direct check of their independence, prescribe their signs at the odd primes. Use CRT and Dirichlet's theorem to take an auxiliary prime \(\ell\equiv1\bmod4\) with exactly the prescribed Legendre symbols. Its class modulo eight can be chosen as \(1\) or \(5\) so that \((-sN/\ell)=1\), since this choice changes \((2/\ell)\) and leaves all the prescribed symbols unchanged. A split prime ideal of norm \(\ell\) realizes the chosen signs. This is an existence argument only. The genus formula for discriminants \(8,24\bmod32\) gives \(|G_2/G_2^2|=2^w,\ |G_6/G_6^2|=2^{w+1}\). Thus the surjection of the genus quotient onto these sign vectors is an isomorphism. Equivalently one can apply the local norm description of the principal genus in arbitrary quadratic orders. [Ibukiyama, Proposition 2.4 and Proposition 3.4](https://arxiv.org/pdf/2303.14983#page=5)

For \(u\in\mathcal P\), exactly one of the two orders splits at \(u\), because \((3/u)=-1\). Denote its label by \(s(u)\). The vector
\[
                       \lambda(u)=\big((u/p)\big)_{p\mid N}
\]
determines this label. Indeed \(u\equiv1\bmod4\), \((-2/u)=-1\), and reciprocity determines \((N/u)\) from the native vector with the multiplicities of the primes in \(N\). In the selected order the vector also determines the genus of either oriented prime ideal over \(u\), as the extra character at 3 in \(O_6\) is fixed by \(u\equiv5\bmod24\). Conversely equality of genera in a common order forces equality of the native vector. Finally \(bt\) is a square modulo \(N\) exactly when \(\lambda(b)=\lambda(t)\), by Hensel lifting and CRT at odd native prime powers. These arguments identify (1) with distinct primes in a common cell, where a cell specifies the split field and the ideal genus. The sampler never evaluates a Legendre symbol at an unknown native prime.

## A restarted ideal-class sampler with equal mass per pair

For each \(s\) the exact all-order raw sampler outputs any one class \(C\in G_s\) with the same explicit probability \(\alpha_s\) per attempted trial, and otherwise may fail. Write \(A_s=\lfloor\sqrt{D_s/3}\rfloor\), \(J_s=1+\lfloor\log_2\lfloor\sqrt{A_s}\rfloor\rfloor\), and \(Z_s=2A_s\lceil\log_2(2A_s)\rceil\). Then \(\alpha_s=1/(8J_s Z_s)\asymp 1/(\sqrt N(\log N)^2)\). Each trial costs expected polynomial bit work. In the theoretical sampler the factored random integers used by the ideal proposal are generated with their factorization, so factoring an arbitrary half-size input is unnecessary. [All-order raw sampler and its per-class mass](https://github.com/sashakolpakov/wimmelbilder/blob/44aea42625accc73463ed25e3abe98aa9775ee4d/research/2026-12-10-105511-750594Z-hourly-66a6950c7c0f/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#exact-uniform-sampling-in-a-held-order)

1. Draw \(b\) uniformly from \(\mathcal P\). Determine \(s=s(b)\) and choose an oriented prime ideal \(B\) of norm \(b\) by a modular square root at the known prime \(b\). A fixed public orientation rule suffices.
2. Run **one** raw trial for \(C\) in this order. Reduce \(B^{-1}C^2\) as a proper ideal class. On failure, or unless its canonical leading norm \(t\) is a prime in \(\mathcal P\) distinct from \(b\), start again at step 1. Write \(P_t\) for the actual canonical target ideal.
3. Put \(d_2=1,d_6=2\) and \(a_*=\min(\alpha_2,2\alpha_6)\). Retain with probability \(a_*/(d_s\alpha_s)\). Otherwise restart at step 1.

For any split prime \(t\) in the interval there are precisely two canonical ideals of norm \(t\). Centering the two distinct roots modulo \(t\) gives reduced forms, since \(t^2<sN\), and there is no ambiguous boundary in the middle coefficient for these unramified odd primes. The equation \(C^2=[B P_t]\) has exactly \(|G_s[2]|=d_s 2^w\) solutions for each orientation when \(b,t\) are in the same cell, and none otherwise. Before the coin, a feasible ordered pair has probability \(2\alpha_s d_s 2^w/m\) per attempt. After the coin this is
\[
                              2a_*2^w/m                         \tag{3}
\]
for **each** pair. Neither the native factors nor \(2^w\) are needed for the coin. By (2) the total acceptance is at least \(2a_*(m-2^w)\gg(\log N)^{-3}\). Restarting the initial prime and using the raw trial are important. Holding the initial cell until a success gives a different weighting of prime pairs. This argument needs no lower bound for an individual class number.

Use an integral ideal representative of \(C\) with norm \(A\) coprime to \(N\), changing representative within the same class if needed. A principal generator \(\gamma\) of \(C^2\overline{B P_t}\) is found by binary Gauss reduction and a norm check. Its norm is \(A^2bt\). With \(\sigma(\theta_s)=0\bmod N\), return privately \(r=\pm\sigma(\gamma)/A\bmod N\), using a fair global sign. Conditional on either orientation of the public terminal, \(C\) is uniform among all class halves of \([BP_t]\). Changing the half by a two-torsion class changes the private root by its native sign modulo global sign. This map onto the native sign group is surjective even at repeated prime powers: the class of \((P,\theta_s)\) for a full native prime power \(P\parallel N\) induces a flip at that block alone. Therefore the retained root is uniform over all \(2^w\) roots of \(bt\bmod N\), also conditional on just the public pair. The generator gives the public challenge and its private answer in expected polynomial bit work. [Protected-root sign map and principalization algorithm](https://github.com/sashakolpakov/wimmelbilder/blob/56a2cd6de731a372820dedc2503bb8e1b7527a94/research/2026-12-12-055512-741295Z-hourly-cc1d163ad954/protected-native-roots-from-squared-ideal-classes.md)

## Using an answer, including a conic point

Suppose a classical algorithm on the public pair returns a valid root \(z\) with probability \(\eta_N\), averaged under (1) and over its own independent coins. Verify the square and take the gcds of \(z\pm r\) with \(N\). Given any successful output \(z\), the probability of a proper split is exactly \(1-2^{1-w}\). Thus a single attempt splits with probability \(\eta_N(1-2^{1-w})\), regardless of which of the valid roots the solver favors. If the guarantee holds only on unordered pairs, forget their order; each feasible unordered pair has two equally likely orderings.

This is also a reduction to finding a nonzero rational point on the public conic
\[
                         x^2+sNy^2=btz^2.                       \tag{4}
\]
The private generator of the principal ideal already exhibits such a point. Clear denominators and divide out the coordinate gcd of any returned point. Then \(z\ne0\). If \((z,N)=1\), use \(x/z\) as the public solver's root. A nonunit \(z\) yields a proper factor directly. Indeed if \(N\mid z\), take \(p^a\parallel N\) with \(a\) odd, which exists because \(N\) is nonsquare. The equation forces \(p\mid x\), and primitivity gives \(p\nmid y\). Since \(p\nmid sbt\), the equality \(x^2=btz^2-sNy^2\) has right-hand valuation exactly \(a\), a contradiction. This covers repeated powers. At the certificate level the only modular square root for the Legendre equation not obtainable from the public splitting data and the small primes of \(s\) is a root of \(bt\bmod N\). A supplied native root completes the usual solubility certificate by CRT. [Cremona and Rusin, factorization-free conic algorithms given a solubility certificate](https://johncremona.github.io/papers/conics.pdf#page=4)

Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If for every residual input a root or conic-point algorithm succeeds with \(\eta_N\ge e^{-O(Q_N)}\) and spends expected \(e^{O(Q_N)}\) bit operations per public challenge, fresh attempts followed by verified recursion give full classical factoring in \(L_N[1/4,O(1)]\). The converse under full factoring is CRT. Primes and perfect powers are recognized in polynomial bit work, and a bounded initial range can be factored directly. Choosing the challenge first and computing its hidden root by factoring \(N\) would be circular; (3) supplies the joint law without that step.

## Retaining an ideal certificate for a chosen radicand

The ideal-class generator can also retain a half-class certificate when the desired root is for a **previously prescribed prime** \(A\equiv1\bmod24\), prime to \(N\), promised to be a square modulo \(N\). Its native root need not be supplied. Reciprocity gives \((N/A)=(A/N)=1\), and \(-2,-6\) are squares modulo \(A\), so \(A\) splits in both orders. At this known prime compute the orientations of ideals \(J_s\) of norm \(A\) by prime-field square roots. The genus criterion above puts both classes in \(G_s^2\): the native Legendre symbols are all positive, and the extra symbol at 3 is positive. No square root of either class has been assumed.

Replace the class reduced at step 2 by \(B^{-1}J_s C^2\). Multiplication by \([J_s]\) preserves the coset of square classes in that step and preserves every fiber size. Equations (1)–(3) hold verbatim. The actual ideal \(\bar J_s B P_t\) represents \(C^2\) and has norm \(Abt\). Principalize against this ideal as above to acquire \(r_A^2=Abt\bmod N\). The private \(r_A\) is uniform conditional on the public pair. Given any successful unmarked answer \(z^2=bt\bmod N\), the quotient \(r_A/z\) is a uniform root of the chosen \(A\bmod N\). The solver sees the original challenge even if its success is concentrated on some subset of pairs, and it need not accept the chosen prime \(A\) as input. All work outside this call is expected polynomial in \(\log N+\log A\). The two known auxiliary orientations and genus membership supply the randomization without using a root of \(A\bmod N\).

## How often a small conic denominator can occur

For squarefree \(N\), any primitive point of (4) has \((z,2sN)=1\). At an odd prime \(p\mid sN\), \(p\mid z\) would force \(p\mid x\) and then \(p\mid y\), by the single valuation of \(sN\). The same divisibility argument works at two. Also \((x,y)=1\), since \(bt\) is squarefree. In the maximal order \(O_s\), a split prime above an unramified rational prime cannot divide both \(x+y\theta_s\) and \(x-y\theta_s\) unless the rational prime divides both \(x,y\), apart from the already excluded ramified primes. An inert prime dividing \(x+y\theta_s\) likewise divides both coordinates. Thus its ideal factors as
\[
                    (x+y\theta_s)= B' P'_t I^2,\qquad
                      \operatorname{Nm} I=|z|,
\]
with one orientation at each of \(b,t\). This remains true if \(z\) also contains \(b\) or \(t\), as all occurrences use the same local orientation.

For fixed \(b\), either choice \(B'\), and fixed \(I\), the class of \(P'_t\) is determined. Its canonical representative can yield at most one prime \(t\) in the interval. There are at most \(\sum_{z\le Z}\tau(z)\le Z(1+\log Z)\) integral ideals of positive norm at most \(Z\), by the usual split/inert/ramified local counts in a quadratic field. Counting over \(b\) and dividing by (2) shows that the probability under (1) of **any** primitive point, on any native sign, with \(1\le |z|\le Z\) is at most
\[
            \min\!\left(1,\frac{2^{w+1}Z(1+\log Z)}{m-2^w}\right).          \tag{5}
\]
In particular this is \(N^{-1/4+o(1)}\) as an upper bound for semiprimes and \(Z=N^{1/4}e^{O(Q_N)}\). The planar enumeration has cost \((1+Z^2/\sqrt{sN})\operatorname{poly}(\log N+\log Z)\) here. For each of the four roots \(v^2=-sN\bmod bt\), list primitive pairs in the lattice \(x=vy\bmod bt\) in the ellipse \(x^2+sNy^2\le btZ^2\), then test for an integer \(z\). The area divided by the covolume is \(O(Z^2/\sqrt{sN})\); the primitive-vector enumeration by Gauss reduction applies unchanged with the even positive coefficient \(sN\). Equation (5) shows why that search alone supplies too few successful challenges for the stated reduction. It gives no corresponding bound on an algorithm producing larger denominators succinctly. [Planar enumeration for a prescribed auxiliary orientation](https://github.com/sashakolpakov/wimmelbilder/blob/39697bbdebe405498108f6f30e69d6328ee3c5d7/research/2026-12-12-041036-148810Z-hourly-2c764c43f150/listing-small-denominators-on-all-native-sheets-of-a-norm-conic.md)

Repeated native powers admit the same asymptotic upper bound, including points whose denominator itself gives a factor. For a primitive solution put \(d=\gcd(x,z)>0\). Since \((d,y)=1\), the equation gives \(d^2\mid sN\), hence \(d^2\mid N\) as \(s\) is squarefree and coprime to \(N\). Put \(N'=N/d^2,\ x'=x/d,\ z'=z/d\). Then
\[
                    x'^2+sN'y^2=btz'^2,\qquad (x',z')=1.
\]
Any prime dividing both \(z'\) and \(sN'\) would divide \(x'\). Thus all norms on the right are coprime to the conductor of \(O'=\mathbb Z[\sqrt{-sN'}]\) and to its ramified primes. Since \((x',y)=1\), the same local factorization applies in \(O'\), giving an ideal \(I\) of norm \(|z'|\le Z/d\). For fixed \(b,d\), orientation over \(b\), and \(I\), the class of the prime over \(t\) is specified.

In this smaller order the prime ideal over \(t\) need not be canonical. To bound its multiplicity, choose an integral invertible ideal \(J\) in the inverse of its specified class. For each such prime ideal \(P\), the equality \(JP=(\beta)\) gives a vector of the lattice \(J\) of squared length \(\operatorname{Nm}(J)t\). This vector is primitive in \(J\): \(\beta\in kJ\) for \(k>1\) would imply \(P\subseteq kO'\), contrary to its prime index. Distinct prime ideals give disjoint choices of vectors. The covolume of \(J\) in the complex plane is \(\operatorname{Nm}(J)\sqrt{sN'}\). A disk of radius \(R\) contains \(O(1+R^2/\det J)\) primitive lattice vectors. If the disk contains no two independent vectors there are at most two. Otherwise a Gauss-reduced basis has both successive minima at most \(R\); counting in parallel lines in that basis gives the displayed bound. Taking \(R^2=2T\operatorname{Nm}(J)\) gives \(O(1+d)\) possibilities.

For each \(d\le Z\) at most \((Z/d)(1+\log Z)\) ideals \(I\) need counting, since their norms are prime to the conductor. The loss \(O(1+d)\) therefore cancels the decrease in the possible denominator. There are at most \(\tau(N)\) choices of \(d\). On the full domain of the challenge the probability of any point with \(|z|\le Z\) is consequently
\[
             O\!\left(\frac{2^w\tau(N)Z(1+\log Z)}{m-2^w}\right).
\]
Since \(2^w\le\tau(N)=N^{o(1)}\), at \(Z=N^{1/4}e^{O(Q_N)}\) the upper bound is \(N^{-1/4+o(1)}\) uniformly in the input, without a squarefree hypothesis. The passage to the smaller order is a counting proof and requires no acquisition of \(d\) or of the hidden conductor.

In fact the scale of the least denominator is determined up to subpolynomial factors under (1). For every feasible pair choose any half of \([BP_t]\) and its integral reduced representative of norm \(A_0\le\sqrt{4sN/3}\). A generator of its square times \(\overline{BP_t}\) has norm \(A_0^2bt\). Its two coordinates and \(A_0\) give an integral point, and dividing their common content can only lower the denominator. This existence argument also works for nonunit \(A_0\). Conversely, taking \(Z=N^{1/2-\epsilon}\) above shows that for every fixed \(\epsilon>0\) the fraction with least denominator at most \(Z\) is \(O(N^{-\epsilon+o(1)})\). Thus even algorithms seeking just one unspecified rational point typically need a denominator of almost \(\sqrt N\) in numerical size. Writing such a denominator costs only \(O(\log N)\) bits.

The direct sampler applies bounded rational reconstruction to the public square-root challenge, as proposed by the collaborating researcher. The separate ideal construction uses that researcher's shared-prime translation and the archived protected class-square source. With one fixed residue class and equal-mass restarts, their public pair laws agree. The ideal construction additionally supplies an oriented class half and an explicit conic witness. An unconditional root or conic-point algorithm with the stated average success and bit cost remains open.
