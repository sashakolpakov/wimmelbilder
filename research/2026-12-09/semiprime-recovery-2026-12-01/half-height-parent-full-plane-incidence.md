# Square relations in all short vectors of the masked binary planes

Let \(N=pq\) for distinct primes \(p,q\ge5\), \(n=\log N\), and \(Q=n^{1/4}(\log n)^{3/4}\). In the [half-height root source](unconditional-half-height-three-square-root-source.md), each raw masked-parent trial either fails or produces a positive integral binary Gram matrix \(G\) of determinant \(s=2N\) or \(6N\). For every vector \(v=(i,j)\) in this plane the private root is
\[
 r(v)=(Li+Tj)/h\bmod N,\qquad r(v)^2=-d(v)\bmod N,\qquad d(v)=v^{\mathsf T}Gv .
\]
All the vectors from a given plane use the same private mask. Fresh parent proposals use independent masks and prime draws. The following bound covers correlations among vectors in the same plane.

Fix a constant \(C\), and take at most \(m\le e^{CQ}\) raw parent trials. Include every nonzero vector of squared length at most \(Y_s=K\sqrt{s}\), \(1\le K\le e^{CQ}\), from each acquired plane. For sufficiently large \(N\), except on an event of probability
\[
 \exp[-\Omega_C(\sqrt{n\log n})],
\]
every primitive ray in all these menus has a prime occurring to odd exponent in its norm and absent from the norms of all other primitive rays. A ray identifies \(v\) and \(-v\) in one trial. Rays in different trials are kept distinct. As a result, every integer-square comparison of products of legal signed labels \(-d(v)\) using the displayed roots gives a global sign. This includes selection after inspection of all the menus and arbitrary repetitions or integer multiples in them.

The estimate concerns the norm relations in these planes. It does not bound comparisons involving child planes, deliberately coupled new planes, or arbitrarily tall vectors, whose coordinates may still be cheap to write. The proof adapts the earlier [shared-prime estimate for stationary real forms](stationary-burn-and-two-level-support-2026-12-03/evidence/6f98bbaf6fe9-stationary-side-shared-large-prime-tail.md) and its [conclusion for proportional rows](stationary-burn-and-two-level-support-2026-12-03/evidence/2a3470c8550b-conditional-side-packet-private-pivot-full-kernel.md). The source law, bounded positive Gram regions and counts below concern the actual imaginary quadratic parent.

## Probability of an individual class or value

In one raw trial, the probability of any specified proper form class for a specified helper is \(O(s^{-1/2})\), including the chance that the trial fails. Here and below a class event means that a parent was actually produced. To see this, fix \(s\) and the first factor \(\ell\), which is 1 or a known split prime coprime to \(4s\). Put \(M=4s\), \(U=(\mathbb Z/M)^\times\), \(X=2^{\lceil\log_2(24N)\rceil^3}\). Averaging the mask gives each second prime candidate \(P\) probability at most \(2M/(X|U^2|)=O(1/X)\). The constant is uniform since \(M\) has at most four distinct prime factors and bounded 2-part. For each of at most two orientations at \(\ell\), one of the prime ideals above \(P\) must belong to a specified ordinary ideal class for the product to give the desired parent. Imposing primality or selecting an orientation only decreases the upper count.

Every ordinary ideal class of the maximal order of discriminant \(-4s\) has \(O(X/\sqrt{s})\) integral ideals of norm at most \(X\). With an integral inverse-class ideal \(J\), count lattice points of \(J/\sqrt{\operatorname{Nm}J}\) in a disk of radius \(\sqrt X\). Its area per lattice point is \(\sqrt s\), its minimum length is at least one, and a reduced cell has diameter \(O(\sqrt s)\). Enlarging the disk by this diameter proves the claim since \(X\ge s\). This proves the raw probability bound even with deterministic CRT orientations. The [sharper relative genus law](masked-parent-genus-distribution.md) is available for independent fair orientations.

A class representing a positive integer \(d\) corresponds, up to one fixed inverse convention, to an integral ideal of norm \(d\): for a form ideal \(I\), the vector corresponds to \(z\in I\) with \(\operatorname{Nm}(z)=d\operatorname{Nm}(I)\), giving the ideal \((z)I^{-1}\). At most \(\tau(d)\) integral ideals have norm \(d\), by the split, inert and ramified local counts. Thus the raw probability of a plane representing \(d\) is \(O(\tau(d)/\sqrt{s})\). These are unnormalized bounds, so they cover discards and repeated acquisition attempts subject to the raw budget.

## Odd prime divisors and collisions between different planes

Set \(y=\exp(\sqrt{n\log n})\) and let \(Y=K\sqrt{6N}\) be the larger cap. If \(d\) has no prime larger than \(y\) to an odd exponent then \(d=ab^2\) with \(a\) squarefree and \(y\)-smooth. By Rankin's inequality and \(\tau(ab^2)\le\tau(a)\tau(b^2)\),
\[
 \sum_{d\le Y\ \mathrm{of\ this\ kind}}\tau(d)
 \le Y^{1-\delta}\prod_{\ell\le y}(1-\ell^{-1+\delta})^{-2}
                    \sum_{b\ge1}\tau(b^2)b^{-2+2\delta},
 \qquad \delta=\frac{\log n}{4\log y},
\]
where the product is over primes. The last series is bounded for \(\delta\le1/4\). The log of the Euler product is \(O(n^{1/4}\log\log y)\) since \(y^\delta=n^{1/4}\). Meanwhile \(\delta\log Y\ge \sqrt{n\log n}/8\). The raw value bound and a union over the trials give the asserted small probability for any ray lacking a large odd-exponent divisor.

In a fresh trial the raw probability of representing any \(d\le Y\) divisible by a specified prime \(\ell\) is \(O(K(1+\log Y)/\ell)\), from \(\sum_{j\le Y/\ell}\tau(\ell j)\le2(Y/\ell)(1+\log Y)\). For independent trials, summing the products of these bounds over \(\ell>y\) and over pairs of trials costs \(O(m^2K^2(1+\log Y)^2/y)\). The same argument with \(\ell=p,q\) in a single trial bounds the additional event of a represented nonunit by \(O(mK(1+\log Y)(1/p+1/q))\).

## Collisions within one plane

For primitive vectors spanning two distinct rays, put \(d=v^2,e=w^2,g=\langle v,w\rangle\), and \(k=|\det(v,w)|\) in an integral basis of the plane. Then \(de=g^2+sk^2\), \(|g|\le Y_s\), and \(1\le k\le K\). A prime common to \(d,e\) divides \(g^2+sk^2\) to at least the second power. For each fixed \(g,k\) there are at most \(\tau(g^2+sk^2)\) ordered choices of \(d,e\). Each positive Gram matrix with these data has at most \(2\sigma_1(k)\) ambient oriented lattice classes. Its two marked vectors generate an index-\(k\) sublattice. The index-\(k\) superlattices of a rank-two lattice correspond under duality to its index-\(k\) sublattices, counted by \(\sigma_1(k)\) in Hermite normal form. The factor two allows orientation.

For \(y<\ell\le Y_s^{2/3}\), we have \(\ell>k\). If \(\ell\mid s\), there are no solutions to \(g^2=-sk^2\bmod\ell^2\) because \(s\) is squarefree. The other primes give at most two residue classes each. The number of possible \(g\) in the union is therefore \(O(Y_s/y+Y_s^{2/3})\).

Here is an elementary uniform moment bound to count the divisor weights on this set. For \(|g|\le Y_s\) write \(u=g^2+sk^2\le2Y_s^2\). At most 18 prime occurrences of \(u\) exceed \(Y_s^{1/8}\) for sufficiently large \(Y_s\). Greedily group the remaining prime occurrences until a block first exceeds \(Y_s^{1/8}\), then start another block. Each product is at most \(Y_s^{1/4}\) and there are at most 19 blocks including the final one. Submultiplicativity therefore gives
\[
 \tau(u)^2\le 2^{36}\sum_{b\mid u,\ b\le Y_s^{1/4}}\tau(b)^{38}.
\]
For any fixed \(D\), the number \(\rho(b)\) of roots of \(g^2=-D\bmod b\) is multiplicative, with \(\rho(\ell)\le2\) and \(\rho(\ell^j)\le4\ell^{\lfloor j/2\rfloor}\). For the latter, if \(\ell^j\mid D\) count multiples of \(\ell^{\lceil j/2\rceil}\). Otherwise the valuation must be even and division reduces to a unit square congruence, with at most four unit roots including at 2. Consequently \(\sum_{j\ge1}(j+1)^{38}\rho(\ell^j)/\ell^j=O(1/\ell)\) uniformly in \(D\). Summing the preceding divisor bound over \(g\) by residues for \(D=sk^2\) yields
\[
 \sum_{|g|\le Y_s}\tau(g^2+sk^2)^2
 \ll Y_s\prod_{\ell\le Y_s^{1/4}}(1+O(1/\ell))
 \ll Y_s(1+\log Y_s)^{C_1}
\]
for an absolute \(C_1\). Cauchy–Schwarz applied on the exceptional set of \(g\), the ambient class count and the raw probability per class bound the contribution of moderate primes in one trial by
\[
 K^{O(1)}(1+\log Y_s)^{O(1)}
       (y^{-1/2}+Y_s^{-1/6}).
\]

For larger primes \(\ell>Y_s^{2/3}\), write \(g^2+sk^2=b\ell^2\), so \(1\le b\le2Y_s^{2/3}\). For each nonsquare \(b\), the element \(g+\ell\sqrt b\) generates an integral ideal of norm \(sk^2\) in the maximal real quadratic order. There are at most \(\tau(sk^2)\) such ideals. Both real absolute values are at most \(3Y_s\), hence each is at least \(1/(3Y_s)\). For each ideal there are \(O(1+\log Y_s)\) generators in this range: the ratio to one generator is a unit, and consecutive distinct absolute values of real quadratic units above one differ by a factor at least \((1+\sqrt5)/2\), by integral trace and norm \(1\) or \(-1\). For square \(b\), factor \((g-\ell\sqrt b)(g+\ell\sqrt b)=-sk^2\) in the integers to get \(O(\tau(sk^2))\) possibilities. The set of possible \(g\) for all these primes has size \(O(Y_s^{2/3}\tau(sk^2)(1+\log Y_s))\). Since \(s\) has at most four prime factors, \(\tau(sk^2)\le 16\tau(k^2)\le 16 k^2\). Using the same moment and class bound gives \(K^{O(1)}(1+\log Y_s)^{O(1)}Y_s^{-1/6}\). The sum over trials and both prime ranges has the asserted decay.

## Readout scope

Outside the counted events, odd valuation at a prime unique to each primitive ray forces every multiplicative integer-square relation to have even total multiplicity on each ray. Replacing \(v\) by \(av\) multiplies its norm by \(a^2\) and its stored root by the same integer \(a\). Hence, for legal unit rows, the comparison between the product of stored roots and the integer square root has just one common sign modulo \(p,q\). This reasoning covers full relations using multiple rows in each plane. No incidence estimates for the ternary coordinates or the smaller-modulus conics are used here.

## The exactly uniform three-square source

The same estimate applies when the trial instead acquires a signed, ordered \(W\in\mathbb Z^3\) uniformly from \(W^2=s\) by the [reduced-ideal sampler](uniform-ternary-shell-via-reduced-ideals.md), and uses the entire short-vector menu in \(W^\perp\). To see the required raw class bound, fix any oriented binary lattice \(K_0\) occurring as such a complement. Each primitive normal, together with an oriented identification \(K_0\simeq W^\perp\), corresponds to gluing \(K_0\perp\langle s\rangle\) to an integral unimodular ternary lattice and identifying that lattice with oriented \(\mathbb Z^3\). Explicitly the glued lattice modulo the direct sum is the graph of an anti-isometry of the two discriminant pairings. The graph projects injectively to each group by primitivity of both direct summands. Its order \(s\) follows from the determinants, so both projections are isomorphisms. Conversely each such graph gives an integral positive unimodular lattice, necessarily isometric to \(\mathbb Z^3\).

The two discriminant groups are cyclic of squarefree order \(s\). When one anti-isometry exists their number is \(\#\{u\bmod s:u^2=1\}=2^{\omega_{\rm odd}(s)}\le8\). Each gluing has 24 oriented identifications with \(\mathbb Z^3\), and each \(W\) counted has exactly two oriented identifications of its plane with \(K_0\), from the units \(\pm1\) of the order of discriminant \(-4s\). Thus each occurring proper class has \(12\cdot2^{\omega_{\rm odd}(s)}\) signed, ordered normals. On the uniform shell of size \(12h_s\) its probability is \(2^{\omega_{\rm odd}(s)}/h_s\), where \(h_s\) is the class number.

The sampler's one canonical-ideal trial has acceptance \(h_s/((k_0+1)Y_0)\), with \(Y_0\ge\sqrt{4s}\). Its independent seed trial only decreases the joint mass. Multiplying gives a raw probability at most \(8/((k_0+1)Y_0)\) per proper class. This is precisely the class bound used above. The root map on \(W^\perp\) is linear and homogeneous, by the defining cross-product identity. Accordingly the proportional-ray conclusion applies as well. Time-limited independent raw attempts include all discarded seed and ideal proposals in their budget.

## Products with overlapping sets of parent trials

The same exponentially small bound holds for some substantially correlated choices of planes. Use the fair-CRT masked parent and work at a common helper \(s\). Index the successful parent draws at this helper in order, allowing at most \(m\le e^{CQ}\) raw attempts. Write \(J_i=(L_i,-T_i+\sqrt{-s})\), with norm \(L_i\equiv-h_i^2\bmod N\). Fix in advance a family of at most \(e^{CQ}\) **distinct nonempty subsets** of the parent indices. Ignore sets that use an index never obtained. For every other set \(S\) form
\[
 J_S=\prod_{i\in S}J_i,\qquad L_S=\operatorname{Nm}(J_S).
\]
Take the full plane of this ideal with norm \(d_S(z)=\operatorname{Nm}(z)/L_S\) for \(z\in J_S\), up to the same squared-length cap \(K\sqrt{s}\). For \(z=a+b\sqrt{-s}\), its root \(a/\prod_{i\in S}h_i\bmod N\) squares to \((-1)^{|S|}d_S(z)\). Indeed \(a^2=\operatorname{Nm}(z)\bmod N\). This works even if the product ideal is imprimitive as an integer sublattice of the order. Its normalized norm form still has determinant \(s\). Ideal products, lattice bases and roots can be obtained by integer arithmetic with bit lengths polynomial in \(n\) and the number of indices in the product. The incidence assertion gives the reader all eligible vectors even if enumeration would exceed a particular implementation's budget.

To prove it, set \(T_n=\sqrt{n\log n}\) and fix sufficiently small absolute \(\epsilon>0\). If \(h_s<\sqrt s\,e^{-\epsilon T_n}\), the chance of even one accepted parent at this helper within the raw budget is \(O(mh_s/\sqrt s)\) by the class-by-class raw count. Otherwise a uniform member of any genus has probability at most \(8e^{\epsilon T_n}/\sqrt s\) per proper class. Consider the uncensored independent parent stream. Condition on which raw attempts at this helper yielded parents, before any further tests or stopping. The class marks on those successes are independent with the [fair-orientation genus law](masked-parent-genus-distribution.md). Their joint law differs from that of independent uniform classes on their parent genus by total variation \(O(m e^{-c_0 n^{3/2}})\).

Write each reference parent class as \(C_0 X_i\) for a fixed representative \(C_0\) and independent uniform \(X_i\in H^2\), where \(H\) is the ordinary class group. Each subset product is uniform on its respective genus. For two different nonempty subsets the two indicator rows have a two-column minor of determinant \(1\) or \(-1\). In the nested case choose one common column and one in the difference. In the non-nested case choose one column from each difference. Hence the homomorphism from the independent group coordinates to both products is onto \(H^2\times H^2\) after removing the fixed coset translations. The two output classes are independent even when the sets overlap. Mutual independence over all products is unnecessary.

The single-plane estimates for smooth norms and within-plane coincidences use only the individual class bound, now with loss \(O(e^{\epsilon T_n})\). Sharing a prime between two planes uses their joint class law, now with loss \(O(e^{2\epsilon T_n})\). The bounds above have absolute positive savings in units of \(T_n\), so taking \(\epsilon\) smaller than half the smallest such saving and summing over the prescribed family leaves \(\exp[-\Omega_C(T_n)]\). The same bound covers any subsequent selection among the available vectors since the event was counted in the full uncensored library. The table of roots above is homogeneous on each ray. When every ray occurs to even parity, the signs \((-1)^{|S|}\) contribute at most a single global sign to the modular comparison.

In particular the family may contain **all** nonempty subsets of \(r=O(Q)\) fresh parents at the same helper. This allows retrospective selection over all \(2^r-1\) products and all their bounded vectors. The statement does not allow arbitrary new class-dependent supports or parent reindexing beyond a family whose full set of possibilities is covered by this count.

The [exact public ideal twist](exact-masked-genus-by-norm-one-ideal-twists.md) also gives this result without a prime equidistribution error. Independently twist each original parent using its own canonical ideal trial at the same helper. Each accepted proper class is now exactly uniform on the parent genus. At a helper with small \(h_s\), raw acceptance is at most the independent class-trial acceptance \(h_s/((k_0+1)Y_0)\), with \(Y_0\ge\sqrt{4s}\). The same small-class-number bound follows. At every prime dividing \(N\), the fractional ideal obtained by twisting coincides locally with its original integral parent ideal and has the same norm \(L_i\). Thus in a product of twisted ideals the rational coefficients of \(z=a+b\sqrt{-s}\) have reduced denominators prime to \(N\), and the same modular-root formula applies. Subset products in this variant use fresh protected parent masks. Repeated twists of a single parent have a shared mask.

### Allowing every parent, its inverse, or its omission

The result extends to signed words \(e=(e_1,\ldots,e_r)\in\{-1,0,1\}^r\setminus\{0\}\). Set \(J_e=\prod J_i^{e_i}, L_e=\prod L_i^{e_i}, h_e=\prod h_i^{e_i}\bmod N\). These fractional ideals have unit denominators at the input primes. Their local norm identities and linear root maps use the rational unit \(L_e\equiv(-1)^{\sum e_i}h_e^2\bmod N\). Identify one representative from each pair \(e,-e\): the map \(z\mapsto\bar z/L_e\) is an isometry \(J_e\to J_{-e}\) for their normalized norms. The corresponding roots differ by the fixed global sign \((-1)^{\sum e_i}\). Including both words therefore adds only known copies.

Put \(D=H^2\). Each word gives a uniform reference class in its genus since some entry is \(1\) or \(-1\). For any two different remaining words, two columns of their exponent matrix have nonzero determinant of magnitude \(1\) or \(2\). Condition on the other independent \(D\)-coordinates. In the first case their images are uniform on \(D^2\). In the second case the integral two-column matrix has Smith invariants \(1,2\). The image in \(D^2\) has index \(|D[2]|\le |H[2]|\le8\), by genus theory for discriminant \(-4s\). The probability of each output pair is at most \(8/|D|^2\). The cross-plane estimates need only this upper bound. All the signed words may consequently be included for \(r=O(Q)\). Their total number \(3^r-1\) fits the same size budget, and any relation made solely from inverse-word copies compares by a global sign.
