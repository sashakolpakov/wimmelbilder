# Factor-or-clear certificates for translated quadratic exponent modes

Alexander Kolpakov — Thanksgiving 2026

Let \(n\) be an odd composite integer, \(a\) a supplied unit modulo \(n\), and \(B=(\mathbb Z/n)[w]/(w^2-a)\), with \(\bar w=-w\). For a prime \(r\mid n\), write \(\Lambda_r\subseteq\mathbb Z^2\) for the exponent pairs \((s,t)\) for which \(z^s\bar z^t=1\) for every unit of \(B/rB\). Given two lists of integer vectors \(A,B_0\), one can either return a proper divisor of \(n\) or **certify that no nonzero difference in \(A-B_0\) belongs to any \(\Lambda_r\)**. The expected work is quasi-linear in the combined list length, times a polynomial in the bit lengths of the integers. The certificate is verifiable at the same cost. Neither the factorization nor the quadratic splitting types are inputs. An arbitrary public translation can be included in either list.

This operation gives a square-root cost for an entire affine interval. It also bounds native mass for a broad directed Fourier spectrum uniformly over its translations, and gives a birthday bound for independently sampled parts of a spectrum.

## Two groups and a certificate

Put \(\chi_r=(a/r)\). At an inert prime, \(B/rB=\mathbb F_{r^2}\) and conjugation is the \(r\)-power map. At a split prime the algebra is \(\mathbb F_r\times\mathbb F_r\) with conjugation interchanging coordinates. Thus
\[
 \Lambda_r=\{(s,t):r^2-1\mid s+rt\}\quad(\chi_r=-1),
 \qquad \Lambda_r=(r-1)\mathbb Z^2\quad(\chi_r=1).
\]
Membership always implies \(r-1\mid s+t\). On \(s+t=0\) it is equivalent to \(r-\chi_r\mid s\). The scalar group at \(r\) is cyclic of order \(r-1\); the norm-one group is cyclic of order \(r-\chi_r\). Generate a scalar base by sampling a uniform residue conditional on being a unit. Generate an independent norm-one base \(b=u/\bar u\) from a uniform norm-unit \(u\in B\). At each native prime the latter map is onto with equal fibers, since its kernel consists of the scalar units. Both bases are uniform in their respective local groups, independently across distinct primes by CRT, including when \(n\) has repeated prime factors. The expected number of proposals is polynomial in \(\log n\). For instance, ordering the distinct prime divisors bounds \(\prod_{r\mid n}(1-1/r)\) below by \(1/(1+\log_2 n)\), and the local quadratic unit density is at least \((1-1/r)^2\). Perfect powers can first be split by integer roots.

For a vector \(v=(s,t)\) use the keys \(e(v)=s+t\) and \(s(v)=s\). Compare the distinct integer keys \(i\) in the first list and \(j\) in the second list.

* For every \(e\)-key pair with \(i\ne j\) compare the powers \(z^i,z^j\) of the scalar base.
* For each common \(e\)-key, compare the powers \(b^i,b^j\) of the norm-one base for unequal first-coordinate keys \(i,j\) within that group. Equal first coordinates here describe exactly equal vectors.

Negative powers use the inverse of a unit. A prime \(r\mid n\) divides the norm of the difference of two norm-one powers exactly when the powers agree locally. At a split prime their reductions have the form \((v,v^{-1})\), so equality in either projection forces equality in both. For scalar powers the norm is simply the square of the scalar difference. A unit norm certifies inequality at every native prime. If all prescribed comparisons have unit norm, the preceding divisibility implications exclude every nonzero native difference. The bases themselves are a certificate: the verifier checks that the scalar base is a unit and the other has norm one, and recomputes the block gcds. They need not be certified generators to prove clearance.

**Batching unequal keys.** At each node bisect the sorted union of distinct key values by rank. Compare the two cross rectangles between the lists' lower and upper halves, then recurse on the matching halves. Every unequal key pair occurs exactly at its first separating node; equal integer keys never enter a rectangle. For one rectangle \(I\times J\) form the monic polynomial \(\prod_{i\in I}(X-z^i)\) and evaluate it simultaneously at the \(z^j,\ j\in J\), using the appropriate base \(z\). For each value compute the gcd of its norm with \(n\). The norm is multiplicative. A gcd strictly between 1 and \(n\) already solves the problem. At gcd \(n\) inspect the single selected column explicitly to obtain either a proper gcd or a leaf of gcd \(n\) with \(h=|i-j|>0\). This inspection costs at most the size of the first list, and the trial stops at that leaf. A product and monic remainder tree uses \(\widetilde O(|I|+|J|)\) ring operations, including over prime powers and with repeated evaluation points. Each level has total list size \(O(|A|+|B_0|)\), and the total sizes of the equal-key groups obey the same bound. This is the usual fast multipoint method behind geometric interval products. [Bostan and Yurkevich, *Fast Computation of the N-th Term of a q-Holonomic Sequence and Applications*](https://arxiv.org/abs/2012.08656)

**Whole-gcd leaves and termination.** Fix any prime \(r\mid n\) and a distinct prime \(r'\mid n\), after the perfect-power test. Independently of which leaf will be chosen, with inverse-polynomial probability both bases generate their respective local groups at \(r\). Indeed, the generator fraction in a cyclic group of order \(m\) is \(\prod_{\ell\mid m}(1-1/\ell)\ge 1/(1+\log_2 m)\). Conditional on this event a whole-gcd leaf implies that the corresponding group order at \(r\) divides \(h\).

Use a fresh Haar base \(y\) in that same group, write \(h=2^u h_0\) with \(h_0\) odd, and test the gcd of \(n\) with both coefficients of \(y^{2^j h_0}-1\) for \(0\le j\le u\). At \(r\) the first index of equality has largest atom at most \(1/2\), because the local group is cyclic of even order and its odd part is killed. The first index at \(r'\), with infinity allowed, is independent. With probability at least \(1/2\) the two indices differ and one of the tests gives a proper divisor. This argument only uses reductions at the two primes and includes intermediate valuations at higher prime powers. If the fresh ladder yields no factor, discard the trial. Every trial therefore has inverse-polynomial probability of a factor or a rigorous clearance, without any promise about the lists. Including binary powering gives the claimed expected bit complexity.

## Affine intervals and directed Fourier spectra

For \(m(k)=o+kv\) on \(H\) consecutive integers, write an index as \(i+bj\) with \(b=\lceil\sqrt H\rceil\). The full blocks are one difference of two lists of length \(O(b)\); the final partial block has at most \(b\) entries and can be tested separately. This gives exact clearance for the original interval or a factor in \(\widetilde O(1+\sqrt H)\operatorname{poly}(\mathrm{bits})\) expected work.

For a nonzero direction \(v=(u,v_2)\), let \(M_r\) be its order in \(\mathbb Z^2/\Lambda_r\). Explicitly,
\[
 M_r=(r^2-1)/\gcd(r^2-1,u+rv_2)\quad(\chi_r=-1),\qquad
 M_r=(r-1)/\gcd(r-1,u,v_2)\quad(\chi_r=1).
\]
Run the interval search on the positive multiples \(v,2v,\ldots,Hv\). Clearance proves \(M_r>H\) simultaneously for all \(r\mid n\). For any offset, native membership of \(o+Kv\) requires \(K\) to lie in one class modulo \(M_r\), or is impossible. If \(K\) is uniform on \(D\) consecutive indices, its native mass on clearance is at most \(1/(H+1)+1/D\). More generally a unimodal integer law with largest atom \(\mu\) gives \(1/(H+1)+\mu\). To see this, write its mass function as an integral of indicators of interval superlevel sets. In any such interval the class count differs from length divided by \(M_r\) by at most one, and the integration range has length \(\mu\). These bounds remain valid after any number of independent direction switches, by conditioning on all other increments. Dependence of the offset or other increments on \(K\) requires a new bound.

In particular, let \(K\sim\operatorname{Binomial}(d,1/2)\), with binary \(d\), and suppose \(\Pr[0\ne o+Kv\in\Lambda_r]\ge\eta>0\) at some prime \(r\mid n\) in the single translated line. The largest atom is at most \(C/\sqrt{d+1}\) for an absolute effective \(C\). If that upper bound is at most \(\eta/2\), the positive-multiple interval of length \(\lceil2/\eta\rceil\) cannot clear. Otherwise \(d+1=O(\eta^{-2})\). A centered interval of \(O(1+\sqrt{d\log(4/\eta)})\) indices omits less than \(\eta\) by the binomial tail bound, and must contain a nonzero universal mode. Search the translated interval. Either case costs \(\widetilde O(1+\eta^{-1/2})\operatorname{poly}(\mathrm{bits})\) expected work. A zero direction is handled by comparing the single offset to the zero vector. A walk with steps \(+v,-v\) uses the stride \(2v\) and adjusted offset. This criterion places no restriction on the height of an offset beyond charging its bit length.

## A birthday bound for two sampled parts

Let the physical mode be \(o+X+Y\), where \(X,Y\) are independent integer-vector samplers of charged cost. Suppose some prime \(r\mid n\) has
\[
 \delta=\Pr[\,0\ne o+X+Y\in\Lambda_r\,]\ge\eta.
\]
Assume for a fixed constant \(C\) that the ordinary integer self-collision probabilities \(\Pr[X=X']\) and \(\Pr[Y=Y']\) are at most \(C\eta\) for independent copies. Either guard can be proved on the public integer law without seeing the quotient. An independent component with at least \(\lceil1/(C\eta)\rceil\) equiprobable distinct integer vectors suffices, since adding independent noise cannot increase the largest atom.

Take fresh lists of \(N=\lceil\eta^{-1/2}\rceil\) records per stream and test three families: the shifted cross sum, the differences of two independent \(X\) lists, and the differences of two independent \(Y\) lists. Each has the near-linear factor-or-clear search above. To bound the hit probability, let \(c_X=\Pr[X-X'\in\Lambda_r]\), and similarly for \(Y\). Each quotient atom is at most \(\sqrt{c_X}\) or \(\sqrt{c_Y}\) by squaring its mass. If \(c_X>2(C+1)\eta\), the nonzero self-difference probability is at least \(c_X/2\); apply the following estimate to the two \(X\) lists, and likewise for \(Y\). Otherwise both quotient maxima are \(O_C(\sqrt\eta)\), and apply it to the original shifted family.

For one of these comparisons let \(d_0\) denote its nonzero hit probability, \(b_1,b_2\) the two largest quotient atoms, and \(Z\) the count of hits. Independence of disjoint pairs and conditioning on a shared index give
\[
 \mathbb EZ=N^2d_0,\qquad
 \mathbb EZ^2\le N^4d_0^2+N^2d_0+N^3d_0(b_1+b_2).
\]
In the self case \(b_1+b_2=O(\sqrt{d_0})\); in the shifted case the same holds because \(d_0\ge\eta\). Cauchy–Schwarz therefore gives \(\Pr[Z>0]\gg_C1\). A batch with a true nonzero hit must return a verified factor. Repeating costs \(\widetilde O_C(1+\eta^{-1/2})\) expected draws and list work times the charged bit costs. One sampled offset independent of the parts may be fixed when its own density promise holds. A blind promise on an average over rare offset choices carries its own sampling price.

For comparison, a sample-only source with \(X=0\) and \(Y\) equal to a fixed useful vector with probability \(\eta\) and zero otherwise can require \(\Omega(1/\eta)\) draws just to see that vector. The theorem uses the stated integer-diffusion guard. The input-dependent problem is to obtain large native nonzero mass from public exponent choices on every integer. The certificates and upper bounds above can be computed without assuming such mass. [Earlier local lattice and geometric-product calculation](https://github.com/sashakolpakov/wimmelbilder/blob/706bd51dde364afb81726a3f3ea3c2567434de56/research/2026-12-12-225258-373511Z-hourly-27812e5140b9/exponent-lattices-of-shifted-quadratic-units-and-divisor-windows.md)

## Finite controls

A first registered search graded 65 two-list fixtures on \(35,77,143,175,455\). Every one of the 58 fixtures with a genuine nonzero native difference returned a verified divisor. Six further fixtures split incidentally, and the identical-vector control produced no divisor. Explicit rectangle enumeration accounted for all 3,227 distinct projected key pairs exactly once within their respective comparisons. At \(n=77,\ a=2\) the scalar exponent 30 and the anti-diagonal exponent 12 both reached a whole-modulus leaf and a later fresh ladder split the modulus.

A second registered run used the portable factor-or-clear routine and independently verified the returned bases by direct computation of every cross difference. It returned 56 direct divisors, seven ladder divisors and three clearances across 66 fixtures, requiring 69 trials in total. The nonempty clearance for \((1,0)-(0,0)\) at \(n=77\) used scalar base 73 and norm-one base \(25+68w\). A \(128\)-by-\(128\) comparison returned 11 at \(n=143\). A separate exact census of two three-faced dice projected modulo 3 checked the shared-index second-moment inequality on 8,192 ordered dice-and-offset records across two offsets, counting 663,552 two-by-two tuples with multiplicity. These tests exercise arithmetic and certificates on specified inputs; the asymptotic work estimates follow from the proofs.
