# Full first residues and conditional second-site reports at a common rank

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge4\) be composite. Use the same uniform real rank for the divisor gaps at the address \(nm-1\) on the two moduli \(nm,3nm\), for every written pad \(m\). Assume each pad preserves the least prime of \(n\). Powers of \(n\), the unit pad and supplied primes exceeding \(\sqrt n\) satisfy this condition. An exact sampler returns **all the full first-site residues**, then every requested second-site interval label. The second intervals may be chosen after seeing the full first vector. The expected bit cost is polynomial in the aggregate binary input length and the number of written endpoints. The same cost holds when a compatible first vector is prescribed, regardless of its probability. The previous two-residue construction treated a single modular pair. [Exact residues at a common quantile](https://github.com/sashakolpakov/wimmelbilder/blob/ef7d6318720ca8a8f4f94c015180099ab97dd62e/research/2026-12-12-152125-901435Z-hourly-ab2df0cdd051/exact-residues-of-two-divisor-gap-sites-at-a-common-quantile.md).

## The physical coordinates

First suppose \((n,6)=1\). Put \(p=\min\{d>1:d\mid n\}\), \(q=n/p\), \(s=(p-1)/2\). For each admissible \(m\), the left endpoints of the gaps are \(mq,3mq\) and their common right endpoint is \(mn\). Indeed the least divisor of \(3nm\) strictly larger than 3 is \(p\). Write \(U\) for the common rank. The residues of the two integer sites are exactly
\[
     \lfloor m x\rfloor,\quad \lfloor m y\rfloor,\qquad
     x=\{sV\},\quad y=\{(s-1)V\},\quad V=\{2qU\}.                \tag{1}
\]
Braces denote fractional part. The coordinate \(V\) is uniform on the circle. In particular all the first residues come from one uniform \(x\), even when the pads repeat or share divisors. To generate them draw a uniform integer \(K\) below \(M=\operatorname{lcm}_j m_j\) and take \(\lfloor m_jK/M\rfloor\). A specified vector \(r_j\) with \(0\le r_j<m_j\) leaves \(x\) uniform on the half-open interval
\[
       I=[a,b)=\bigcap_j [r_j/m_j,(r_j+1)/m_j).
\]
A vector with \(a\ge b\) is impossible. The sampler may start directly from any nonempty \(I\). It can also reveal successive first pads chosen from earlier first outputs by sampling the next floor conditional on the current \(I\) and intersecting afterwards. The rational grid with denominator \(\operatorname{lcm}(\operatorname{den}(a),\operatorname{den}(b),m_j)\) performs each update.

Conditional on \(x\), the possible \(V\)'s are \((x+j)/s\), \(0\le j<s\), with equal probabilities. Hence \(y\) is uniform on the \(s\) points
\[
           (i+\phi)/s,\qquad 0\le i<s,\qquad \phi=\{(s-1)x\}.
\]
At \(0\le t\le1\) write \(u=\{st\}\). Exactly \(\lfloor st\rfloor+\mathbf1_{\phi<u}\) of these points are below \(t\). This gives the conditional CDF at a known \(p\) without enumerating the grid. With \(G_u(z)=u\lfloor z\rfloor+\min(\{z\},u)\) one has
\[
 F_I(t)=\Pr(y<t\mid x\in I)=
 \frac1s\left(\lfloor st\rfloor+
 \frac{G_u((s-1)b)-G_u((s-1)a)}{(s-1)(b-a)}\right).             \tag{2}
\]
Here \(G_u(z)\) integrates \(\mathbf1_{\{z\}<u}\) on the positive real line. Its difference from \(uz\) lies between zero and \(u(1-u)\). Consequently
\[
        |F_I(t)-t|\le
        \min\left\{\frac1s,\frac{1}{4s(s-1)(b-a)}\right\}.       \tag{3}
\]
These rational formulas include \(t=0,1\) and cuts on the physical lattice. They hold without restrictions on the width of the first fiber. In particular the exact conditional calculation uses only elementary integer arithmetic after learning the least prime.

## One ticket for all second reports

Each canonical interval condition on \(\lfloor my\rfloor\) has rational endpoints on the \(y\) axis. Include both ends for each interval, splitting wrapping intervals at zero. After the first outputs are fixed, let \(t_1<\cdots<t_B\) be the distinct internal endpoints. More generally any such list of rational cuts is allowed. The containing bin of \(y\) determines all second labels, with any written grouping. Draw one independent uniform ticket \(T\). The desired bin is determined by the list \(F_I(t_j)\), using the **same** \(T\) for every comparison. Counting cuts against \(T\) itself gives a reference bin.

Try dyadic heights \(R=4,8,\ldots\), testing the as-yet untested integers through \(\min(R,\lfloor\sqrt n\rfloor)\) for divisibility into \(n\). Divisors 2 and 3 were already excluded. If a divisor appears, the first is \(p\). Use (2) to finish the original ticket at its exact boundaries. Otherwise \(p>R\), so (3) bounds every displacement by \(2/(R-1)\). Stop with the reference bin if the retained ticket enclosure is farther than this from every \(t_j\). On a composite the scan ends by the first height reaching \(\lfloor\sqrt n\rfloor\). The ordered scan ensures an exact bin even on inputs with three or more prime factors or with repeated factors.

For an explicit precision rule start with \(b_0=\operatorname{bitlen}(n)+\operatorname{bitlen}(B+1)+8\) ticket bits. If the scan reaches \(R\ge8\), a reference endpoint was within \(2/(R/2-1)+2^{-b_0}\) of the original uniform ticket at the preceding stage. Conditional on the entire first transcript, this has probability at most the minimum of 1 and twice \(B\) times that width. Multiplying by the \(O(R)\) divisions at each stage and summing costs \(O((1+B)\log(2n))\) expected divisions. Sorting, forming (2), and the stage comparisons take polynomial additional bit work in the stated input length. At exact boundaries use further ticket bits if necessary. The probability of still being ambiguous at precision \(b\) is at most \(2B\,2^{-b}\) on the original independent ticket, which also pays for refinement on a selected repair branch. An empty cut list returns immediately.

There is no dependence on the number of possible first residue vectors in this work bound. Given a fixed first vector the second cuts may have any polynomially computed positions, including cuts with very small spacing. The cost charges the total explicit second cut inventory after the first vector is known. Adaptive second queries that successively refine the same latent rank can create exponentially many candidate cut positions across their branches. A fresh independent second draw would change their joint law.

When 2 or 3 divides \(n\), there is a direct stronger output. The least prime \(p\) is known. For each preserving pad, obtain the second lower endpoint \(l_m=3nm/e_m\) by finding the first divisor \(e_m\ge4\) of \(3nm\); it is at most 9 since 6 or 9 divides \(3nm\). The first coordinate is still \(x=\{(n-n/p)U\}\). Conditional on \(x\in I\), sample \(U=(J+x)/(n-n/p)\) with \(J\) uniform on its full integer range and \(x\) uniform on \(I\), independently. Every second residue comes from the literal site \(l_m+\lfloor(nm-l_m)U\rfloor\). For fixed \(J\), its breakpoints in \(x\) have denominator dividing \(nm-l_m\). Using a common multiple of the endpoint denominators of \(I\) and of these rates samples all the exact floors, in polynomial bit work.

## Finite checks and scope

The standard-library implementation takes the native integer, the pads, a first-dependent cut rule and optionally a prescribed first vector. Its two deterministic suites run with Python's \(\texttt{-B}\) option. On six odd native composites including \(125\) and \(245\), a separate partition of the original rank at its actual site boundaries checked 10,616 conditional CDF values in 292 feasible first vectors. Three inconsistent vectors were rejected, including two whose closed intervals only touch. A further 240 seeded tickets agreed with that native reference at first-dependent cuts, all on the exact-repair branch. On one 239-bit balanced input, 32 fresh first vectors and one prescribed vector of probability \(n^{-2}\) used pads \(n,n^2,n\). All 33 decisions used public ticket clearance; together they performed 1,660 trial divisions and found no divisor. Given the grading prime, direct clipped lengths on its physical phase grid confirmed the selected bin for every retained ticket. On eight separate inputs divisible by 2 or 3, 121 positive joint atoms agreed with complete common-rank enumeration, and 64 seeded draws exercised the small-prime path.

The sampler supplies full numerical first residues at binary moduli and a simultaneous written coarse observation of the second coordinate. Supplying all second residues by listing every threshold can cost as much as the numerical pad. For a union of \(h\) canonical intervals the conditional probability differs from its length by at most \(2h/s\), uniformly over every compatible first vector. Thus exposing an extremely rare first vector alone does not make a small second interval panel strongly biased when the least prime is large.
