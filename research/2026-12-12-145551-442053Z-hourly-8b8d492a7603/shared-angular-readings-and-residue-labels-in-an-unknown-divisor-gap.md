# Shared angular readings and a binary residue label in an unknown divisor gap

Alexander Kolpakov — Thanksgiving 2026

Fix an integer \(N\ge3\) and a public integer \(1\le t<N\). Let \(d\le t<e\) be its consecutive positive divisors and put \(g=e-d\). An experiment chooses one integer \(X\) uniformly in \([d,e)\). We show how to return several angular bins of this **same** integer with their independent random multipliers, without knowing the factors of \(N\). At a balanced address \(t\asymp\sqrt N\) one can additionally return the complete integer \(X\bmod m\) for any supplied \(m\le N^{1/4}\), in expected polynomial bit work at fixed angular dimension. The modulus \(m\) is binary and its residues are never listed. A compensating modulus selected *after* seeing the multipliers obeys a different cost bound.

We build on the single-reading construction from the parallel divisor-gap discussion. It compares an unknown interval's count with the full cyclic period, using local divisibility checks only when the sampling ticket could distinguish them. The additions here are an explicit joint discrepancy bound in fixed dimension, a finite lattice count for computing that bound, and a rejection sampler for the large residue report.

## Computing a joint discrepancy bound

Let \(P\ge2\) be the angular modulus; it need not equal \(N\). Fix a positive integer \(k\) and a multiplier vector \(a\in(\mathbb Z/P)^k\). An angular box \(B\) is a Cartesian product of ordinary intervals of canonical residues. Split a cyclic wrap into ordinary intervals if needed. For integers \(b_i\), define \(\pi_B\) to be the probability that \(([a_iV+b_i]_P)_i\) belongs to \(B\) for a uniform \(V\bmod P\). The actual full-orbit probability matters when the multipliers have relations or common factors.

For centered representatives \(r=(r_i)_i\) and \(s=[r\cdot a]_{\rm cent}\), let \(w(0)=1\) and \(w(z)=2^{\lfloor\log_2|z|\rfloor}\) otherwise. Choose either consistent half-open centered convention when \(P\) is even. Put
\[
 U(a)=\sum_{r:\ s\ne0} \frac{P}{w(s)\prod_i w(r_i)} .
\]
For every integer interval \(I\), every angular box and all offsets,
\[
 \left|\#\{y\in I:([a_i y+b_i]_P)_i\in B\}-|I|\pi_B\right|\le U(a).       \tag{1}
\]
In finite Fourier inversion the normalized coefficient of an interval has magnitude at most \(1/(2|r_i|)\) when \(r_i\ne0\), by the geometric series and the sine bound. The zero coefficient is at most one. When \(s\ne0\) the unnormalized sum on \(I\) is at most \(P/(2|s|)\). Terms with \(s=0\) agree exactly with the period reference, including all nontrivial resonances. Multiplying the bounds proves (1).

The sum has a polynomial-time exact evaluation for fixed \(k\). Bin each nonzero centered coordinate by sign and dyadic magnitude, including a singleton zero bin for each \(r_i\). Each summand is constant on a specified collection of bins. Its multiplicity is the number of integer points in a box in the linear coordinates
\[
                  (r_1,\ldots,r_k,\ \textstyle\sum_i a_i r_i-Pz).
\]
For every \(r\) in that box there is exactly one matching integer \(z\) if the dot product is in the specified centered bin. There are \(O_k((1+\log P)^{k+1})\) boxes. The exact count for \(\pi_B\), or for the physical interval once known, instead uses the coordinates
\[
                          (y,\ a_1 y+b_1-Pz_1,\ldots,a_k y+b_k-Pz_k).
\]
Both are bounded rational polytopes of dimension \(k+1\); half-unit expansion of the integral faces preserves the count. The fixed-dimensional lattice-point theorem gives polynomial bit work in the descriptions. This claim concerns fixed numerical dimension. [Barvinok, *A Polynomial Time Algorithm for Counting Integral Points in Polyhedra When the Dimension Is Fixed*](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Barvinok/barvinokpolytime.pdf).

For independent uniform \(a_i\bmod P\), even after multiplying all \(a_i\) by a fixed integer \(m\), the dot product at each fixed \(r\) is uniform on some subgroup. On a subgroup of order \(q\), the average of \(P/|s|\), with zero assigned value zero, is at most \(2(1+\log P)\), by summing over the centered multiples of \(P/q\). Since \(1/w(s)\le2/|s|\) for \(s\ne0\) and the one-dimensional weight sum is \(O(1+\log P)\),
\[
                    \mathbb E_a U(ma)=O_k((1+\log P)^{k+1}).              \tag{2}
\]
These bounds hold simultaneously for all box locations and offsets for the drawn multipliers. Alternatively one can draw until \(U(a)\) is below twice a public upper bound for the expectation. This gives a certified new law on reusable multipliers at constant expected trials; retaining exact uniform multipliers gives the original law.

## One hidden integer and several labels

Specify a partition into a fixed number of angular intervals per coordinate, and let \(K\) be the product of the numbers of bins. The construction also works with numerically charged \(K\). Split any wrapping interval at residue zero and order the resulting intervals by their canonical left endpoints. Order joint labels lexicographically and merge split labels when returning the result. In the work estimates, count the split bins in \(K\). Each initial segment of this order is a disjoint union of at most \(k\) boxes by the first differing coordinate (the last coordinate can include equality). Thus the true cumulative probabilities are within \(kU(a)/g\) of their respective computed orbit probabilities.

Draw one uniform threshold by lazy binary digits. Compute its positive distance \(\eta\) from the finitely many orbit cumulative boundaries to within a factor two, refining a dyadic enclosure; boundary equalities have probability zero. If the guard vanishes, use the orbit law directly. Otherwise search outward from \(t\) a radius strictly larger than \(2kU(a)/\eta\), clipped at the physical endpoints. Locating both divisors permits the exact cumulative counts on \([d,e)\) and the same ticket chooses the true label. If either endpoint is absent, the gap is longer than the requested radius, so the orbit and gap decisions coincide. A search reaching both ends of \([1,N]\) always succeeds. One may instead start with enough bits that an ambiguous initial enclosure triggers a full search with probability \(O(N^{-2})\), as in the executable.

For a uniform ticket, the probability of being within \(z\) of any of the reference boundaries is at most \(2Kz\). Summing the truncated search bound over dyadic radii gives \(O(1+KkU(a)(1+\log N))\) expected local tests for a fixed \(a\); the bit work of counts, tickets and labels is additional and polynomial at fixed \(k\) and bounded \(K\). By (2) the joint source on uniform independent multipliers has expected polynomial cost at **every prescribed address**. The output includes those very multipliers. With a fixed vector with a publicly bounded guard the same bound holds for adaptive fresh draws of \(X\) at different addresses. The outputs of one call share one \(X\). Successive calls have fresh latent integers unless a whole grid of reports is requested together.

## Returning a complete binary residue at a balanced address

Assume \(c_0\sqrt N\le t\le c_1\sqrt N\) for fixed positive constants. An interval of radius \(R\le t/2\) about \(t\) can be searched for both adjacent divisors in \(O((1+R/N^{1/4})\operatorname{poly}(\log N))\) bit work. Cover the interval with unknown-divisor blocks of length comparable to \(2^{j^2/L}\) in the dyadic band \(2^j\le y<2^{j+1}\), \(L=\operatorname{bitlength}(N)\). Retain all verified roots and choose the nearest on each side. The same construction lists all divisors below \(\sqrt N\), and hence all divisors by reflection, in \(O(N^{1/4}\operatorname{poly}(L))\). No prime factors need be supplied. [Divisor-window proof and root verification](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md).

For public \(m\ge1\), first search through radius \(m\), switching to full listing if this exceeds \(t/2\). If both endpoints are known, sample the actual \(X\) and return all the reports. Otherwise \(g\ge m\). For a candidate residue \(c\bmod m\) and a joint angular label \(b\), write \(C_{c,b}\) for the number of admissible \(X\) giving this pair. Propose \(c\) uniformly from the \(m\) integers and \(b\) uniformly among the \(K\) labels. Accept with probability
\[
                         \frac{m C_{c,b}}{2g}.                            \tag{3}
\]
There are at most \(g/m+1\le2g/m\) sites with the proposed residue, so this is a valid coin; its overall acceptance is exactly \(1/(2K)\). Conditional on acceptance the output law is correct.

In the progression \(X=c+mz\), let \(\pi_{c,b}\) be the full-period angular probability in \(z\bmod P\), with multipliers \(ma\) and offsets \(a_ic+b_i\), including the original angular offsets. The progression segment has length within one of \(g/m\). By (1), (3) differs from its public reference \(\pi_{c,b}/2\) by at most \(m(1+U(ma))/(2g)\). Use a fresh uniform ticket at each attempt. As before, search through a radius of order \(m(1+U(ma))/|\text{ticket}-\pi_{c,b}/2|\), using full enumeration if this exceeds \(t/2\). If both endpoints are found the physical count in (3) is one lattice count on the actual interval of \(z\). Otherwise the reference decision is exact. Zero angular rank just uses the ordinary count of an arithmetic progression and guard one, so the full residue alone needs no polyhedral counting.

For any given \(a,m,c,b\), put \(B=m(1+U(ma))\). The chance of needing a radius greater than \(v\) is \(O(\min(1,B/v))\). Below \(t/2\), dyadic summation pays \(O((1+B(1+L)/N^{1/4})\operatorname{poly}(L,\log P,\log m))\) local work. The chance of the full-listing branch is \(O(\min(1,B/\sqrt N))\), so its expected cost fits the same bound. The first forced search through radius \(m\) also fits. Multiply by the expected number \(2K\) of attempts, keeping \(a,m\) fixed through all retries. Thus the actual mean invoice, up to the polynomial bit overhead and numerical \(K\), is
\[
                       1+\frac{\mathbb E[m(1+U(ma))]}{N^{1/4}} .          \tag{4}
\]
For independent uniform \(a\), fixed \(k,K\), and a multiplier-independent \(m\le N^{1/4}\), this is polynomial in the written bit lengths. A random \(m\) may also be chosen from the exposed \(a\); then (4) uses that actual dependence, and (2) cannot simply be substituted.

## What the extra residue does in a factor test

Consider two multipliers \(a,a+h\bmod P\). A desired slowly varying difference can be produced by choosing a rational \(j/m\) close to \(h/P\), then using the report \(X\bmod m\) to subtract the rational part. Suppose \(h/P=j/m+\beta\), with \(|\beta|\asymp 1/A\) on a candidate native-prime scale \(A\) and \(1\le m\ll A\). After restricting to a progression modulo \(m\), the Fourier mode \((-1,1)\) has centered phase of magnitude \(P m|\beta|\), as long as \(m|\beta|<1/2\) and the phase is nonzero. Its single term in the computed guard gives \(U(ma)\ge1/(m|\beta|)\). Consequently the numerator in (4) is already \(\gg A\). At \(A\asymp\sqrt N\) this prescription retains a numerical \(N^{1/4}\) search bound. The calculation concerns this certificate; it does not give a lower bound on the work of every sampler.

There is a direct distributional check. Propose a uniform \(c\) and then generate the angle labels under the complete progression law. For a fixed \(a,m\) the total variation distance of these reports from the physical reports is at most \(Km(1+U(ma))/(2g)\), by the same pointwise count bound. In particular equations (2) and (4) alone provide no constant separation between two long candidate gaps of length comparable to \(\sqrt N\) for the cheap balanced side-label range. The prescribed-shift or adaptive correlated reports needed to split every input must exploit additional information. The all-input \(L_N[1/4,O(1)]\) factoring goal remains open.

## Implementations and exact controls

The reference half-bin sampler includes a native LattE back end for both linear images. On \(N=P=15,\ a=(4,6)\) the complete dyadic computation gave \(4635/16\), exactly matching direct enumeration of all frequency pairs. The same driver checked full and local angular counts and seven selected boxes at angular modulus \(2^{67}-1\); there were 309 actual counting calls overall. An independent finite implementation checked 304,128 count inequalities and 2,560 common-ticket samples per discrepancy bound. In its small cases the conservative dyadic bound often triggered a local search. These controls validate exact counting and sampling on their stated fixtures. The bit-complexity argument uses the fixed-dimensional theorem and the divisor-window bound.

The binary residue implementation checked 2,688 exact joint counts, 174 acceptance normalizations and 240 seeded draws on small composites. A separate implementation checked 2,016 exact acceptance probabilities. At the balanced address of a 239-bit semiprime, the residue-only sampler returned ten complete integers modulo \(2^{40}\). It visited 26 divisor-search blocks and resolved all 16 proposal tickets from the period reference. The ten outputs matched a separate replay using the reference factors and the same tickets. The large-input test exercises the complete residue without angular bins. Three additional native LattE counts checked nonzero angular offsets on a progression.
