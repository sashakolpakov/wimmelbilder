# Registering a third anchor on a small grid

Let \(N=pq\) for distinct odd primes. Given a public modulus \(B\) and a residue \(v\bmod B\), one can produce offsets \(0,1,T\) with the **integer representative** \(0\le T<N\) satisfying \(T\equiv v\bmod B\). At these offsets the original three-anchor sampler supplies all nine mixed local signs at a fresh, uniform numerical address. It also supplies four named local signs of the public numbers \(T/2\) and \(T-1\). Selecting the grid cell costs \(O(B)\) base trials on the original good setup.

Use \(1\le B\le N/64\), \(\gcd(B,N)=1\), and screen input primes through 128 as in the original sampler. Write \(J\) for the Jacobi symbol and \(\chi_\ell\) for the quadratic character at \(\ell\), extended by zero. Keep one setup with original offsets \(s_i=i\) for \(i=0,1,2\). Its Jacobi-negative unit \(d\) names \(p\) by \(\chi_p(d)=1\). Its unobserved good event has probability \(1/2\). On that event every successful fresh base trial gives an exactly uniform address \(X\) and
\[
  M_{ij}(X)=\chi_p(X+i)\chi_q(X+j).
\]
The raw acceptance probability is \(\varphi(N)/(3N)\). The laws below are for the comparison process which, upon finding a proper factor, can use it to continue. An implementation may instead return that factor immediately. [Original finite source and raw acceptance](three-anchor-labelled-fourier-readings.md#why-the-sampler-is-uniform)

## Selecting the pole

Take a base record at \(R\). Require \(R,R+1,R+2\) to be units and put
\[
 T=\frac{2(R+1)}{R+2}\pmod N.
\]
At each prime this fractional-linear map is a bijection from the complement of \(0,-1,-2\) to the complement of \(0,1,2\). Its inverse is \(R=2(1-T)/(T-2)\). Retain the record exactly when \(T\) lies in the requested cell.

Let \(L\) be the length of the progression \(v+Bj\) in \([0,N)\), and \(H_v\) the number of its members outside \(0,1,2\) at both primes. Inclusion and exclusion gives
\[
 \left|H_v-\frac{N}{B}(1-3/p)(1-3/q)\right|<16 .
\]
Indeed the product of the two local exclusion indicators has sixteen terms. The constant term counts \(L\) exactly. The three conditions at each prime and the nine CRT intersections each count a single residue on the progression, with error less than one relative to \(L/p,L/q,L/N\), respectively. Also \(|L-N/B|<1\). In particular \(H_v\ge N/(2B)\) in the stated range. A successful base record passes this filter with probability exactly \(H_v/N\). Conditional on retention, \(T\) is uniform over these \(H_v\) integers.

On a retained pole \(R\), both local signs of
\[
 T/2=(R+1)/(R+2),\qquad T-1=R/(R+2)
\]
are already in the record. For \(i=1,0\), respectively, multiply \(M_{i2}(R)\) by \(J(R+2)\) for the \(p\)-sign and \(M_{2i}(R)\) by \(J(R+2)\) for the \(q\)-sign.

## Generating an indexed reading

Set \(\gamma=-R(R+1)\), \(\beta=-(R+1)\), and \(t_i=\gamma/(R+i)-\beta\), so that \((t_0,t_1,t_2)=(0,1,T)\). Draw a second base record \(K\) on the **same** setup, requiring \(K-R\) to be a unit. Put \(K'=\beta+\gamma/(K-R)\). For every \(i,j\), including cases where an original numerator vanishes,
\[
 \chi_p(K'+t_i)\chi_q(K'+t_j)
   = J(\gamma)J(K-R)\,M_{ij}(K)M_{ij}(R).
\]
This follows from \(K'+t_i=\gamma(K+i)/[(K-R)(R+i)]\). Conditional on \(R\), the proposed address \(K'\) is uniform on \(\beta+(\mathbb Z/N)^\times\).

To give a uniform address on the entire ring, **first** complete that unit draw; then draw an independent uniform \(Z\bmod N\). When \(Z-\beta\) is a unit, output \(K'\) with its transported matrix. When \(Z=\beta\), output \(\beta\) with matrix \(J(\gamma)M_{ij}(R)\), since \(\beta+t_i=\gamma/(R+i)\). In the remaining cases the gcd of \(Z-\beta\) with \(N\) gives a proper factor, allowing direct evaluation at \(Z\). Every address has probability \(1/N\) in the continuing law, conditional on the pole. Fresh repetitions using that pole give independent uniform addresses for the same \(T\).

For an explicit cap choose \(0<\eta<1/2\). Allow \(\lceil8B\log(1/\eta)\rceil\) raw trials to obtain the pole and \(\lceil4\log(1/\eta)\rceil\) raw trials per new unit draw. On the good setup the success probabilities per raw trial are at least \(1/(8B)\) and \(1/4\), respectively; the latter is \((\varphi(N)/N)^2/3\), independent of the pole. Keeping a first success before a fixed cap preserves its conditional law. Performing the unit draw before the endpoint patch also preserves the endpoint proportions under this cap. For one record the joint probability of a good setup and successful collection in the continuing experiment is at least \((1-2\eta)/2\). Both setup modes pay the stated trial cap, with polynomial bit work per raw trial and the original expected polynomial setup cost. A timeout is reported; the setup mode remains unobserved. For several requested readings, the sum of the individual timeout bounds controls joint failure on a good setup.

## How much the cell says about the four signs

Fix the public cell, the input, and a good setup. On balanced primes the marginal distribution of the four pole signs differs from four fair independent signs by total variation
\[
 O\!\left(\frac{B(2+\log N)}{\sqrt N}+\frac1p+\frac1q\right).
\]
This comparison averages over the retained \(T\). Once its full numerical value is reported the public symbols \(J(T/2)\) and \(J(T-1)\) give the products of the corresponding pairs.

To verify the estimate, expand the sign distribution on \(\{\pm1\}^4\) in its sixteen parity monomials. At an active prime \(\ell\), a nonconstant monomial in its two bits is, up to a constant sign, the local character of \(x\), \(x-1\), or \(x(x-1)\). Multiply by the indicator excluding \(0,1,2\) there. Its zero-frequency sum has absolute value at most four because the two linear character sums vanish and the quadratic sum is \(-1\) before exclusions. All its nonzero-frequency sums have absolute value at most \(2\sqrt\ell+3\), by the linear Gauss bound and the quadratic additive sum calculation via a Kloosterman sum. [Local calculation and Weil bound](dilated-conic-correlation-and-character-test.md)

If only \(p\) is active, sum over complete periods and one remainder on \(v+Bj\); their total absolute bound is \(4L/p+p\). Removing the three forbidden residues at \(q\) costs at most \(3(L/q+1)\). Divide by \(H_v\) to get \(O(1/p+1/q+B/q)\). Interchanging the primes gives the analogous one-sided estimate. If both primes are active, every normalized additive Fourier coefficient of the product exclusion-and-character function on \(\mathbb Z/N\) is \(O(N^{-1/2})\) by CRT. The progression indicator has normalized Fourier coefficient absolute sum at most \(2+\log N\), by the interval geometric series and the unit step \(B\). Completion therefore bounds the absolute signed count by \(O(\sqrt N(2+\log N))\). Divide again by \(H_v\). Fourier inversion on four bits bounds total variation by half the sum of the fifteen nonconstant parity biases. [Interval completion bound](three-anchor-labelled-fourier-readings.md#keeping-part-of-the-address)

Thus choosing \(v\) registers an actual, numerically retained third anchor. Prescribing a particular regular \(T\) modulo \(N\) would instead single out its unique pole. The construction produces signs at \(T/2,T-1\) modulo the input primes; replacing \(T\) by its representative modulo \(B\) in either local character would require another argument.

## Matching all the cells and sign patterns in one setup

There is a positive simultaneous acquisition consequence. Take balanced \(p,q\), \(Y=\exp(CQ_N)\), and all primes \(Y\le B<2Y\), for fixed \(C>0\). One can fill a table indexed by **the grid \(B\), the cell \(v\bmod B\), and a prescribed vector of all four signs**. Each entry contains an actual numerical anchor \(T\) and its retained pole record. The same setup names the same prime \(p\) throughout.

On the good setup, for all large inputs the preceding total-variation bound is below \(1/32\), uniformly in \(B,v\). Every one of the sixteen sign patterns therefore has conditional probability at least \(1/32\) on every cell. A good-setup raw trial accepts a base record with probability at least \(1/4\); this record lands at a legal pole for the requested cell with probability \(H_v/N\ge 1/(2B)\). Its chance to fill a given entry is at least \(1/(256B)\ge1/(512Y)\).

Use one shared pool of \(\lceil512Y\log(M/\eta)\rceil\) fresh raw trials, where \(M=16\sum_{Y\le B<2Y} B\) is the number of entries. For each accepted regular pole, compute its signs once and register its numerical anchor in every corresponding grid. A union bound gives conditional probability at least \(1-\eta\) of filling the entire table. The probability of a correctly named full table in the continuing law is therefore at least \((1-\eta)/2\). A fixed cap charges the bad setup as well. Directly indexing every applicable grid takes polynomial work in \(Y,\log N,\log(1/\eta)\), with the scan of all the grid primes charged for each pole. A proper factor can be returned immediately.

This gives a way to run a comparison in which all the coarse cells have exactly the same sixteen sign patterns and all the underlying addresses remain available. Some entries reuse a pole; conditioning on complete coverage can couple entries further. Uniform-address readings at the retained anchors use fresh base trials and the endpoint procedure above. The labels being deliberately matched do not by themselves favor a candidate for \(p+q\). An algorithm claiming that gain has to use another feature of the retained numerical records and price its evaluation.

## Four patterns whose pole labels are correct on every setup

Keep regular poles for which the **reported** signs of \(T/2\) and \(T-1\) at the named prime \(p\) are both positive. Their reported \(q\)-signs can take all four patterns. On these records **all four signs are correct on either setup mode**.

Indeed a regular record belongs to chart 0. For \(i=1,2\) the base sampler represents \((R+i)/R\) as a mask times a square. Its reported \(p\)-sign \(a_i\) is positive precisely for masks \(1,d\), and is negative for masks \(e,de\). The two reported \(p\)-signs at the pole are \(a_1a_2,a_2\). Requiring both positive forces both masks into \(\{1,d\}\). By definition \(\chi_p(d)=1\), so both ratios really are squares at the named prime. Multiplying the known true \(p\)-sign by the public Jacobi symbol gives the true \(q\)-sign. At any compatible pole \(R\) there is exactly one choice of \(1,d\) per ratio that fits its sign at \(q\), and it has four square-root preimages. Thus the raw mass there is exactly \(\varphi(N)/(3N^2)\) on **each** setup. These mask and root counts are those of the [original sampler](three-anchor-labelled-fourier-readings.md#why-the-sampler-is-uniform). The restriction here turns them into a simultaneously certified table.

For \(M_+=4\sum_B B\), repeat the pool argument with \(\lceil512Y\log(M_+/\eta)\rceil\) trials. The exact compatible-pole mass and the same deterministic cell counts give probability at least \(1-\eta\) of returning a proper factor or a full correctly labelled four-pattern table, following the original expected-polynomial setup. If an implementation also caps the setup randomness it can additionally time out during setup. This certification applies to the **pole records**. The nine entries at a fresh unrestricted address in the earlier transport construction retain their good-setup condition.

The [executable collector](collect_registered_grid_readings.py) builds both tables. A check on \(N=1000000016000000063\), with grids \(5,7,11\) and consecutive seeds 20261205 through 20261208, used the held-out factors only after each run. All four restricted runs filled and correctly labelled all 92 entries, using 3,141, 2,292, 1,672 and 1,793 raw trials. The two good setups also correctly labelled all 368 entries in the unrestricted runs. Each bad setup filled all 368 slots but mislabelled 276. Full coverage alone therefore cannot validate the unrestricted signs. The restricted runs preserve both the numerical \(T\) and its pole \(R\) for subsequent full-address comparisons.

Run the restricted example from this directory with

    python3 collect_registered_grid_readings.py --seed 20261205 --certified-positive-only --check-demo
