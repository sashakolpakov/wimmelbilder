# Centered shifts with only factor-bearing sites

Alexander Kolpakov — Thanksgiving 2026

Two signed translates suffice to make a product of divisor-relation projections vanish at every uninformative residue. For a distinct odd semiprime with prime factors greater than three, the product has eight equal-weight sites and a known normalizer. A fixed cubic maps its law to a fair choice of the two nontrivial square roots of one. Recovering a factor then takes one relative parity per binary digit. Each parity on its own has an exact fair-coin supplier. We also give an all-composite sampler for each separate projected translate and compute the joint masses of several disjoint, centered translates.

## A zero-background product

Let \(n\) be odd and let \(\mathcal P\) be its set of distinct prime bases. For \(r\in\mathcal P\) let \(A_r\) average over the \(n/r\) residues sharing a given label modulo \(r\). Write \(J\) for global averaging. The projection onto the simultaneous zero-margin space is
\[
              \Pi=I-J-\sum_{r\in\mathcal P}(A_r-J).
\]
Distinct centered margins are orthogonal by the Chinese remainder theorem, including when \(n\) has repeated prime powers. For translates of \((X-a)(X-a-1)\), the orders on the projective line over \(\mathbb F_r\) are the adjacent sums of margins. Since \(r\) is odd, their vanishing forces each margin to vanish. This explains the geometric projection used here. Repeated prime powers in this definition contribute their field fibers.

Take two disjoint finite sets \(A,B\) whose union injects modulo each prime dividing \(n\). For the four consecutive endpoints used below, division by 2 and 3 ensures this property. For written lists it can be checked by gcds of pairwise differences. Let \(f,g\) be nonzero complex marks supported on \(A,B\), each with sum zero. Define \(F=\Pi f,\ G=\Pi g\), and use \(\|f\|_{\rm ct}^2=\sum_a|f(a)|^2\). For every prime base \(r\) let \(f_r(x)\) be the mark at the unique \(a\in A\) equal to \(x\bmod r\), or zero if absent. Then
\[
                  nF(x)=nf(x)-\sum_r r f_r(x)
\]
and likewise for \(G\). At any native site in \(A\) all terms of \(G\) vanish, and conversely. At any other site with \(FG\ne0\), one prime matches an endpoint of \(A\) and a different prime matches an endpoint of \(B\). The matching differences have proper gcds with \(n\). If there are two or more prime bases the product is nonzero somewhere: assign one nonempty group of full prime powers to one marked \(a\) and the rest to one marked \(b\) by CRT. Neither local sum cancels. Consequently **every sample** from the normalized product yields a verified split by an endpoint scan, including on inputs with repeated prime powers.

For \(n=pq\) with distinct primes, precisely two sites occur per ordered pair of nonzero marks at endpoints \((a,b)\). One is \(a\bmod p, b\bmod q\), the other has the two assignments exchanged. The product amplitude in either orientation is \(f(a)g(b)/n\). All these sites are distinct. Hence
\[
       \sum_{x\bmod n}|F(x)G(x)|^2=2\|f\|_{\rm ct}^2\|g\|_{\rm ct}^2/n^2 .
\]
The two endpoint tags have independent squared-mark laws and the orientation is fair. Their symbolic distribution and the exact normalizer are both available without the primes. Returning the canonical residue of either orientation would supply a factor.

## One column can be sampled on every input

For \(f=\delta_a-\delta_b\) assume \(a-b\) is a unit. Put \(s=\sum_{r\mid n,\ r\ {\rm prime}}r/n\). At the two anchors the projected values are \(\pm(1-s)\), and \(\sum_x|\Pi f(x)|^2=2(1-s)\): take the inner product of \(f\) with its projection. The total normalized mass away from the anchors is exactly \(s\). On an odd input with at least two prime bases, \(s\le8/15\). The largest possible two-base value is \(1/3+1/5\); increasing an exponent decreases the sum, and adjoining a new prime to a squarefree product with two bases decreases it as well.

Draw a uniform binary ticket \(U\in[0,1)\). Trial-strip prime bases through dyadic radii \(R\), testing each newly encountered integer on the residual. Whenever the residual is one, prime or a prime power, the factorization is complete. Standard primality and integer-root tests have polynomial bit cost. If the factorization is incomplete, at least two remaining prime bases exceed \(R\). For every \(r\mid n\) its cofactor then exceeds \(R\); thus \(s\le L/R\) for \(L=\lceil\log_2(2n)\rceil\). Return a fair anchor if \(U>L/R\); otherwise continue. On completion compare the same ticket to the exact \(s\). Return a fair anchor for \(U>s\), and otherwise use the off-anchor law below. Each stage costs \(O(R)\) times a polynomial in \(L\) and after a cleared stage the continuation probability is at most \(L/R\). This gives expected polynomial bit cost. Ticket comparisons may be performed by lazily refining dyadic prefixes; for each of the \(O(L)\) rational thresholds the chance of requiring more than \(b\) extra random bits is at most \(2^{1-b}\).

With the primes known, draw \(r\) with weights \(r\), choose \(a\) or \(b\) fairly, and draw a uniform member of its residue class modulo \(r\). Discard an anchor; at any other site put \(d_t=t({\bf1}_{x=a\bmod t}-{\bf1}_{x=b\bmod t})\) and accept with probability
\[
          \frac{(\sum_t d_t)^2}{|\mathcal P|\sum_t d_t^2}.
\]
Cauchy–Schwarz bounds it by one. The proposal probability is \(\sum_t d_t^2/(2n\sum_t t)\). The total acceptance probability is \((1-s)/|\mathcal P|\), by the off-anchor mass computed above, so conditioning here also has polynomial expected cost. For a prime modulus this projection is zero; for a prime power one may recognize its base directly and apply the same formulas when its norm is positive. Applying the sampler twice independently does not implement multiplication at a shared site.

## A cubic and two fair parity measurements

Take \(n=pq\), \(3<p<q\), \(f=\delta_0-\delta_1\), \(g=\delta_2-\delta_3\). The second vector is a translate of the first. The eight sites are equiprobable, each with squared amplitude \(1/n^2\). Over \(\mathbb Z/n\mathbb Z\) the cubic
\[
         E(x)=x(x-1)(7-2x)/6,\qquad w(x)=2E(x)-1
\]
takes \(E=0\) at 0 and 1 and \(E=1\) at 2 and 3. Thus \(w\) is exactly uniform on the two nontrivial roots \(w_0,-w_0\) of \(w^2=1\bmod n\), independently of the chosen endpoint tags. Choose \(w_0\) to have an even canonical representative in \([0,n)\). There is exactly one such orientation. For each \(j\ge1\) consider the parity of the two canonical representatives \(w\) and \([2^j w]_n\), at the same physical sample. Each individual parity is exactly fair. Their exclusive-or is deterministic:
\[
  ([w]_n\bmod2)\mathbin{\rm xor}([2^j w]_n\bmod2)
                 =\lfloor 2^j w_0/n\rfloor\bmod2 .
\]
Changing orientation flips both parities because \(n\) is odd, and for even \(w_0\) the second representative differs from the even integer \(2^j w_0\) by the odd modulus times the indicated quotient. For \(j=1,\ldots,\lceil\log_2 n\rceil\) these are the binary digits of \(w_0/n\). The resulting half-open interval for \(w_0\) has width below one. Verify the recovered root and take \(\gcd(w_0-1,n)\). Thus even a supplier of these joint parity words with total variation error bounded by a constant strictly below \(1/2\) suffices, by independent repetition and bitwise majority. No anchor subtraction, unknown normalization, or variable bit precision is needed.

Some joint observations have exact physical suppliers. With endpoint tags sampled, let \(x'\) be the complementary orientation and let \(H(X,Y)\) be a polynomial given by a binary arithmetic circuit. Set \(u=H(a,b),v=H(b,a)\) in the ring. The true residues \(H(x,x')\), \(H(x',x)\) are complementary CRT lifts of \(u,v\). Their sum and product as ring elements are exactly \(u+v,uv\). This computes the canonical representatives of any number of these symmetric outputs jointly, even for adaptively chosen circuits. The two parity observations above take canonical representatives before the final comparison. Retaining the necessary relative sign is the open acquisition step.

## Broader disjoint intervals with positive input marks

The role of centering on each support can be measured without a limiting approximation. Suppose \(n=pq\), \(4H\le\min(p,q)\), and take \(I=[0,H)\), \(J=[H,2H)\) with unit marks. Let \(W(x)=|(n\Pi{\bf1}_I)(x)(n\Pi{\bf1}_J)(x)|^2\). In contrast to the signed construction the two public intervals have positive total mass. The exact categories are as follows. In the first two coordinates in this table, \(I,J,O\) refer to the sets of allowed residues of a coordinate, with \(O\) meaning neither interval.

| Category | Total mass |
|---|---|
| A native label in \(I\cup J\) | \(A=2H^3(n-p-q+H)^2\) |
| Both coordinates in the same interval, off the native labels | \(2H^3(H-1)(p+q-H)^2\) |
| Coordinates in opposite intervals | \(C=2H^2(p-H)^2(q-H)^2\) |
| Only the \(p\)-coordinate in either interval | \(2H^3(q-2H)(p-H)^2\) |
| Only the \(q\)-coordinate in either interval | \(2H^3(p-2H)(q-H)^2\) |
| Both coordinates in \(O\) | \((p-2H)(q-2H)H^4\) |

Indeed \(n\Pi{\bf1}_I(x)=n{\bf1}_I(x)-p{\bf1}_{x_p\in I_p}-q{\bf1}_{x_q\in I_q}+H\), and similarly for \(J\). Counting CRT points gives each line. The mass on the \(2H\) native labels is uniform. Write \(Z=\sum_x W(x)\). Using \(H^3n^2/2\le A\le 2H^3n^2\), the five remaining rows divided by \(A\) are bounded respectively by \(4H(1/p+1/q)^2,\ 4/H,\ 4/q,\ 4/p,\ 2H/n\); their sum is at most \(8/H\). Also \(C/A\ge(3/4)^4/H\). Thus the normalized spectrum gives at least \(1/(32H)\) to the opposite-interval sites, and its total variation distance from the public uniform law on \(I\cup J\) is at most \(8/(H+8)\).

This yields an exact joint sampler at a stated price. Emit a uniform native label with probability \(H/(H+8)\). On the other branch factor \(n\), form the six rational masses, and subtract the already delivered mass from the first category. Sample the residual categories by their exact weights. With the factors available the applicable coordinates are uniform in intervals and their complements. In the same-interval off-diagonal category draw two different indices uniformly; CRT supplies the label. If a classical factorization routine has expected cost \(T(n)\), this sampler costs \(\operatorname{poly}(\log n)+O(T(n)/H)\) in expectation, under the stated separation promise.

Conversely an approximate joint sampler at total variation error at most \(1/(64H)\) gives a verified split after \(O(H)\) expected draws. Ignore native labels. At any other output \(x\), scan \(\gcd(x-j,n)\) over \(0\le j<2H\); every tag hit gives a proper divisor since \(x\) is outside the native intervals. The opposite-interval category alone gives the required success bound. The estimated law lands outside with probability at most \(9/H\), so an \(O(H)\) scan costs only \(O(1)\) amortized gcds per draw. In particular numerical \(H\) up to \(L_n[1/4,O(1)]\) is admissible in this readout. The faster simulation that always returns public labels loses exactly the off-anchor mass; that loss is of the same order as the factor signal. For the two signed differences of the previous sections there is no public-site mass at all.

## More disjoint translated factors

For \(k\ge2\) take centered marks \(f_1,\ldots,f_k\) with pairwise disjoint supports whose union is injective modulo every prime base. Let \(e_k(\mathcal P)\) denote the elementary symmetric sum of order \(k\) of the distinct prime bases, zero for \(k>|\mathcal P|\). Then
\[
 \mathbb E_x\left|\prod_{i=1}^k(\Pi f_i)(x)\right|^2
       ={k!\,e_k(\mathcal P)\over n^{2k}}\prod_i\|f_i\|_{\rm ct}^2 .
\]
At any native anchor a factor from a different support vanishes, and the product of just the local marginal sums vanishes there too. We may therefore expand \(n^{2k}\) times the squared product entirely in local sums. At one prime \(r\) two different marks cannot both be nonzero. In either the amplitude or its conjugate expansion only assignments using distinct primes survive. A prime used only on one side contributes zero by centering and CRT independence. Consequently the assignments on the two sides must use the same prime for each mark. Each such pairing contributes \(r\|f_i\|_{\rm ct}^2\) from its prime, by uniformity on that field fiber. Summing the injections proves the identity for repeated-prime inputs as well as squarefree ones. For two primes it agrees with the counting-normalized eight-site calculation.

The disjoint construction uses the base-field margins of the divisor lattice. Its concentration on factor-bearing sites holds without any estimate of a spectral gap. A classical all-input factorization at \(L_n[1/4,O(1)]\) would follow from a sampler of its physical site within that budget; the results above supply its separate columns and certain joint observations.

## Low-order modes for an unknown number of prime bases

There is an all-input extension of the relative parity test. Strip small primes through \(2L\), recognize primes and perfect powers, and suppose the remaining odd composite has \(h\ge2\) distinct prime bases, where \(L=\lceil\log_2(2n)\rceil\). For \(k=2,3,\ldots,L\) use the \(k\) translates with signed pairs \((2i,2i+1)\), \(0\le i<k\). Every nonzero endpoint difference is a unit. At the correct value \(k=h\), a surviving word assigns a different prime base to every pair, and at that prime its coordinate equals one of the pair's endpoints. All such assignments and endpoint choices have equal squared amplitude \((\prod_{r\mid n,\ r\ {\rm prime}}r)^2/n^{2h}\); each full assignment has the same number \(n/\operatorname{rad}(n)\) of canonical lifts.

By Lagrange interpolation modulo \(n\), form \(U_k(X)\) equal to one at the first pair and zero at every other pair. Interpolation requires only inverses of the unit endpoint differences. At \(k=h\), \(E=U_k(x)^n\bmod n\) selects the full component of a uniformly random prime base. Indeed an integer divisible by \(r\) raised to \(n\) vanishes modulo \(r^a\) for \(r^a\parallel n\). An integer equal to one modulo \(r\) raised to \(n\) is one modulo \(r^a\), by repeatedly raising \(1+rv\) to the \(r\)-th power in the binomial theorem. Thus \(E^2=E\bmod n\), including for repeated prime powers. Multiply \(2E-1\) by one independent fair sign modulo \(n\) and call the result \(w\). This makes each individual parity fair at the correct order and leaves every relative parity unchanged. For each physical word orient \(w\) to the even one of its two signed representatives, denoted \(w_e\). It is a nontrivial square root of one.

Write \(b_j\) for the exclusive-or of the two canonical parities of \(w,[2^jw]_n\) for \(1\le j\le L\). Exactly as above, the \(b_j\) are the first \(L\) bits of \(w_e/n\). The resulting bit string ranges over at most \(h\) values, and its atom masses are integer multiples of \(1/h\). This turns an unknown sparse distribution into a specified low-order measurement problem. Request the normalized real moments \(\mathbb E(-1)^{\sum_{j\in T}b_j}\), each to absolute error at most \(1/(8L)\). A conjunction of \(t\) literal bits is a linear combination of \(2^t\) of these signs with coefficients of absolute value \(2^{-t}\), so its probability has the same error. At the trial \(k=h\), multiplication by \(k\) and rounding recovers its exact count.

Start with the empty conjunction. For each unused bit test the two possible refinements by these rounded counts. If some bit splits the current cell, take its smaller nonempty child. Otherwise every remaining bit is constant in the cell and the corresponding rounded counts identify it. Each true split at least halves the integer population. Thus at most \(\lfloor\log_2 k\rfloor+1\) bits occur in any tested conjunction. There are polynomially many selected moments since \(2^t\le 2k\). The recovered string determines the even root by interval rounding and its gcd gives a verified split. At incorrect trial orders cap the number of splits and measurements by the same bounds and discard inconsistent counts or failed gcds. An increasing loop reaches the correct order before it could request the normalized law of an identically zero product; a randomized supplier can give each requested reading polynomially small failure probability, with an undefined-law flag or capped call for unsuccessful trials. The guarantee presupposes a uniform resource bound for every call the algorithm makes.

This is an all-input reduction to selected modes of a common probability law at each trial order. It uses at most \(O(\log\log n)\) canonical parity signs of the same physical word in one moment, a polynomial number of readings, and inverse-polynomial absolute precision. Separate fair parity bits supply no such correlations. Sampling the physical word or computing its necessary joint moments at the quarter-exponent cost remains open.

## Finite controls

Native integer row sums were computed on 20,095 sites across 21 odd moduli to check projection energies, nonzero-site gcds, the off-anchor rejection formula and disjoint-product norms. The fixtures include repeated prime powers, three prime bases, and product orders exceeding the number of bases. Thirty disjoint-interval cases covering 88,196 native sites matched the six-category mass table exactly. The single-column sampler performed 2,048 operational draws, including 490 factor-free clearances and one off-anchor draw in the 512-draw stream at \(1009\cdot1013\). The finite implementation uses an elementary primality test on its small fixtures; the bit-complexity statement uses polynomial-time primality testing, for example [M. Agrawal, N. Kayal and N. Saxena, PRIMES is in P](https://doi.org/10.4007/annals.2004.160.781).

The parity decoder was tested on \(35,1001,7007,46189,508079\). Direct native projection and interpolation produced respectively 8, 48, 336, 384 and 4,224 surviving sites. For each modulus the decoder received only the modulus, trial order, and normalized moments perturbed once by \(+1/(8L)\) and once by \(-1/(8L)\). All ten decodes returned a verified proper divisor. They used 14 to 78 readings and at most two relative bits per moment on these fixtures. These are direct checks of the general bound and the nonlinear reduction. The moment values in this protocol were obtained by enumeration.
