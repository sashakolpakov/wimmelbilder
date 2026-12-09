# Weighted projected unions and conditional draws at attained keys

Consider a supplied list of bounded rational polytopes in fixed-dimensional integer coordinates, with affine congruences and integer affine projection maps into a common fixed-dimensional record space. Let \(S_i\) be the set of distinct projected records from piece \(i\), for \(1\le i\le s\), and let \(w\) be a supplied rational polynomial that is nonnegative on their union \(S\). The weight of a record counted by several pieces is the same in every piece. No bound on overlap is required. There are three operations with polynomial written overhead, including the numerical weight degree and the written list of pieces:

- Deterministic bounds on the total union mass within a factor of \(s\), and an exact zero-mass test.
- An exact sampler for the union law proportional to \(w\), with at most \(s\) proposals in expectation, and a multiplicative approximation to the mass using \(O(s\epsilon^{-2}\log(2/\eta))\) proposals for relative accuracy \(\epsilon\) and failure probability \(\eta\).
- The same operations after restricting an integer affine key to any supplied value, including a key attained on a preceding draw.

The counting and sampling use the coverage principle of Karp, Luby and Madras and its weighted version. Morerumor uses inverse multiplicity for overlapping syndrome lanes and uses prefix counts to draw at an attained key. The calculation here supplies the required oracles for weighted projected lattice pieces, with arbitrary overlap after projection. [Karp–Luby–Madras, coverage algorithm](https://www.math.cmu.edu/~af1p/Teaching/MCC17/Papers/KLM.pdf#page=4) · [Owen–Maximov–Chertkov, weighted coverage](https://arxiv.org/pdf/1710.06965#page=8) · [Morerumor midpoint unions](../../morerumor/MIDPOINT_LANE_UNION.md#L25) · [Morerumor attained keys](../../morerumor/RESIDUE_PAIR_PREPARATION.md#L28)

## Cell mass, sampling, and membership

For each piece compute the exact mass \(W_i=\sum_{z\in S_i}w(z)\) by the weighted projection procedure. It counts each projected record once inside the piece, irrespective of how many integer lifts or auxiliary certificates it has. The same procedure can sum the mass on any coordinate prefix and on a restriction \(z_j\le b\) for integer \(b\). Insert the prefix equations and the inequality on the image coordinates as affine constraints before projection. These restrictions do not increase the dimension. A membership query for a given \(z\) asks whether the integer fiber is nonempty, without reference to its weight. One may use the same projection procedure with constant weight 1. [Weighted projection and prefix restrictions](same-record-counts-from-lattice-projections-2026-12-05.md#lattice-conditions-and-weighted-projections) · [Barvinok–Woods, Theorem 1.7](https://www2.oberlin.edu/faculty/kwoods/research/gf-jams.pdf#page=4)

Clear the coefficient denominators of \(w\) by a common positive integer \(D\). Then \(D w(z)\) is a nonnegative integer, and its sum on each piece has polynomial bit length. The projected coordinate bounds have polynomial bit length, since one can bound each affine image coordinate on the input rational polytope. A bound on the number of image points and the evaluation of the written polynomial on the resulting box gives the asserted bound on the mass length. From a positive-mass piece, draw a uniform integer in \([0,DW_i)\), with binary rejection for a range of non-power-of-two size. Use this integer as a rank with block size \(D w(z)\) for record \(z\) in lexicographic order. Binary search on the cumulative mass of the first coordinate locates its value and subtracts the mass before it. Repeating on the restricted prefixes gives the exact draw. Zero-mass prefixes are never selected. The number of mass queries is bounded by the sum of the bit lengths of the coordinate ranges. This also gives deterministic selection of a positive-weight record in any nonzero piece by using rank zero.

## Correcting inter-piece overlap

Put \(A=\sum_i W_i\) and \(U=\sum_{z\in S}w(z)\). If \(A=0\) then \(U=0\), so there is no probability law proportional to that weight. Otherwise
\[
              \max_i W_i\le U\le A,\qquad U\ge A/s.             \tag{1}
\]
This is a deterministic mass certificate. To draw from the union, choose piece \(i\) with exact probability \(W_i/A\) and draw a record in it with law proportional to its weight. The resulting record \(z\) has probability \(m(z)w(z)/A\), where \(m(z)=|\{i:z\in S_i\}|\). Compute \(m(z)\) by the membership queries and accept with probability \(1/m(z)\). A record's unnormalized accepted probability is then \(w(z)/A\). The acceptance probability is \(U/A\ge1/s\), and the first accepted record has exactly the union law. The cost of a proposal includes every membership query, every rank query and the exact finite rational draws.

For the mass approximation, run a fixed number of independent proposals before discarding any by acceptance. An accept flag is a Bernoulli random variable of mean \(U/A\). Multiply its sample mean by the known \(A\). The multiplicative Chernoff bound and (1) give the stated sample bound for \(0<\epsilon<1\) and \(0<\eta<1/2\). The approximation therefore works even when the union is a very small part of an ambient original law. It starts from the computable piece masses, without sampling the ambient law until it happens to hit the event. Exact draws have expected polynomial work by binary rejection. For a polynomial clock on the approximation, truncate each binary rejection after enough rounds that the sum of its failure probabilities across all required draws is at most \(\eta/2\), and use confidence \(1-\eta/2\) in the concentration step. This returns the same approximation guarantee including the capped failures.

For a key \(k=\kappa(z)\) with integer affine \(\kappa\), add \(\kappa(z)=k\) to every piece before computing masses or drawing a rank. This preserves the proof of (1) and the conditional law proportional to \(w\) on the sliced union. A zero-mass key is reported exactly. At a positive-mass key the proposal bound is still \(s\), independent of the key's original marginal mass. Thus one can retain an original first draw, then perform this conditional operation at its attained key with new coins. A law that requires an output at every original draw must keep the empty-key outcome when it occurs. Rejecting entire first draws at empty keys changes the first marginal. Neither an unspecified nonlinear key nor a supplied key with a hard-to-represent fiber receives this cost bound.

## Exact conditioning in a separately normalized mixture

Suppose the original law chooses a channel \(\ell\) with a known rational probability \(\pi_\ell\), then draws from its original union with nonnegative record weight \(w_\ell\). Write \(s_\ell^0\) and \(A_\ell^0\) for that union's piece count and exact incidence mass, and \(Z_\ell\) for its distinct mass. Every positive-prior channel must have \(A_\ell^0>0\). Suppose the event restriction in that channel is also supplied as a projected union, with the same record weights. Let it have piece count \(s_\ell^E\), exact incidence mass \(A_\ell^E\), and distinct mass \(U_\ell^E\). The relative estimate from (1) works channelwise. There is also an exact conditional sampler that does not need the exact \(Z_\ell\) or \(U_\ell^E\).

For each channel put \(c_\ell=1/s_\ell^0\). In an original channel incidence proposal \(Y\), the multiplicity \(m_\ell^0(Y)\) is acquired by membership tests, and \(a(Y)=1/m_\ell^0(Y)\) is pointwise at least \(c_\ell\). In one round return blue with probability \(c_\ell\), red with probability \(a(Y)-c_\ell\), and blank otherwise. The sum of the two color probabilities is \(a(Y)\). Repeat independent rounds until a color occurs. The probability that it is blue is exactly
\[
                     \frac{c_\ell}{\mathbb E a(Y)}
                      =\frac{A_\ell^0}{s_\ell^0 Z_\ell} ,
\]
and the mean round count is \(A_\ell^0/Z_\ell\le s_\ell^0\). This yields the reciprocal factor using rational draws at computable probabilities. It depends on the pointwise bound on \(a(Y)\).

Skip channels with \(\pi_\ell A_\ell^E=0\), and use the exact proposal weights
\[
          B_\ell=\pi_\ell s_\ell^0 A_\ell^E/A_\ell^0,
          \qquad B=\sum_\ell B_\ell.
\]
If \(B=0\) the event has zero original probability. Otherwise choose \(\ell\) with probability \(B_\ell/B\), draw an event incidence in that channel, and thin it by the inverse event multiplicity. On passing that test, independently run the color procedure and accept on blue. The probability of returning a particular channel and event record \(x\) in one outer attempt is
\[
                 \frac{B_\ell}{B}\frac{w_\ell(x)}{A_\ell^E}
                 \frac{A_\ell^0}{s_\ell^0 Z_\ell}
                 =\frac{\pi_\ell w_\ell(x)}{BZ_\ell}.
\]
The accepted law is the original mixture conditional on the event, with channel labels retained if needed. If the original probability is \(p_E=\sum_\ell\pi_\ell U_\ell^E/Z_\ell\), one outer attempt succeeds with probability \(p_E/B\). Indeed for every active channel
\[
       1\le \frac{B_\ell}{\pi_\ell U_\ell^E/Z_\ell}\le s_\ell^0s_\ell^E .
\]
Thus the expected number of outer attempts is at most \(S_*:=\max_\ell s_\ell^0s_\ell^E\), even for rare events. As the color procedure runs only after the event thinning, the expected total number of original incidence rounds per returned draw is exactly \(\mathbb E[s_\ell^0\mid E]\). To see this, its mean per outer attempt is \(\sum_\ell (B_\ell/B)(U_\ell^E/A_\ell^E)(A_\ell^0/Z_\ell)\). Divide by \(p_E/B\) using the usual independent-attempt renewal equation. This pays all failed work regardless of cost and outcome correlation within an attempt.

Independent outer accept flags, with their color procedures run to completion, also estimate \(p_E\) by multiplying the mean by \(B\). Their mean is at least \(1/S_*\). Relative accuracy \(\epsilon\) at failure probability \(\eta\) takes \(O(S_*\epsilon^{-2}\log(2/\eta))\) attempts. The color waiting times have geometric tails bounded using \(s_\ell^0\), so a single simultaneous truncation budget can also bound their chance of a cap failure. The same calculation applies to a target union with a different supplied nonnegative weight on tuples, such as a product of one record weight and witness weights. In that case the returned law is the corresponding reweighted law and the estimate is for the tilted mass divided by the original normalizers.

## Joining the records and witnesses

Let \(x\) be the full original record, and let its supplied mass be \(w(x)\) on a record support of mass \(Z>0\). Let \(G\) be a gate and \(J\) a relation of qualifying witnesses \((x,y)\). Suppose the record support, the gate, and the witness relation each have the projected-piece representation above. Take the conjunction by choosing one piece in each relation and equating their shared \(x\) before projection. Keep independent auxiliary coordinates for each chosen piece. Such conjunctions have fixed dimension since only a fixed number of copies is used. Enumerating the choices produces a polynomial-size list of joint pieces. The supported event \(E=\{x\in G:\exists y\ (x,y)\in J\}\) is the union after projection onto \(x\) alone. Weight this projected union by \(w(x)\). The union bound and approximation apply directly to the unnormalized event mass, and division by the original \(Z\) yields a probability bound. If \(Z\) itself is a projected union with unknown exact mass, (1) gives deterministic intervals for numerator and denominator and the same relative approximation gives confidence intervals. A positive event sample from this construction has exactly the original law conditional on \(E\).

For example, to draw a matched witness while retaining this record law, first draw \(x\) from the projected event. Then draw a witness from the slices at key \(x\), with the chosen common witness weight. If positive weight at every qualifying witness is assumed, the fiber has positive mass. With weights that can vanish, represent the positive witness support explicitly when defining \(E\), or retain the zero-mass fiber outcome. Drawing \((x,y)\) directly with weight \(w(x)\) gives a record marginal proportional to \(w(x)\) times its witness count. The two-stage operation keeps the intended original record weights.

For moments let \(V(x,y)\ge0\) be a supplied witness weight and \(C(x)=\sum_{y:(x,y)\in J}V(x,y)\). To get the first moment retain \((x,y)\) in the gated joint pieces and weight by \(w(x)V(x,y)\). To get the second, take two independent witness descriptions with one common \(x\), then retain \((x,y,y')\) and weight by \(w(x)V(x,y)V(x,y')\). The ordered pair includes the diagonal. In each case a single record weight and a single gate is used. The arbitrary-overlap union algorithm works on the retained tuples after removing all auxiliary coordinates. For a mixture whose original measure is a sum of nonnegative channel terms, run the argument on each term and add with the stipulated coefficients. Distinct channels are added only when the original measure adds them. If a mixture has separate channel normalizers, use those literal normalizers or interval bounds on them for probability estimates. An approximate ratio of normalizers alone does not specify an exact sampler.

As one example, if the unnormalized gated first and second moments are \(M_1,M_2\), their lower and upper confidence bounds \(M_1^-,M_2^+\), and \(Z^+\) is an upper confidence bound on the original normalizer, then
\[
                 \Pr(G, C>0)\ \,\ge\ \,\frac{(M_1^-)^2}{Z^+ M_2^+}          \tag{2}
\]
on the joint confidence event when the denominator is positive. This is weighted Cauchy–Schwarz. The joint confidence follows by allocating failure probabilities to the individual estimates. If the exact moment mass is zero, (1) detects it. A deterministic interval also follows from (1), although its multiplicative losses can depend on the number of pieces. A polynomial witness weight is enough for (2). The direct projection formula for \(\Pr(G,C>0)\) additionally needs the positive witness support as a relation, unless every qualifying witness has positive weight.

## Deterministic lower certificates from repeated counts

An exponent bound often requires a lower estimate up to a factor polynomial in the number of pieces. For the positive-moment method, one can avoid even approximate deduplication across pieces. Let \(J_i\) be the distinct projection of each joint witness piece, still removing auxiliary certificates inside each piece. First incorporate any represented record-support restrictions into the joint pieces. Work per original weight channel if the source is a declared sum of channels. Define \(C^\dagger(x)\) to count qualifying witnesses with one occurrence per containing piece. For nonnegative witness weights it has the same positive support as \(C\), with \(C\le C^\dagger\le sC\). The first moment of \(C^\dagger\) is an exact sum over the pieces and its second is an exact sum over all \(s^2\) ordered piece pairs on a shared original record. Product weights are used in each pair. The Cauchy lower bound can use these repeated counts directly because the event has the same support. With exact gated moments their ratio bound is at least \(1/s^2\) times the analogous bound for distinct witnesses. This factor does not change an exponent scale when \(s\) is at that scale.

The same repeated-count calculation applies when a gate or witness filter is given by bounded integer polynomial equalities and the prime-bank masks are used. Apply the conjunction mask to the retained tuple within each piece and to the whole ordered pair within each piece pair. For \(j=1,2\), denote the true unnormalized gated repeated moments by \(L_j\), the raw repeated masses without the filters by \(A_j\), and the computed mask totals by \(\widehat L_j\). If the pointwise false-mask bound is \(\delta<1\), then
\[
       L_j\le\widehat L_j\le(1-\delta)L_j+\delta A_j .
\]
The sum over pieces preserves these inequalities termwise. Equation (2) now gives a deterministic lower bound
\[
          \Pr(G,C>0)\ge
          \frac{1}{Z\widehat L_2}
          \left(\frac{(\widehat L_1-\delta A_1)_+}{1-\delta}\right)^2       \tag{3}
\]
when \(\widehat L_2>0\). An upper bound on \(Z\) can replace it. With a nonpositive corrected signal this certificate provides zero. The raw masses in the leakage term include literal repeated witness multiplicities. The masks act on fixed retained tuples, before any existence projection that would permit different witnesses at different bank primes. [Pointwise masks and pair accounting](prime-bank-masks-for-lattice-witness-moments-2026-12-05.md)

These operations remove the bounded-overlap requirement for the supplied-data sampling and moment certificates. The original expected-time factoring question still requires actual original-law weighted pieces and paid gate and witness tests yielding a positive joint bound at the target scale. No change in that probability follows from the generic union operation alone. [Outstanding joint estimate](interruption-recovery-and-joint-bound-status-2026-12-05.md#what-the-probability-work-still-needs)
