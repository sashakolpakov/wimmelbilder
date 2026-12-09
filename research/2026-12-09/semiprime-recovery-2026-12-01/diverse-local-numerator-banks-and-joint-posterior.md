# Diverse local numerator banks: posterior probability and retained cost

Date: 2026-12-06. Author: `shared_field_retained_measure`.

Independent finite public multipliers can make the normalized product-weight posterior concentrate on proper-divisor indices for balanced odd semiprimes. This holds for most banks under the original uniform bank law, not just for a law reweighted by the normalizer. A factor row supplies a positive contribution for every bank. Nevertheless the acquired rejection proposal takes order `H` proposals below. Normalized success does not supply quarter-cost factoring.

## 1. Exact finite setting

Let `N=pq`, with odd primes `p<q<2p`, and `H=ceil(sqrt(N))`. Take rational `1<=V<=H` and positive integers `t,K`. Write

\[
A(x)=(x^{1/2}+x^{3/2})e^{-\pi(x+x^{-1})},\quad
A_h=A(h/H),\quad q_h=e^{-H/(Vh)},\quad e(x)=e^{2\pi ix}.
\]

For a public integer `a>=0`, the actual local coefficient is

\[
B_h(aN)=(1-q_h)\sum_{\substack{l\ge0\\(l,h)=1}}q_h^l e(aNl/h).
\tag{1}
\]

All wraps are retained; `B_1(aN)=1`. For `h>1`, put `p_{h,r}=(1-q_h)q_h^r/(1-q_h^h)`, for `1<=r<h`. Then

\[
B_h(aN)=\sum_{\substack{1\le r<h\\(r,h)=1}}p_{h,r}e(aNr/h).
\tag{2}
\]

The admitted weights sum to at most one, so `|B_h(aN)|<=1`. This is the completed numerator-averaging law; no independent phases within a row are introduced.

Draw `a=(a_1,...,a_t)` with independent uniform coordinates in `{0,...,K-1}`. Call this prior `mu`, and define

\[
w_{\mathbf a}(h)=A_h^2\prod_{i=1}^t|B_h(a_iN)|^2,\qquad
Z_{\mathbf a}=\sum_{h\ge1}w_{\mathbf a}(h).
\tag{3}
\]

There is only one factor `A_h^2`. Partition the normalizer as

\[
C_{\mathbf a}=\sum_{(h,N)=1}w_{\mathbf a}(h),\quad
G_{\mathbf a}=\sum_{1<(h,N)<N}w_{\mathbf a}(h),\quad
D_{\mathbf a}=\sum_{N\mid h}w_{\mathbf a}(h),\quad
Z_{\mathbf a}=C_{\mathbf a}+G_{\mathbf a}+D_{\mathbf a}.
\tag{4}
\]

All sums converge absolutely. The statistical argument does not assume a free sampler for (3) normalized by `Z_a`.

## 2. Periodic second moment and finite-bank error

Let `d_h=h/(h,N)`. Uniform averaging over `a mod h` retains precisely pairs with `r=r' mod d_h`. For `h>1`,

\[
R_h:=\mathbb E_{a\bmod h}|B_h(aN)|^2
=\sum_{u\bmod d_h}
\left(\sum_{\substack{1\le r<h\\(r,h)=1\\r=u\ (d_h)}}p_{h,r}\right)^2.
\tag{5}
\]

Set `R_1=1`. For coprime `h>1` this is the sum of individual `p_{h,r}^2`; for `h|N` it is the square of the total admitted mass. General gcd classes are not discarded.

Let `R_{h,K}=K^{-1} sum_{0<=a<K}|B_h(aN)|^2`. Resonant pairs agree exactly in this average. Every other rational phase has denominator dividing `d_h`, so its geometric average has magnitude at most `min(1,d_h/K)`. The nonnegative pair weights sum to at most one. Therefore

\[
|R_{h,K}-R_h|\le\min(1,d_h/K)\le h/K.\tag{6}
\]

At `h=1` the discrepancy is zero. There is no factor for the number of residues. Equivalently the bounded sequence has period `d_h`, and complete periods give the same error bound. The one public size `K` need not be divisible by any unknown row period.

The only independence used is between multiplier coordinates:

\[
\mathbb E_\mu w_{\mathbf a}(h)=A_h^2R_{h,K}^{\,t}.\tag{7}
\]

Different rows share the same bank; linearity and nonnegativity, not row independence, justify summation.

## 3. All coprime rows, including the small ones

Put `x=h/H` and `Q=q_h^h=e^{-H/V}<=e^{-1}<1/2`. For coprime `h>1`,

\[
R_h\le\frac{(1-q_h)^2}{(1-Q)^2}\frac{q_h^2}{1-q_h^2}
\le4(1-q_h)\le\frac4{Vx}.\tag{8}
\]

The final bound also covers `h=1`, since `V<=H`. All second moments lie in `[0,1]`, so `|R_{h,K}^t-R_h^t|<=t h/K`.

The useful weight estimates are

\[
\sum_{h\ge1}A(h/H)^2(h/H)^{-t}\le4H(t+1)^t,
\qquad \sum_{h\ge1}hA_h^2\le H^2.\tag{9}
\]

For the first, expand `A(x)^2x^{-t}` as `(x^{1-t}+2x^{2-t}+x^{3-t}) exp[-2pi(x+x^{-1})]`. For `x>=1` the polynomial is at most `4x^2` and `x^2e^{-5x}<=1`. For `x<=1` it is at most `4x^{-t}`; setting `u=1/x` gives `u^t e^{-5u}<=(t/(5e))^t<=(t+1)^t`. Since `2pi-1>5`, both ranges are bounded by `4(t+1)^t exp[-x-x^{-1}]`. Sum `exp(-h/H)` to obtain the first bound. For the second use the completed envelope `A(x)<=2e^{-x}` and

\[
4\sum_{h\ge1}h e^{-2h/H}=1/\sinh^2(1/H)\le H^2.
\]

Combining (6)--(9) proves the finite inequality

\[
\boxed{\displaystyle
\mathbb E_\mu C_{\mathbf a}\le
\beta:=4H\left(\frac{4(t+1)}V\right)^t+\frac{tH^2}{K}.}
\tag{10}
\]

The factor `(t+1)^t` pays the small spatial rows; a central-row heuristic alone does not establish (10).

## 4. A pointwise factor floor

Also assume `V>=16t`. For every multiplier, the prime row has phases identically one. Deleting precisely the multiples of `p` gives

\[
B_p(aN)=\frac{q_p-Q}{1-Q}
=1-\frac{1-q_p}{1-Q}\ge1-4/V.\tag{11}
\]

Indeed `p/H in [1/2,1]`, `1-q_p<=2/V`, and `1-Q>1/2`. On `[1/2,1]`, `sqrt(x)+x^{3/2}>1` and `x+x^{-1}<=5/2`; using `pi<4`, `e<3` gives `A(x)^2>=3^{-20}`. Bernoulli's inequality gives `B_p(aN)^{2t}>=1-8t/V>=1/2`. Thus for **every** bank,

\[
G_{\mathbf a}\ge g_0:=\tfrac12\,3^{-20}>0.\tag{12}
\]

No successful-bank conditioning is used. The envelope also gives, uniformly in the bank,

\[
D_{\mathbf a}\le D_0:=\frac4{e^{2N/H}-1},\qquad G_{\mathbf a}\le8.
\tag{13}
\]

For the second inequality, summing on multiples of `p` or `q` gives at most `8/(e-1)<8`, since both ratios to `H` are at least `1/2`. Overcounting the intersection is harmless.

## 5. The uniform-bank and joint-weighted laws

Every separately normalized posterior is well defined. Its failure probability is `F(a)=(C_a+D_a)/Z_a`. The pointwise floor proves

\[
\mathbb E_\mu F(\mathbf a)\le\frac{\beta+D_0}{g_0},\qquad
\Pr_\mu\{F(\mathbf a)>\delta\}
\le\frac{\beta+D_0}{g_0\delta}\quad(\delta>0).
\tag{14}
\]

Bounds may be capped by one. This is not a ratio-of-expectations argument: it applies to banks drawn uniformly once and then separately normalized. The different joint law proportional to `mu(a)w_a(h)` has factor probability `E_mu G_a/E_mu Z_a`; it obeys the same success lower bound because `E_mu Z_a>=g_0`, but its bank marginal is proportional to `mu(a)Z_a`. Neither equality of the two laws nor independence of their normalizers is presumed.

## 6. A concrete finite family

Take `1<V<=H` and define

\[
K=N^2,\qquad t=\min\{m\ge1:V^m\ge H^2\}.
\tag{15}
\]

Impose the decidable guard `[4(t+1)]^4<=V`. This implies `V>=16t` and `4(t+1)/V<=V^{-3/4}`, hence

\[
\beta\le4H^{-1/2}+tH^2/N^2.\tag{16}
\]

All comparisons are exact rational/integer comparisons. A uniform bank costs expected `O(t log K)` fair bits and polynomial written setup, without enumerating `K` or row periods. Zero and nonunit multipliers are included.

For fixed `c,C>0`, every envelope `exp(c Q_N)<=V<=exp(C Q_N)`, where `Q_N=(log N)^{1/4}(log log N)^{3/4}`, eventually meets these guards. Then `t=O(log H/log V)`, the bound (16) tends to zero, and `D_0` tends to zero exponentially in `H`. Equation (14) yields average posterior success tending to one and high prior probability of a bank with high posterior success. It does not price a posterior draw at quarter cost.

## 7. The acquired proposal and its retained-bank invoice

Reuse the completed factored-frequency proposal and its exact coefficient evaluations: draw `B>=0` with mass `2^{-B-1}`, draw a uniform factored integer in `BH<h<=(B+1)H`, and multiply the acceptance weights to obtain

\[
\frac{2^B}{4}A_h^2\prod_{i=1}^t|B_h(a_iN)|^2.
\tag{17}
\]

This is at most one because `|B_h|<=1` and `A(x)<=2e^{-x}`. For a fixed bank its raw accepted mass at `h` is exactly `w_a(h)/(8H)`. The expected number of independent proposals until acceptance is therefore

\[
8H/Z_{\mathbf a}.\tag{18}
\]

This formula does not require knowing the normalizer. The bank is held fixed during these retries. Its factor floor guarantees termination with finite mean in the present domain, but does not make (18) small.

The coefficient evaluation in the acquired construction is the finite factored-row formula

\[
B_h(aN)=(1-q_h)\sum_{d\mid h}
\frac{\mu(d)}{1-q_h^d e(aNd/h)}\quad(h>1),
\]

with `h=1` treated separately. Its denominators are bounded away from zero by `min(1,Hd/(Vh))/2`. Thus its written precision depends polynomially on `log N,log h,bits(V),log K`, rather than numerical `a`. Evaluate the `t` factors with sufficient guard precision; products of real factors in `[0,1]` accumulate at most the sum of their individual errors. Exact interval comparison against fresh random bits pays all refinements, as in the completed construction. Divisor enumeration costs `tau(h)` times polynomial written work, whose expectation under the factored-shell proposal is polynomial. All rejected interval draws and coefficient tests remain charged. This row evaluation is not a quarter-cost evaluation of the coherent whole reading with numerator `aN`; the older caveat about that different operation remains in force.

Consequently the bit-cost upper bound for a fixed bank is `(8H/Z_a)` times a uniform polynomial in `t,log K,log N,bits(V)`, plus bank setup. The independence used to charge retries is between the past and a fresh proposal; cost and acceptance inside a proposal need not be independent.

If a bank is drawn once from `mu` and held through retries, its marginal after eventual acceptance remains `mu`, and the mean proposal count is

\[
8H\mathbb E_\mu[1/Z_{\mathbf a}].\tag{19}
\]

If instead a fresh bank is redrawn on **each** proposal, the mean count is `8H/E_mu Z_a`, and the accepted bank has law `mu(a)Z_a/E_mu Z_a`. Its conditional row law is still `w_a/Z_a`. These are distinct measures and distinct expected costs.

In the concrete family, (10), (12), and (13) give

\[
g_0\le Z_{\mathbf a},\qquad
\mathbb E_\mu Z_{\mathbf a}\le8+\beta+D_0,
\]

so Jensen's inequality yields the explicit bounds

\[
\frac{8H}{8+\beta+D_0}
\le8H\mathbb E_\mu[1/Z_{\mathbf a}]\le\frac{8H}{g_0}.
\tag{20}
\]

The redrawn-bank count has the same two bounds. Thus both versions require `Theta(H)` proposals when (16) tends to zero, despite their high posterior factor success. This is a count for these specified acquired rejection policies, with bit-cost upper `H` times a polynomial in the written bank inputs. It is not a lower bound for arbitrary acquisition methods or factoring algorithms. Other factor exits and joint arithmetic use of intermediate data are not bounded here.

## 8. Provenance, contributions, and scope

The completed inputs, all read ENTIRE by the author, are:

- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/numerator-averaging-of-local-primitive-readings.md`: 9,229 bytes, SHA256 `ebce5a868fa7b21754881446506559deb8023c30f451fd904bff6f70ca636dbc`. This already proves the exact grouped second moment and finite-bank discrepancy; equations (5)--(6) are credited to it.
- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/exact-local-angular-frequency-power-sampling.md`: 9,025 bytes, SHA256 `386ffacb35b2b4043a8c3d8ced58f10d528d247d31ab3389fc757761295ea74b`. This supplies the factored-shell proposal, finite geometric row evaluation, exact real acceptance, and expected divisor-enumeration invoice.
- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/local-angular-reading-spatial-power-sampler.md`: 13,532 bytes, SHA256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`. This supplies the weight-envelope provenance. Its norm lower bound for one local reading is not assumed for the product bank.

The new application here is the all-row independent-bank product bound, the bank-uniform factor floor, and their transfer to separately normalized posteriors. The proof uses elementary finite geometric sums, positive expectations, Bernoulli's inequality, and Markov/Jensen inequalities. It needs no prime distribution theorem or independent-phase approximation. The stronger norm guard in the original single-frequency theorem is not used to pay a bank normalizer; equations (12) and (18) provide that invoice here.

The parent proposed the diverse-bank question. `shared_field_retained_measure` derived the finite probability argument and authored this note. In direct communication, `shared_coefficient_joint_yield` supplied and checked the held-bank versus redrawn-bank cost distinction and independently prechecked the envelope/moment constants. `expected_lattice_transfer` independently prechecked the finite period, discrepancy, factor-floor, and tail constants. Their eventual whole-file reviews, if completed, are separate receipts; these preliminary checks are not described as whole-file reviews.

The scope is balanced odd semiprimes at the unchanged height `ceil(sqrt(N))`. No all-ratio or arbitrary-composite extension is claimed. The bank setup is inexpensive, but no normalized-success statement removes the row acquisition cost. No source or factoring instance, numerical experiment, build, Git operation, coefficient optimization, or stopped-task/partial input was used. This is an ordinary mathematical proof, not a formal verification or a quarter-exponent factoring result.
