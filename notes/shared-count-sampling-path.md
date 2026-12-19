# From shared conditional counts to verified candidate sampling

The four-state separator representation extends beyond the previous
at-most-two-pin queries. The entire B private validity mask is invariant
on each quotient fiber. Arbitrary pins can therefore be put into an
exact A-side pushforward and multiplied by the restricted B message.
This supplies exact prefix counts, hence uniform unranking of the
84-word boundary relaxation. It is a derived sampling construction;
the experiment proposed below has not been run in this note.

The representation and its acquisition remain those of
[the shared contraction](shared-boundary-tensor.md) and
[the independently replayed four-state quotient](shared-boundary-syndrome-audit.md).
The source is a relaxation of multiplication. Uniformly sampling its
words is a candidate readout, not uniform sampling of genuine factors.

## 1. Arbitrary pins still admit a four-state join

Use separator $s=(u,v,w)=(x_1,x_2,x_3)$ and private pairs
$a=(x_0,x_4)$ and $b=(x_5,x_6)$. Let
\[
 L(s)=(u\oplus v,u\oplus w)=(r,t).
\]
In the original separator index $u+2v+4w$, its fibers are
$\{0,7\},\{2,5\},\{3,4\},\{1,6\}$, in quotient order $r+2t$.
The B equation, with $(e,f)=(x_5,x_6)$, is
\[
 g_B=f(1+r)(1+t+e)\quad\text{over }\mathbb F_2.
\]
Thus its complete four-bit private validity mask, not only its unpinned
count, depends on $L(s)$ alone. Fixing either or both B private bits
preserves this invariance.

A consistent pin map $P$ splits into separator pins $P_s$ and private
pins $P_a,P_b$. Define
\[
\begin{aligned}
 a_P(s)&=[s\text{ satisfies }P_s]
       \#\{a:a\text{ satisfies }P_a,\ g_A(s,a)=0\},\\
 \overline b_P(z)&=\#\{b:b\text{ satisfies }P_b,
                                  \ g_B(z,b)=0\}.
\end{aligned}
\]
The exact number of compatible boundary words is
\[
 Z(P)=\sum_{z\in\mathbb F_2^2}
       \left(\sum_{s:Ls=z}a_P(s)\right)\overline b_P(z). \tag{1}
\]
Every shared pin is imposed once, inside $a_P$. Disjoint private
assignments multiply only after their common separator has been fixed.
No assumption about independence, equal restricted fiber sizes or
pointwise invariance of the pinned A message is used.

This is precisely the finite pushforward identity checked in
[SharedPushforward.lean](../formalization/Wimmelbilder/SharedPushforward.lean).
The proof of B's private-mask invariance is the displayed Boolean
factorization; acquisition of the masks and their concrete indexing are
separately checked arithmetic.

## 2. A bounded prefix-count oracle from the saved masks

For each private pair, a pin pattern determines a four-bit compatibility
mask. Intersecting it with the saved local validity mask and taking a
population count yields the corresponding private count. Formula (1)
then needs at most:

- eight A-mask intersections/population counts and separator-pin tests;
- four B-mask intersections/population counts;
- four two-entry fiber sums, four products and four accumulation additions.

Mask construction and pin validation are additional small, explicit
work. A conservative direct implementation may visit every listed state
rather than skip zero terms. It never enumerates the seven-variable
assignment cube for a query. Source extraction, verification of B's
invariance, mask acquisition, serialization and all inherited source
work remain paid.

For general messages, let $R$ be the quotient-state count, $f$ the largest
fiber size, and $A,B$ the private-domain sizes. With supplied validity
masks, one direct query has
$O(R(fA+B))$ bit work for mask scans, plus the exact count arithmetic
and descriptor/pin work. Faster word population counts are an
implementation option, not an uncharged asymptotic assumption. If
integer count intermediates have at most $H$ bits, a join product costs
$M(H)$ and an addition $O(H)$. Here $R=4,f=2,A=B=4$ and eight bits safely
bound every count; the original input/certificate handling is separate.

Contradictory pins return zero. Unpinned evaluation gives $Z=84$.
At a complete seven-bit assignment, the count is exactly zero or one,
because there are no remaining private or auxiliary assignments.

## 3. Exact unranking and uniformity

Fix the order $x_0,x_1,\ldots,x_6$ before sampling. For a prefix $p$,
write $C(p)=Z(p)$. Since its two next-bit cases partition the same set,
\[
 C(p)=C(p0)+C(p1).
\]
Given an integer rank $j$ with $0\le j<84$, compute $C(p0)$. Choose
zero when $j<C(p0)$; otherwise choose one and replace
$j$ by $j-C(p0)$. Continue for all seven bits. The current rank always
lies in the chosen nonempty block; at the end the count is one and the
remaining rank is zero. Induction on the prefix length proves a
bijection between ranks $0,\ldots,83$ and the satisfying boundary words.
Only seven zero-branch queries are needed; the other branch count is the
current total minus the zero-branch count.

One fresh uniform rank therefore gives one uniform **distinct boundary
word**. Repeated independent ranks give independent words with
replacement; duplicate words must not be silently rejected. A standard
exact integer sampler draws $\lceil\log_2 Z\rceil$ fair bits and rejects
values at least $Z$, with deterministic handling of $Z=1$. It needs fewer
than two attempts on average. For $Z=84$, seven-bit words are accepted
with probability $21/32$, giving mean $32/21$ raw words per rank.

[RankedCandidateSampling.lean](../formalization/Wimmelbilder/RankedCandidateSampling.lean)
checks the exact verified-cardinality and rational $k/Z$ identities for
a supplied bijection from ranks, and the cardinality of a left rank
block. It does not formalize this prefix implementation, a pseudorandom
generator, or independent repeated trials.

The distinct-word premise is material. Counts of auxiliary extensions
can weight different boundary words differently. In that situation an
unranked full assignment is not automatically a uniform distinct
candidate; the success law must use its actual weighted mass or a
separately justified quotient. The present seven-bit representation has
no such extension multiplicity.

## 4. Success probability after compilation

For any fixed acquired candidate support of size $Z>0$, let $k$ of its
distinct candidates pass the original public divisor/class checks.
Uniform unranking gives
\[
 s=\frac{k}{Z},\qquad
 \Pr(\text{at least one success in }t\text{ fresh draws})
       =1-\left(1-\frac{k}{Z}\right)^t.                 \tag{2}
\]
For $k>0$, repeated fresh draws until success need mean $Z/k$ candidate
checks. If compilation costs $C$ and the conditional mean cost of every
next draw, prefix readout and verification is at most $D$, then total
expected work is at most
\[
                         C+D\frac Zk.                 \tag{3}
\]
This bound does not require cost and success within a draw to be
independent: condition on reaching each draw, bound its mean cost, and
sum the geometric reach probabilities. All oracle costs belong in $D$.

In the saved class, a middle-bit word $w$ reconstructs the nine-bit odd
candidate $d=257+2w$. The input $130813$ has two distinct nine-bit prime
factors, so exactly two candidates in the sound 84-word relaxation are
valid divisors. This is a diagnostic/class fact, not an input to the
sampler. The per-draw success is $1/42$, versus $1/64$ for uniform raw
sampling of all 128 odd leading-pinned words. Sixteen independent draws
have success probabilities
\[
 1-(41/42)^{16}\quad\text{and}\quad1-(63/64)^{16},
\]
respectively, and the mean candidate-check counts are 42 and 64.
These are exact ideal-randomness laws. They do not compare end-to-end
runtime: the relaxation had substantial earlier acquisition work, and
raw cover sampling does not pay the prefix-count cost.

## 5. A predetermined bounded comparison, not yet run

Use only the existing public input/class $(N,\alpha,\beta)=(130813,9,9)$
and the fixed quotient/masks. For each seed in $0,1,2,3$, run each method
from a separately initialized generator with that seed:

- rank sampling: accept fresh seven-bit words below 84, then unrank;
- raw cover: use fresh seven-bit words directly as the middle-bit word.

Perform exactly 16 candidate checks per method and seed, including
repeats and checks after an earlier hit. Record the first hit as well as
all outcomes; do not select seeds or stop the declared comparison at a
convenient result. The operational factoring algorithm may stop at its
first verified divisor, but this fixed experiment should retain its full
comparison budget.

Predeclare a cap of 256 raw random words per rank-sampling trial,
112 prefix queries, and 16 divisor checks. The raw-cover trial uses
exactly 16 raw seven-bit words and 16 divisor checks. A
resource exit retains every performed draw/query and is not completed
failure. Query plans must have their own worst-case bounds before
sampling; otherwise output-dependent completion could bias a nominal
uniformity claim. The formulas (2) apply to exact fresh uniform ranks,
not to interpreting four deterministic seeded controls as a probability
estimate. Finite rejection caps are reported separately from that ideal
law.

Each query record should retain its pins, fiber contributions and exact
count; each unranking record its accepted rank, chosen blocks and final
candidate. Verify $1<d<N$, $d\mid N$, and the public length-class
conditions. No known factor is an argument to compilation, sampling,
unranking or acceptance. An independent bounded audit can check every
one of the 84 unranked words for uniqueness and the two local equations;
together with the certified count 84 this proves the bijection without
using full-cube enumeration in production. Such exhaustive validation is
separate charged audit work, not the sixteen-draw procedure.

## 6. The useful-count criterion and the general arithmetic gap

Polynomial conditional counting is not sufficient if the acquired
relaxation has exponentially many candidates and only one or two valid
divisors. Uniform rejection sampling would then retain exponentially
small success probability. A sufficient deterministic criterion is:
publicly acquire a sound distinct-candidate representation with $k>0$,
polynomial compilation/query/verification work, and
$Z/k\le\operatorname{poly}(n)$. For a semiprime class with at most two
valid first factors, a polynomial candidate count is one way to meet it.
An inverse-polynomial valid fraction, rather than low affine rank or
flatness specifically, is the readout condition.

For a randomized presentation or class, the useful event must jointly
include a factor-containing class and adequate valid mass at its cost.
Fresh complete trials with mean cost $\mu_N$ and actual verified-factor
probability $s_N$ suffice if $\mu_N/s_N$ is polynomial uniformly for every
promised fixed $N$. On a suitable public list of $O(n)$ length classes,
uniform class selection loses only that polynomial factor when a useful
actual class is proved to exist. Low counts on empty classes do not
contribute factor success. Reusing a chosen representation requires its
own conditional cost and valid-mass guarantees; averaging over favorable
representations and then treating the retained one as typical is invalid.

This adds a concrete probabilistic readout branch to the roadmap.
Shared counting can supply uniform candidates even when affine and flat
readouts are unavailable. What remains is an arithmetic theorem that the
representation has sufficiently concentrated valid support at its total
acquisition and sampling cost. Neither the count 84 example nor its
finite seeded comparison establishes that theorem.
