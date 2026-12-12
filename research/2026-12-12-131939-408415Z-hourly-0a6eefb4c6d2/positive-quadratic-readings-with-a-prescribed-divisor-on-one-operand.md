# Positive quadratic readings with a prescribed divisor on one operand

Alexander Kolpakov — Thanksgiving 2026

Fix a cutoff \(t\), an interval \([W,W+B]\) of positive integers, a unit class \(c\bmod M\), and a positive integer \(n\) supplied without its prime factors. Write \(h=t^2-W\), \(P=\sqrt W\), \(G=\sqrt h\), and assume
\[
  1\le B\le h\le W/64,\qquad
  \log(2MW/B)\le c_0(\log W)^{2/3}(\log\log W)^{1/3}                 \tag{1}
\]
for a sufficiently small absolute \(c_0\). A witness for an odd nonsquare \(w\in[W,W+B]\), \(w\equiv c\bmod M\), is an unordered factorization \(de=w,\ d+e\le2t\). Consider exactly the moduli admitting a witness with \(n\mid d\) or \(n\mid e\). We can decide emptiness, sample a uniformly random modulus from this set with a conditionally uniform witness of the specified kind, and estimate the set's cardinality to relative error. This imposes divisibility on a physical operand at the start of each proposal.

For \(L=1+\lceil\log_2(2W)\rceil\), \(z=1+\log(P/G)\), the sampler's expected bit work is
\[
       \operatorname{poly}(L+\operatorname{bitlen}(n)+\operatorname{bitlen}(M))
       \exp\!\left(O((\log(2L))^2+\sqrt{z\log(2z)})\right).           \tag{2}
\]
In particular (2) costs \(\exp(O((\log W)^{1/4}(\log\log W)^{3/4}))\) up to polynomial input work if \(\log(P/G)\le C\sqrt{\log W\log\log W}\). For fixed \(\epsilon>0\) and \(n\le P^{1-\epsilon}\), the expected cost is polynomial under (1) with \(c_0\) sufficiently small in terms of \(\epsilon\). In this last range the output also includes the prime factorization of \(w/n\). For a relative count with tolerance \(\xi\) and failure probability \(\delta\), multiply the work by \(O(\xi^{-2}\log(1/\delta))\) for \(0<\xi,\delta<1/2\).

The [fixed-cutoff progression sampler](https://github.com/sashakolpakov/wimmelbilder/blob/db413e01492c86648861e67ce17d202326f29616/research/2026-12-12-131618-860861Z-hourly-a50ac16a6116/factored-progressions-and-positive-quadratic-readings-at-a-prescribed-cutoff.md) gives the unconstrained positive population. Its unit-class theorem is used for one coordinate below. To sample its other coordinate we also use the [unconditional short-interval factored sampler](https://github.com/sashakolpakov/wimmelbilder/blob/df614e5334896b8527b3cde5217c6bc239d7dbad/research/2026-12-12-131130-042860Z-hourly-810307905a9b/sampling-factored-integers-in-short-intervals-and-positive-quadratic-readings.md).

## Oriented proposals and their multiplicity

Let \(M'=\mathrm{lcm}(2,M)\). Oddness and the specified class lift to a single unit class \(c'\bmod M'\). If \(\gcd(n,M')>1\) the required set is empty. Write the oriented operands as \(d=na,\ b\). Necessarily \(d(2t-d)\ge W\), so \(a\) belongs to the integer interval
\[
 {\cal A}=[\lceil(t-\lfloor G\rfloor)/n\rceil,\
             \lfloor(t+\lfloor G\rfloor)/n\rfloor]\cap\mathbb Z_{>0}.
\]
Put \(H=|{\cal A}|\); an empty interval certifies emptiness. At \(a\in{\cal A}\) with \(\gcd(d,M')=1\) the exact legal partners, before excluding squares, are
\[
 b\equiv c'/d\bmod M',\quad
 \lceil W/d\rceil\le b\le\min(\lfloor(W+B)/d\rfloor,\ 2t-d).          \tag{3}
\]
All nonempty coordinates have \(d,b\asymp P\). For a legal \(w=nm\) let
\[
 {\cal T}(m)=\{a\in{\cal A}:a\mid m,\ na+m/a\le2t\},\qquad K=|{\cal T}(m)|.
\]
Every member yields an oriented witness, and these are all the orientations. Once a legal oriented proposal has constant absolute mass, accepting it with probability \(1/K\) gives equal absolute mass for each qualifying \(w\). To return a uniformly random **unordered** eligible witness, form the pairs \(\{na,m/a\}\) for all members of \({\cal T}(m)\), deduplicate and choose uniformly. This handles moduli for which one representation has two permitted orientations and another has only one.

## When there are few candidate native multiples

Set \(s=\lceil\log_2(2L)\rceil\) and \(H_0=2^{64(s+1)^2}\). If \(H\le H_0\), enumerate \({\cal A}\). For each unit \(d\) compute the progression length \(N_a\) in (3). Remove a singleton if it produces a square \(db\). For all sufficiently large \(W\), \(M'=W^{o(1)}<2\sqrt b\) throughout each nonempty range, by (1). Two consecutive terms cannot both produce squares: writing \(D\) for the squarefree kernel of \(d\), the exceptional \(b\)'s have the form \(D v^2\), separated by more than \(2\sqrt b\) after any such \(b\). Testing an individual square uses integer square root. Thus the remaining progression of length at least two has a nonsquare fraction at least \(1/3\).

Let \(E=\sum_a N_a\) after the singleton removal. Zero \(E\) certifies emptiness. Otherwise choose \(a\) with probability \(N_a/E\), draw a uniform partner from its progression, reject squares and use the \(1/K\) correction. Compute \({\cal T}(m)\) by scanning \({\cal A}\) and dividing \(m=w/n\). The absolute chance per attempt of each output modulus is \(1/E\); success is at least \(1/(3H)\). This takes \(O((1+H)^2\operatorname{polylog}(2WnM))\) expected work and uses numerical witnesses only. Bounded exceptional \(W\) may be handled by direct enumeration.

## When there are many candidate native multiples

For \(H>H_0\), draw a uniform **factored** \(a\) in \({\cal A}\). The general factored-interval sampler costs at most \(\exp(O(\sqrt{z\log(2z)}))\) times polynomial bit work: the ratio of interval start to length is \(O(P/G)\), including rounding since \(H>H_0\). For \(n\le P^{1-\epsilon}\), the start has logarithm at least \(\epsilon\log P-O(1)\), and the length has logarithmic resolution \(\log(P/G)+O(1)\le\tfrac12\log(W/B)+O(1)\). In this case (1) and the stronger unit-class sampling theorem at modulus one pay polynomial expected work. Also \(H=W^{\Omega_\epsilon(1)}\) for sufficiently large \(W\), so this is the applicable branch.

Reject \(\gcd(na,M')>1\). Take \(b_0\) the first integer at least \(\lceil W/(na)\rceil\) in its required class. Draw a uniform factored element of \(b_0+M'[0,F-1]\), where \(F=\lceil4B/(M'\lfloor P\rfloor)\rceil+2\). This draw satisfies the unit-class sampling theorem under (1). Formula (3) is covered because \(na\ge t-G\ge7P/8\) and the allowed width is at most \(B/(na)\). Reject partners outside (3) and square products. All legal oriented pairs have absolute mass \(1/(HF)\). The complete factorization of \(m=ab\) comes from these two draws.

Two estimates keep the expected work polynomial apart from the price of the initial \(a\). First, the legal middle interval \(t-G/2\le na\le t-G/3\) occupies a constant fraction of \({\cal A}\). Its relative population of units modulo \(M'\) is at least an inverse polynomial in \(L\), even if \(M'\) itself exceeds \(H\). To see this without factoring \(M'\), write \(S=\sum_{\ell\mid M'}1/\ell\) over distinct primes. For large \(W\), \(\omega(M')\le L\), hence \(S\le \log(1+L)\le s\) by ordering the primes. The full unit density is at least \(\exp(-2S)\). Truncate inclusion-exclusion after the first odd order \(k\ge16s\). The error in the complete-period lower Bonferroni bound is at most \(S^{k+1}/(k+1)!\le(e/16)^{16s}\). For a consecutive interval, each divisor count differs from its length divided by that divisor by at most one. There are at most \((1+L)^{k+1}\) floor errors. Since the middle interval has length \(\gg H>cH_0\) for an absolute \(c>0\), the fraction of units is \(\gg \exp(-2s)\). This estimate is only used in the proof.

On that middle interval, \(d(2t-d)-W\ge3h/4\). Partners between \(W/d\) and \((W+B/4)/d\) therefore verify the sum constraint, and include \(\gg B/(M'P)\) consecutive terms of the permitted progression. Their number is \(P^{1-o(1)}\); at most \(O(\sqrt P)\) are excluded by squareness. Thus an inverse polynomial fraction of all proposals is legal.

Second, uniformly given each \(a\), the proposed unit progression has \(\mathbb E[\tau(b)\mid a]=O(\log(2P))\). Indeed any factor pair of \(b=O(P)\) has a factor \(v=O(\sqrt P)\), coprime to \(M'\), and the number of its multiples in this progression is at most \(1+F/v\). Here \(F\gg\sqrt P\). If \(H\ge\sqrt{\max{\cal A}}\), the same divisor-pair argument gives \(\mathbb E\tau(a)=O(\log(2P))\). In this case enumerate all divisors of \(ab\) from their known factorizations and filter to obtain \({\cal T}(m)\). The mean work and the mean \(K\), counted as zero on illegal proposals, are polynomial in \(L\).

If \(H<\sqrt{\max{\cal A}}\), the interval \({\cal A}\) is narrow enough to list only its relevant divisors. Enumerate each \(g\mid b\); for a possible \(a'=gx\) list \(x\mid a\) with \(gx\in{\cal A}\) and keep \(\gcd(x,b/g)=1\). This gives \(g=\gcd(a',b)\) uniquely, even for overlapping prime factors of \(a,b\). Inside a band \(2^i\le x<2^{i+1}\), the interval has \(O(1+(H/a)2^i)\) integers, since all elements of \({\cal A}\) are comparable to \(a\). The binary divisor-window algorithm lists roots in blocks of \(2^{\lfloor i^2/\operatorname{bitlen}(a)\rfloor}\) integers at polynomial bit cost each. There are \(O(1+(H/a)a^{1/4})=O(1)\) blocks per divisor \(g\) and only a bounded number of bands. The expected listing work and \(K\) are again polynomial using the conditional mean of \(\tau(b)\). [Divisor search on a supplied cofactor, including the overlap guard](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md)

Cauchy–Schwarz bounds the acceptance probability below by \(\Pr(\mathrm{legal})^2/\mathbb E[{\bf1}_{\mathrm{legal}}K]\). The preceding estimates bound its reciprocal by a polynomial in \(L\), proving nonemptiness and (2) in this branch. In either branch the known proposal denominator, \(E\) or \(HF\), times the acceptance probability is the exact population size. Repeating independent attempts until a sufficiently large constant times \(\xi^{-2}\log(1/\delta)\) successes and applying the usual two binomial tail bounds gives the stated relative estimate.

## The part of the positive population that reveals a factor

For a positive \(w\) divisible by \(n\) with no witness carrying all of \(n\) on one operand, every witness gives a proper nontrivial gcd with \(n\). If one operand were coprime to \(n\), \(n\) would divide the other operand. In particular, when \(t+\sqrt h<n\), the entire positive population on multiples of \(n\) has this property because both operands are below \(n\).

Such boxes exist for every sufficiently rough odd composite. After stripping primes up to \(10^5\), write \(n=pq\) with \(p\) the least prime factor, possibly dividing \(q\). Choose \(t=\lfloor n/2\rfloor,\ W=\lfloor99t^2/100\rfloor,\ B=\lfloor t^2/200\rfloor,\ M=1\). These parameters meet (1) for all sufficiently large \(n\) and satisfy \(t+\sqrt h<n\). To check existence, take \(d,e\) as the largest \(p\)-multiple congruent to one modulo four and the largest \(q\)-multiple congruent to three modulo four, respectively, below or at \(255t/256\). Both differ from that center by less than \(4q<0.0001t\). Their product lies between \(0.99t^2+1\) and \(0.995t^2-1\) for all large \(n\); it is \(3\bmod4\), divisible by \(n\), and \(d+e\le2t\). Thus a routine returning even one numerical witness from the whole positive-multiple population in every such box would split every residual composite. The construction uses the hidden \(p\) only to prove that a witness exists. No bound on the proportion of factor-revealing moduli in a box that also contains the sampled stratum is needed.

## Finite controls

The direct integer checker used 210 compatible boxes and 30 excluded by their congruence. It found 712 qualifying modulus occurrences, including 351 in which at least one unordered witness had both orientations. The two proposal calculations gave 1,424 exact absolute-mass comparisons. Independent difference-of-squares enumeration verified the support. The split-only construction passed all 28 products with repetitions of seven specified primes, including seven prime squares. The fixtures check the laws and endpoint arithmetic. The asymptotic sampling and lattice costs are supplied by the cited theorems.
