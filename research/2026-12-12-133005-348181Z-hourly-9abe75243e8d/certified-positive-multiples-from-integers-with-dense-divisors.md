# Certified positive multiples from integers with dense divisors

Alexander Kolpakov — Thanksgiving 2026

For an odd nonsquare \(w\), write \(J(w)=\min_{de=w}(d+e)/2\) over positive factors. A certificate that \(J(w)\le t\) can be sampled even in boxes where returning *any* attaining or admissible pair splits the input. We construct an exactly uniform, efficiently recognizable subset of size \(\gg n/\log n\) in a box containing \(\Theta(n)\) multiples of an unfactored \(n\). The sampler supplies the complete prime factorization of \(w/n\). A tunable variant certifies a finer numerical upper bound on \(J(w)\) and supports exact divisor-rank queries on the whole multiplier.

Take an odd composite \(n\) after trial division through \(10^5\). Throughout, \(n\) is sufficiently large. All arguments allow repeated prime factors, including prime powers. Put
\[
 t=\lfloor n/2\rfloor,\quad W=\lfloor99t^2/100\rfloor,\quad
 B=\lfloor t^2/200\rfloor .
\]
If \(W\le w\le W+B\) and \(de=w,\ d+e\le2t\), then both operands are at most \(t+\sqrt{t^2-W}<n\). For \(n\mid w\) each operand must therefore have a proper nontrivial gcd with \(n\). An exact \(J(w)\le t\) gives such an operand as \(J(w)-\sqrt{J(w)^2-w}\). These boxes and their factor-revealing witnesses occur in the [prescribed-operand construction](https://github.com/sashakolpakov/wimmelbilder/blob/a81062ba0f3cd5f6c07e6bbf562166aebf170e77/research/2026-12-12-131939-408415Z-hourly-0a6eefb4c6d2/positive-quadratic-readings-with-a-prescribed-divisor-on-one-operand.md). Here the certificate is computed from the multiplier alone once the input and box are fixed.

## A positive population with known multipliers

Let \(K=\mathrm{lcm}(23,25,\ldots,73)\). The population consists of \(w=nKv\in[W,W+B]\) for which \(w\) is nonsquare and \(v\) is odd with consecutive positive divisors in ratio at most three. Write its known factorization as \(v=\prod_i s_i^{a_i}\), \(s_1<s_2<\cdots\). The exact test for this last property is
\[
       s_i\le3\prod_{j<i}s_j^{a_j}\quad\hbox{for every }i.             \tag{1}
\]
Indeed the intervals \([d,3d]\) over divisors of a prefix \(v_0\) cover \([1,3v_0]\). Appending \(s^a\) gives the union of the corresponding \(s^j\)-dilates for \(0\le j\le a\), which overlap successively if \(s\le3v_0\). If (1) first fails, all divisors below \(s\) divide the preceding prefix, so the gap after that prefix already exceeds three.

Weingartner's Theorem 8, equations (13) and (19), with \(y=3,z=2\), gives the following count of odd integers satisfying (1):
\[
 D(x,3,2)=c_{3,2}\frac{x}{\log(3x)}+O\!\left(\frac{x}{\log^2x}\right),
 \qquad c_{3,2}>0 .
\]
In that theorem \(F(v)/v\) equals the largest consecutive divisor ratio; positivity also follows from \(\prod_{p\le2}(1-1/p)>\prod_{p\le3}(1-1/p)\). Taking endpoint differences works on any interval near \(x\) of fixed positive relative width. For any positive integer \(A\), the \(v\) with \(Av\) square are exactly \(\mathrm{sf}(A)j^2\), where \(\mathrm{sf}\) denotes squarefree kernel. They remove at most \(O(\sqrt{x})\) points below \(O(x)\); the algorithm tests squares by integer square root. [Weingartner, *The Schinzel–Szekeres function*, Theorem 8](https://arxiv.org/pdf/2310.13038)

Draw a uniform factored integer from the inclusive interval
\[
  \left[\left\lceil\frac{W}{nK}\right\rceil,
        \left\lfloor\frac{W+B}{nK}\right\rfloor\right].
\]
Apply the oddness, square and prefix tests above. The interval lies near \(x\asymp n/K\) and has fixed relative width. Rejection thus gives an exactly uniform population of \(\gg n/(K\log n)\) in polynomial expected bit work. Here \(K\) is absolute. One constant-relative interval draw costs polynomial expected work by the [factored-integer sampler](https://github.com/sashakolpakov/wimmelbilder/blob/df614e5334896b8527b3cde5217c6bc239d7dbad/research/2026-12-12-131130-042860Z-hourly-810307905a9b/sampling-factored-integers-in-short-intervals-and-positive-quadratic-readings.md). Neither a congruence condition on \(v\bmod4\) nor a test involving the unknown primes of \(n\) is required.

To prove positivity, let \(p\) be the least prime divisor, \(q=n/p\), \(k=Kv\), and \(b_*=p\sqrt{k/n}\). The desired operands have the form \(qb,p(k/b)\). Their half-sum divided by \(\sqrt w\) equals \(\tfrac12(b/b_*+b_*/b)\). We have \(1\le b_*/24\le v\) for sufficiently large \(n\): \(b_*\asymp p/2\), \(p>10^5\), \(p\le\sqrt n\), and \(v\asymp n/K\). Choose the largest \(d\mid v\) below or at \(b_*/24\). Condition (1) puts \(b_*/d\) in \([24,72]\). A nearest odd integer \(u\in[23,73]\) divides \(K\); \(b=ud\) divides \(k\) even if the two factors overlap. Thus \(23/24\le b/b_*\le25/24\), and the certified upper endpoint is
\[
 J(w)\le \frac12\left(\frac{23}{24}+\frac{24}{23}\right)\sqrt w<t.
                                                                    \tag{2}
\]
The algorithm never chooses this \(d\) or sees \(p\). An exact earliest-cutoff routine correct on a constant fraction of the returned labels would split every residual \(n\) in a constant expected number of verified calls. A returned candidate is tested by its discriminant and the gcds.

## Refining the cutoff and retaining a full divisor rank

Replace \(K\) by the factored pad \(M=B_0^j\prod_{i=1}^j P_i\), \(B_0=3^{8j+10}\), of the [ranked prime-pad theorem](https://github.com/sashakolpakov/wimmelbilder/blob/08ddbac9cb4b6eca59621244aef9c1b72ac9c78c/research/2026-12-12-123858-715746Z-hourly-4d467b5b3bf9/ranked-divisors-of-a-prime-pad-for-one-modulus-factor-recovery.md). Its construction yields distinct known primes, \(\log M=\Theta(j^2)\), in polynomial expected work. For every \(|s|\le\log3\) it certifies divisors \(D,E\) with \(DE=M,\ |\log(D/E)-s|\le2^{1-j}\). This is a prior grid result. Fix a returned pad, \(j\ge4,\ M^4\le n\), and suppose some divisor \(p\mid n\) satisfies \(3\sqrt M\le p\le\sqrt n\). This promise holds, for example, on balanced semiprimes for all sufficiently large \(n\); a trial bound through \(\lceil3\sqrt M\rceil\) suffices on arbitrary composites, returning a factor on a hit. If a sampled pad reveals a factor by gcd one may also stop with it. The sample-law statement conditions only on the fixed pad and the stated input promise.

Use exactly the preceding uniform sampling rule with \(K=M\). Its population has size \(\gg n/(M\log n)\), and its expected generation work remains polynomial because it samples \(v\) on the scaled interval directly. The implied lower bound on acceptance is uniform in these pads: \(x\asymp n/M\ge c n^{3/4}\) and the relative interval width is fixed. Let \(b_*=p\sqrt{Mv/n}\). Now \(b_*/\sqrt M=p\sqrt{v/n}\in[1,v]\) for large \(n\), by the promise, the lower bound \(v\ge0.24n/M\), and \(p\le\sqrt n\). A nearest divisor \(d\mid v\) in logarithmic distance has \(|\log(b_*/(d\sqrt M))|\le\tfrac12\log3\). Apply the pad with \(s=2\log(b_*/(d\sqrt M))\); \(b=dD\mid Mv\) then satisfies \(|\log(b/b_*)|\le2^{-j}\). Consequently
\[
 \sqrt w\le J(w)\le\sqrt w\cosh(2^{-j})<t,\qquad
 0\le J(w)^2/w-1\le4^{1-j}.                                      \tag{3}
\]
The strict inequality uses \(j\ge4\) and \(w\le0.995t^2\). Suitable choices \(j\asymp\sqrt{\log\log n}\) keep \(M\) polylogarithmic, hence preserve inverse-polylogarithmic population density, polynomial trial work on arbitrary inputs, and a shrinking relative cutoff error. Under balance one can instead take \(j\asymp_\delta\sqrt{\log n}\) with \(M\le n^\delta,\ 0<\delta\le1/4\). This gives \(\gg n^{1-\delta}/\log n\) certified moduli and relative squared error \(\exp(-\Omega_\delta(\sqrt{\log n}))\).

The multiplier \(k=Mv\) admits exact divisor ranks in polynomial *expected* bit work at every supplied threshold \(X\). Among the accepted \(v\) the mean number of divisors is \(O(\log^2 n)\): on the fixed-relative proposal interval the unrestricted mean is \(O(\log n)\) by \(\sum_{d\le O(x)}\lfloor O(x)/d\rfloor=O(x\log x)\), and acceptance costs one logarithm. For each \(g\mid v\) remove from \(M\) every prime power whose prime divides \(v/g\); call the result \(M_g\). Then
\[
   R_k(X)=\sum_{g\mid v}R_{M_g}(\lfloor X/g\rfloor),\qquad
   R_a(y)=\#\{d:d\mid a,\ d\le y\}.                               \tag{4}
\]
For a divisor \(b\mid Mv\), the unique index is \(g=\gcd(b,v)\); \(b/g\mid M\) and \(\gcd(b/g,v/g)=1\). The converse is immediate. Removing pad primes preserves the strict binary ordering of products of \(P_i/B_0\): their positive logarithms each exceed the sum of all later ones. All subset products remain below four. Accordingly the ranked theorem's same layer \(3^\ell\prod_{i\in I}(P_i/B_0)\), binary mask search and binomial popcount prefix work on the surviving indices; the allowable power of three runs either through its original range or only through zero. All subrank calls are polynomial. Any polynomially bounded adaptive list of ranks on the same draw shares this expected-work bound up to its length.

In particular for any **supplied** native allocation \(a\mid n\), the exact earliest half-sum of \((n/a)b,\ a(k/b)\) is computable: find the predecessor and successor divisors of \(k\) around \(a\sqrt{k/n}\) by rank searches, allowing a missing neighbor at the boundary. The half-sum decreases before this point and increases after it. Taking the minimum across all native allocations gives \(J(w)\); the label does not supply the list of native divisors. The width in (3) can still be of order \(\sqrt w\exp(-O(\sqrt{\log w}))\). For perspective the ordinary divisor-window algorithm uses \(O((1+\sqrt{(J-\sqrt w)_+})\operatorname{polylog}w)\) to list near-square witnesses. Even if a balanced \(p\) is sought through a known \(b\) by the relation \(p\approx b\sqrt{n/k}\), a relative \(2^{-j}\) guarantee alone gives a native interval of width \(O(\sqrt n\,2^{-j})\); the binary lattice block near \(\sqrt n\) has width of order \(n^{1/4}\). [Direct and supplied-cofactor divisor windows](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md)

## When a power-scale corridor itself contains few positives

Fix \(0<c<1/2\) and let \(t\asymp n\). Consider any box with \(t^2-W\asymp B\asymp n^{1+2c}\), \(W+B\le t^2\) and \(t+\sqrt{t^2-W}<n\). These comparisons put \(t-\sqrt W\asymp n^{2c}\asymp W^c\). There are \(\asymp n^{2c}\) native multiples. For **every balanced semiprime** \(n=pq,\ p\asymp q\asymp\sqrt n\), including \(p=q\), the fraction admitting a legal pair is
\[
                 O(n^{-c}+n^{c-1/2}).                              \tag{5}
\]
Indeed each legal pair distributes \(p,q\) across its operands, since both are below \(n\). Take \(d\) divisible by \(q\), \(e\) by \(p\), swapping if necessary. The \(d\) window has length \(2\sqrt{t^2-W}=O(n^{1/2+c})\), hence \(O(1+n^c)\) choices; each admissible interval for \(e\) has length at most \(B/d=O(n^{2c})\), hence \(O(1+n^{2c-1/2})\) choices. Count pairs as an upper bound for distinct multiples and divide. For arbitrary composite \(n\), assign its prime-power multiplicities between \(d,e\) and swap to obtain \(d=u a,\ e=v b,\ uv=n,\ u\ge\sqrt n,\ v>1\). The same product bound gives an upper fraction \(O(\tau(n)(n^{-c}+n^{c-1/2}+1/P^-(n)))\), where \(P^-(n)\) is its least prime. This count concerns density in the corridor. It allows algorithms concentrated on a sparse set of positive outputs.

For \(1/4<c<1/2\), the fraction on every balanced semiprime is in fact \(n^{c-1/2+o(1)}\). Write \(G=\sqrt{t^2-W}\). There are \(\gg n^c\) choices \(p\mid d,\ d\equiv1\bmod4\) in \([t-G/2,t-G/3]\); each permits \(\gg n^{2c-1/2}\) choices \(q\mid e,\ e\equiv3\bmod4\) in \([W/d,(W+B/2)/d]\), since \(d(2t-d)\ge W+3G^2/4\). Their products are odd nonsquares. Each \(w=nk\) has at most \(\tau(k)=n^{o(1)}\) such oriented representations, since \(d/p\mid k\) determines \(e\). Here the elementary divisor bound follows by absorbing \(a+1\le s^{\epsilon a}\) for all large primes \(s\) and using a fixed constant for each smaller prime. Divide by the number of native multiples and apply (5). This is a population estimate; the two progressions used in its proof depend on the native factors.

## Finite checks

Direct divisor enumeration verified (1) on all 2,500 odd inputs through 5,000, finding 256 with 3-dense divisors. Twelve fixed-front cases and 36 variable-grid cases checked (2) or (3), the cutoff and the two proper gcds using supplied native allocations in the verifier. The variable-grid fixtures use the deterministic two-copy net with the same ratio guarantee from the [thin-window construction](https://github.com/sashakolpakov/wimmelbilder/blob/e5940509cca0dba182193a67aacf1dca33bcac05/research/2026-12-12-122704-435788Z-hourly-451631bbb1bf/factor-recovery-from-exponentially-thin-quadratic-mean-square-windows.md). An exact narrow-box control found 16 positive occurrences among 179 odd nonsquare native multiples over 45 distinct-prime inputs. Separately, 1,447 named multiplier ranks and 90 supplied-allocation minima matched direct enumeration, with 62 overlapping subpad terms. These finite tests check the certificate, counting and rank identities. The population estimates and large-pad construction use the cited theorems.
