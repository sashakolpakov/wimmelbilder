# Conditional harmonic reports from a hidden temporal grid

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to six, let \(p\) be its least prime divisor, and set \(s=(p-1)/2\). For one uniform \(V\in[0,1)\), consider the temporal coordinates
\[
                 X=\{sV\},\qquad Y=\{(s-1)V\}.                 \tag{1}
\]
The first coordinate is uniform. Given any written rational \(x\in[0,1)\), a signed integer \(k\) in binary, and a written partition of the circle into \(K\) labeled cells using \(T\) disjoint rational interval pieces, there is an exact algorithm for the conditional cell of \(\{kY\}\) given \(X=x\). On a general input it returns either a verified proper divisor of \(n\) or a cell agreeing with the ideal categorical draw on the retained random ticket. On a promised semiprime, including a prime square, it always completes that exact draw. Expected bit work is polynomial in the written input length, \(K,T,\log n\), and \(\log(2+|k|)\). There is no numerical \(|k|\) charge.

The claim concerns one harmonic and one compiled partition. The harmonic and partition may be selected after seeing the first coordinate. Several reports about this same harmonic can be combined by refining their interval endpoints, charging the resulting written partition. Unrestricted adaptive second-coordinate observations are a different contract. Discarding factor exits on general inputs would also change the output law.

## The conditional grid

For every \(x\), use the regular conditional version
\[
 V=(j+x)/s,\qquad j\sim\mathrm{Unif}\{0,\ldots,s-1\}.
\]
This defines the kernel even at a rational \(x\) whose unconditional probability is zero. If \(k\ne0\), put
\[
 g=\gcd(s,|k|),\quad r=s/g,\quad
 \theta=k(s-1)x/s,\quad C=(k/g)(s-1).
\]
Then \(\{kY\}\) is uniform on the \(r\) distinct sites \(\{\theta+j/r\}\), each with multiplicity \(g\) in the original conditional grid. For a half-open ordinary interval \([a,b)\subseteq[0,1)\), its exact mass is
\[
 \frac{\lceil rb-Cx\rceil-\lceil ra-Cx\rceil}{r}.             \tag{2}
\]
Cyclic intervals are split at zero. Thus the discrepancy from interval length is at most \(1/r\); a union of at most \(T\) pieces has discrepancy at most \(T/r\). Formula (2) needs only binary integer arithmetic once \(p\) is known. It includes exact endpoint ties and negative \(k\). For \(k=0\) the reported point is zero and no arithmetic search is needed.

The small-grid condition has an exact arithmetic witness:
\[
 r\le B\quad\Longleftrightarrow\quad
 (p-1)\mid 2|k|t\text{ for some }1\le t\le B.                \tag{3}
\]
Indeed \(s\mid kt\) is equivalent to \(r\mid t\). The useful operation is to exclude the right side without knowing \(p\).

## A Las Vegas exponent exclusion

First test primality and perfect powers. A prime is known, and a nontrivial perfect power supplies a proper divisor. Integer roots for exponents at most \(\operatorname{bitlen}(n)\) suffice. Thus the remaining modulus has at least two distinct odd native primes. For any supplied positive even exponent \(E\), repeat the following pass with fresh randomness:

1. Draw a uniform residue \(a\bmod n\). A proper \(\gcd(a,n)\) is an output; discard \(a=0\) and otherwise continue on a unit.
2. Compute \(d=\gcd(a^E-1,n)\). If \(d=1\), certify that **no** prime \(\ell\mid n\) satisfies \(\ell-1\mid E\). If \(1<d<n\), output that divisor.
3. If \(d=n\), write \(E=2^v u\) with \(u\) odd and test the gcds with \(a^{u2^j}-1\), \(0\le j\le v\), by successive squaring. Output a proper gcd if one occurs; otherwise repeat.

Every certificate is deterministic once its displayed gcd is checked: a prime with \(\ell-1\mid E\) would divide \(a^E-1\) for every unit. A failed pass is merely inconclusive.

Conditional on a uniform unit, a pass terminates with a certificate or factor with probability at least one half. If some native \(\ell-1\nmid E\), the roots of \(z^E=1\) in \(\mathbb F_\ell^\times\) form a proper subgroup and occupy at most half the units. Outside that subgroup the full gcd cannot equal \(n\), so the pass terminates. If every native \(\ell-1\mid E\), a gcd of one is impossible. Conditional on the full congruence \(a^E=1\bmod n\), CRT preserves independence of the local components and leaves their full two-primary subgroups uniform. This remains true at \(\ell^e\): conditioning restricts only the odd-order part, because the complete two-primary order divides \(E\). At each odd native prime the two-adic order has maximum atom at most one half. Two distinct prime components therefore have different two-adic orders with probability at least one half. The halving ladder separates them. If the full congruence did not hold, the earlier gcd was already proper.

Uniform-unit rejection has polynomial expected cost: if \(n\) has \(w\) distinct primes, ordering them gives \(\varphi(n)/n\ge1/(w+1)\ge1/(1+\operatorname{bitlen}(n))\). Each pass uses polynomial bit work in \(\log n+\log E\). The exclusion algorithm therefore has polynomial expected cost, uniformly for every written exponent, with no unproved success condition. This is a certificate-or-divisor operation, not a deterministic test of whether a particular unknown prime is covered. The earlier random-exponent sampler prices factoring a randomly selected prime-power part; here the stopping alternative is the stronger all-prime exclusion certificate. [Random exponent gcds and their halving analysis](https://github.com/sashakolpakov/wimmelbilder/blob/ef7d6318720ca8a8f4f94c015180099ab97dd62e/research/2026-12-12-084007-064546Z-hourly-4ee529537721/conditioning-polynomial-observations-at-modular-powers.md).

## Retaining the categorical ticket

Form the uniform-circle label probabilities and their cumulative boundaries in the supplied label order. Retain one independent uniform binary ticket \(Z\). At stages \(B=1,2,4,\ldots\), capped at \(R=\lfloor\sqrt n\rfloor\), exclude the exponents \(2|k|t\) for all previously untested \(t\le B\). Stop immediately on a divisor. All successful exclusions certify \(r>B\), so each true cumulative probability lies within \(T/B\) of its public uniform-circle value.

At stage \(B\), inspect enough ticket bits that its enclosure has width at most \(1/(8KB)\). If the enclosure is at distance greater than \(T/B\) from every internal public cumulative boundary, its reference label equals the true label. Return it without knowing \(p\). A one-label partition is immediate. A stage at \(B\ge R\) cannot finish all exclusions: the true \(r\le s<R\) supplies an exponent in (3), for which a certificate is impossible and the Las Vegas procedure must return a divisor.

At a reached stage \(B\ge2\), absence of an earlier return implies that the original ticket approached a public boundary within \(O(T/B)\). This event has probability \(O(\min(1,KT/B))\). The stage has at most \(B\) exponent tests, each with \(\log E=O(\log(2+|k|)+\log n)\) and uniformly polynomial expected work, even after the preceding history. Summing over \(O(\log n)\) stages proves the claimed polynomial expectation. The bound charges all failed passes and all earlier exclusions. It does not assume that a useful exponent was supplied.

On a semiprime, any proper divisor determines its least prime by one comparison, including the perfect-power preprocessing case. Compute all true cumulative probabilities from (2), and finish the comparison using the same ticket. These are rational counts with denominator \(r\); their acquisition is polynomial in the binary input size, not in \(r\). Refining the retained ticket has the usual geometric tail about the finitely many true boundaries. A branch chosen using an earlier ticket prefix does not invalidate that unconditional tail bound.

## A full first coordinate and physical pads

The finite-input theorem accepts an arbitrary rational \(x\). There is also a joint version returning a uniform real \(X\) as a lazy binary stream. A caller may inspect a finite prefix before supplying \(k\) and the rational partition; its own work and the inspected prefix are charged. The returned label then has the exact conditional law. After a factor, the ceilings in (2) change only where an integer multiple \(Cx\) crosses one of finitely many rational translates of the integers. On a previously revealed prefix interval, their number is at most \(O(T(1+|C|\,2^{-b_0}))\), where \(b_0\) is the prefix length. Uniform continuation makes the extra bit depth geometric after \(O(\log(2T)+\log(2+|C|))\) bits. Thus the exact real-coordinate interface also has the stated expected polynomial cost. Values on the measure-zero stream boundaries can instead be handled through the rational-input interface; a completely arbitrary noncomputable real is not a finite input.

For a physical interpretation let a known prime \(m>\sqrt n\) pad the two moduli to \(nm\) and \(3nm\), and use their common rank at address \(nm-1\). With \(q=n/p\), the continuous positions divided by \(m\) have fractional parts \(\{2sqU\}\) and \(\{2(s-1)qU\}\). Taking \(V=\{2qU\}\) gives exactly (1), independently of the padding prime. The physical integer residues are consequently \(\lfloor mX\rfloor\) and \(\lfloor mY\rfloor\). All first-coordinate residues across written pads are functions of the same returned \(X\). Ordinary second-coordinate bins correspond to \(k=1\); a fixed harmonic of the continuous second coordinate has the general form above. Multiplying the already rounded integer residue by \(k\) is a different operation and is not identified with \(\lfloor m\{kY\}\rfloor\).

The result supplies exact conditional interval reports even for a huge binary harmonic. It does not supply the complete second coordinate, unrestricted sequential refinements on a held second coordinate, or a proved way to choose an informative harmonic on every unfactored input. The all-input classical \(L_n[1/4,O(1)]\) factorization goal remains open.

## Registered finite controls

The public reference implementation uses exact rational first coordinates and canonical interval partitions. Its registered suite enumerated 20,080 unit passes in 110 exponent cases on 11 composite inputs, including repeated native powers. Every exclusion certificate and proper divisor was checked directly; the minimum exact terminating fraction was one half. Seven perfect-power controls passed. On primes from 5 through 43, 600 literal conditional grids matched their compressed grids, and 1,800 partition comparisons matched (2), including 1,527 endpoint hits.

There were 1,950 seeded sampler calls checked against exact inversion on the original binary ticket. They produced 945 nonconstant labels (943 completed after factor acquisition and two by the exclusion certificate), 810 general-input factor exits, and 195 public constant labels. The calls included signed harmonics and \(2^{80}+3\). All 75 inconclusive exponent passes were retained and charged in the recorded 1,970 passes. These are finite arithmetic controls, not a runtime extrapolation or an empirical claim about finding useful harmonics. Source, protocol, exact JSON and replay commands are in the accompanying `conditional-grid-evidence` bundle.
