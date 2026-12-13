# Jacobi-selected frequencies in the smooth idempotent spectrum

Alexander Kolpakov — Thanksgiving 2026

Let \(n=de\), where \(d,e>1\) are powers of distinct odd primes. Their values are hidden. Supply a unit \(\Delta\) with Jacobi symbol \((\Delta/n)=-1\). One full component then has symbol \(+1\) and the other has symbol \(-1\). If both exponents are even, such a tag cannot exist. Write \(E_d=e(e^{-1}\bmod d)\bmod n\), with \(E_e=1-E_d\bmod n\). For an actual frequency \(h\) with \(1<g=\gcd(h,n)<n\), its tag is \((\Delta/g)\). Computing it at a supplied address already verifies a divisor.

Use the normalized cyclic Fourier transform and the statistic
\[
 D(k)=\tfrac12\log(1+|S_{2k}|^2),\qquad
 S_{2k}=\sum_{x^2=x\bmod n}\exp(2\pi i\,2kx/n).
\]
Here \(|S_{2k}|^2=16w\), where \(w=\cos^2(\pi x)\cos^2(\pi y)\), \(x=2kE_d/n,\ y=2kE_e/n\). For a requested tolerance \(2^{-B}\), take the Taylor polynomial
\[
 P_M(w)=\tfrac12\log9+\tfrac12\sum_{l=1}^M\frac{(-1)^{l+1}}l
                   \left(\frac{16w-8}9\right)^l=\sum_{l=0}^M c_l w^l.
\]
Use the first \(M\) for which \(\delta=9(8/9)^{M+1}/(2(M+1))\le2^{-B-4}\). The uniform error is at most \(\delta\), and \(M=O(B+1)\). For any signed spectral multiplier bounded in magnitude by one, the error in the associated sum of squared Fourier amplitudes is at most \(\delta(2\|D\|_\infty+\delta)<4\delta\), by Parseval and Cauchy–Schwarz. This single estimate is independent of the number of intervals. [Fourier bands and algebraic masks for the idempotents of a composite](https://github.com/sashakolpakov/wimmelbilder/blob/f076574cbbd42eb29fbbc38d0c4a7358eaa0a0ee/research/2026-12-13-000310-444674Z-hourly-c3ad690a3864/direct-fourier-band-sums-for-idempotent-harmonics.md)

### A tagged choice across any written union of intervals

Trial-divide through \(4M\). A hit gives a verified prime divisor. After a miss, the polynomial frequencies \(2jE_d+2sE_e\), \(-M\le j,s\le M\), are all distinct. Exactly one of \(j,s\) is zero at each proper nonunit frequency with nonzero polynomial weight. Orient the names in the proof so that \((\Delta/e)=+1\). Write \(h_j=2jE_d\) on the positive axis and \(h'_j=2jE_e\) on the negative axis. Their common squared coefficient at corresponding nonzero indices is \(a_j=a_{-j}\), with
\[
 a_j=\left|\sum_{l=|j|}^M c_l16^{-l}
          {2l\choose l+j}{2l\choose l}\right|^2,\qquad
 C_M=\sum_{0<|j|\le M}a_j.
\]
All these numbers are rational since the constant logarithm contributes only at zero. The computation has polynomial bit cost in \(B,\log n\).

Let \(I\) be any union of \(K\) written half-open canonical intervals on the circle, of arbitrary total length. Pair index \(j\) on the positive axis with \(-j\) on the negative axis. The paired address is
\[
                         h'_{-j}=h_j-2j\pmod n .
\]
If the interval indicators differ between these sites, one is within circular distance \(2M\) of a boundary of \(I\). Scan every site in the \(2M\)-neighborhoods of the supplied endpoints, testing proper gcds. A discrepancy forces a factor during this scan because both paired sites are proper nonunits. Incidental proper divisors also suffice. Endpoints that coincide after wrapping may be omitted when their two jumps cancel. The work is \(O((1+K)M)\) gcds plus the polynomial coefficient calculation.

After a miss the two tagged axes have exactly equal polynomial energy inside \(I\). Their true energies inside \(I\) therefore differ by at most the requested absolute tolerance. More concretely, the observable accepting a positive tag inside \(I\) **or** a negative tag outside \(I\), always on proper nonunits, has true energy \(C_M\) to the same tolerance. This evaluates a joint tag-and-address mask without knowing either component. The common energy inside an arbitrary wide \(I\) could still depend on the location of the paired sites. For an affine reordering of canonical sites the displacement in the reordered coordinate is \(2jv^{-1}\bmod n\) at stride \(v\). The stated boundary price uses the canonical ordering.

### A directed mask supported at one physical frequency

Impose the three conditions \(h(h-2)=0\bmod n\), \(1<\gcd(h,n)<n\), and \((\Delta/\gcd(h,n))=+1\). At each odd prime power dividing \(n\), every root of this polynomial makes either \(h\) or \(h-2\) vanish, since their difference is a unit. The only four roots are \(0,2,2E_d,2E_e\). The gcd condition removes 0 and 2. The Jacobi condition keeps exactly \(h_*=2E_d\) in the orientation above. This is an exact statement about the physical frequency before any Fourier truncation.

After the small-prime screen, the unique Taylor coefficient there has indices \((1,0)\). Its squared value \(a_1\) is therefore a factor-free \(B\)-bit estimate of the energy of the **whole directed mask**, whose one supported address remains hidden. A small-prime hit also permits the energy itself to be returned. Strip the full power of the found prime from \(n\) and orient the two now known components using the tag. At degree \(l\), in place of the individual binomial factors above use their sums over \(-l\le j,s\le l\) with \(j\equiv1\bmod d,\ s\equiv0\bmod e\). This sums all aliases in polynomial time. The remaining component need not be factored further.

For large prime bases the preceding article gives \(\widehat D(2E_d)\ge(\log3)/864\), so the true singleton energy exceeds \(1.6\cdot10^{-6}\). Small bases can be handled by trial division. If the directed energy in each requested canonical prefix \([0,t)\) could also be acquired to error \(10^{-7}\), its value is within that tolerance of either zero or the full singleton energy. Comparing to \(5\cdot10^{-7}\), binary searching, and verifying the gcd recovers a proper divisor in \(O(\log n)\) readings. The paired-shift proof above uses both signs of \(j\) with equal weights. The directed polynomial selects \(j=1\) alone, so its prefix energies are outside that proof.

### Finite controls

The large-component tests used \(p=10007,q=10009\) with exponent pairs \((1,1),(2,3),(3,2)\) and the first public Jacobi-negative tag in each case. At \(B=4,12,24,48\) the degrees were 30, 70, 135, 271. Independent CRT grading checked 3,036 signed pairs, all 60 public interval-union clearances, 24 proper factors from deliberately planted boundary cuts, and 12 directed singleton profiles. At 48 bits \(C_M\) was between \(0.095793619\) and \(0.095793620\), and \(a_1\) was between \(0.044539618\) and \(0.044539619\). The graded \(h_*\) at \(n=100160063\) was 10009. Simulated constant-error prefix answers recovered this and both higher-power addresses using ground truth to supply those answers. Each canonical half-band retained exactly one of the two directed \(j=1\) orientations. The equal-weight pair with \(j=-1\) canceled its contrast.

Separate tests on \(35\) and \(675\) compared the small-prime branch against the actual smooth Fourier coefficient obtained by summing every physical site, at \(B=12,24\). At 24 bits the two absolute energy errors were below \(3.08\cdot10^{-11}\) and \(9.90\cdot10^{-11}\). The public programs, declared fixtures, exact outputs and replay commands accompany this research record.
