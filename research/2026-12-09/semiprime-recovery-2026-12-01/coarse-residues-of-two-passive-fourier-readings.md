# Simulating coarse residues of two passive Fourier readings

Let \(N=pq\) for distinct odd primes. The named prime \(p\) can be either one. Take an integer aperture \(U\ge1\), common unit stride \(a\bmod N\), and integer reporting modulus \(B\ge1\). Put \(e(x)=\exp(2\pi i x)\) and \(D_U(x)=U^{-1}\sum_{i=0}^{U-1}e(ix)\). Given a **single** uniform \(J\in\{1,\ldots,p-1\}\), draw \(H_1,H_2\in\{0,\ldots,U-1\}\) independently conditional on \(J\), each with probabilities \(|D_U(aJ/p-h/U)|^2\). We treat both public outputs
\[
 (H_1\bmod B,\ \mathbf1_{\{H_2=H_1\}}),\qquad
 (H_1\bmod B,\ H_2\bmod B).
\]
The first comparison uses the two **full** labels, even though it releases only a residue of the first one. The second output also permits comparison of the two residues.

For rational \(0<\epsilon\le1/2\), a public algorithm returns a proper factor or samples either specified output within total variation \(\epsilon\), in expected work polynomial in \(B,\epsilon^{-1},\log(2NU)\) and the input bit lengths. This holds for arbitrary written \(U\), including apertures near large multiples of a divisor. The same result holds with independent public rational linear modulations of the two apertures, of cost polynomial also in the modulation bit lengths. The algorithm requires no magnitude or orientation information about \(p\). Thus quarter-size numerical \(B,\epsilon^{-1}\) and quarter-size input bit lengths give quarter-size work.

Earlier work compares a prescribed full bin near the onset of an alias, and gives its exact repeat probability at resolving widths. Here the first residue is released with its unconditional probability. The estimates below cover the aliases at all apertures by screening explicit integers. An earlier coarse-address result concerns binning a numerical address in a factor-weighted posterior, a different random variable. [Labeled repeats](repeating-the-same-fourier-mask-at-a-labeled-bin.md) · [Prescribed-bin comparison](postselected-fourier-readings-at-a-prescribed-bin.md) · [Coarse numerical addresses](correlation-in-coarse-factor-addresses.md)

## Public arithmetic and the grid comparison

For \(U=1\) both labels are zero. Otherwise replace \(B\) by \(\min(B,U)\), which preserves every reported value. With the resulting \(1\le B\le U\), set
\[
 L=2+\lceil\log_2(8U+8)\rceil,\quad
 K=\lceil 16384 B^3 L/\epsilon\rceil,\quad
 P_0=\lceil 16384 B^2 L^2/\epsilon\rceil.
\]
Trial-divide \(N\) by integers from 2 through \(\min(P_0,\lfloor\sqrt N\rfloor)\). A surviving semiprime has both primes greater than \(P_0\), in particular greater than \(B\). This also handles an original reporting modulus at least \(N\), including one divisible by \(N\), either by the initial replacement or by trial division. Compute
\[
    \gcd(mU+v,N),\qquad |m|\le2B,\quad |v|\le K ,
\]
and return any proper factor. A gcd equal to \(N\), including the gcd of zero with \(N\), is simply passed over. The argument uses the following consequence of surviving all tests. For every \(s\) with \(p\mid s\), \(N\nmid s\), and every \(|m|\le2B\),
\[
                    |Bs-mU|>K.                                      \tag{1}
\]
Otherwise \(Bs=mU+v\) is screened. It is divisible by \(p\), and \(N\mid Bs\) would imply \(N\mid s\) because \(\gcd(B,N)=1\). Thus the screen would find a proper divisor.

Use the public comparison law given by a single **padded** uniform \(T\in\{0,\ldots,N-1\}\) in place of the named harmonic, followed by independent bin readings at \(aT/N\). For the proof first pad the true \(p\)-grid as well. Removing the zero harmonic from the true grid costs at most \(1/p\) in total variation for either output, by contraction. On either padded grid multiplication by \(a\) permutes the residues. Averaging \(e(s\theta)\) therefore selects exactly the integer multiples of that grid's order. The two grid averages differ only on
\[
                 \mathcal S=\{s: |s|<2U,\ p\mid s,\ N\nmid s\}.
\]
For every \(|m|\le 2B\), the distances \(|s-mU/B|\), separately on each side of \(mU/B\), start above \(K/B\) by (1) and increase by at least \(p\). Since \(|\mathcal S|\le4U+1\) and \(\sum_{j=1}^{4U+1}1/j\le L\), we have
\[
       \sum_{s\in\mathcal S}\frac1{|s-mU/B|}
                    \le 2B/K+2L/p.                                 \tag{2}
\]

## One residue and a full-label comparison

Write \(F_i(\theta)\) for the likelihood of bin zero of mask \(i\). In the stated experiment \(F_i=|D_U|^2\); a rational linear modulation translates its argument. The coefficient estimates also hold for an aperture \(\sum_{j=0}^{U-1}a_j e(j\theta)\) with \(\sum_j|a_j|^2=1/U\) and \(F_i\) its squared modulus. In that case Cauchy–Schwarz and Parseval give \(0\le F_i\le1\), \(\int_0^1 F_i=1/U\), and \(\sum_{h=0}^{U-1}F_i(\theta-h/U)=1\). Each Fourier coefficient of \(F_1\) and of \(F_1 F_2\) has absolute value at most \(1/U\), by bounding it by the integral of the corresponding nonnegative function. Their Fourier supports are contained in \(|s|<U\) and \(|s|<2U\), respectively.

For a residue \(r\), sum over the fine bins \(h\equiv r\bmod B\), \(0\le h<U\). Applying this sum to \(F_1(\theta-h/U)\) gives the marginal event; applying it to \((F_1F_2)(\theta-h/U)\) gives the joint event with a full repeat. Each coefficient gains a geometric sum of absolute value at most
\[
  \min\!\left(\lceil U/B\rceil,\frac{U}{2\,\operatorname{dist}(Bs,U\mathbb Z)}\right).
\]
Here and below the reciprocal bound is omitted at exact resonance. For \(s\in\mathcal S\), let \(m\) be a nearest integer to \(Bs/U\), so \(|m|\le2B\). Combining the coefficient bound with (2), the grid difference in each of the two events at \(r\) is at most
\[
     d=(4B+1)\frac{2B/K+2L/p}{2B}\le5B/K+5L/p .
\]
The nonrepeat cell is the marginal minus the repeat cell. Summing the two errors and dividing by two gives padded joint TV at most \(3Bd/2\). This calculation also permits a public fixed offset \(H_2=H_1+\Delta\bmod U\) by translating \(F_2\) in the product.

## Two separately retained residues

For a residue \(r\), let \(u_\ell\) be the Fourier coefficients of \(\sum_{h\equiv r}F_1(\theta-h/U)\) over the same fine bins. For \(|\ell|<U\) choose a nearest integer \(m\) to \(B\ell/U\); then \(|m|\le B\). With \(\alpha=mU/B\) the length and geometric bounds yield
\[
           |u_\ell|\le \frac{4}{B(1+|\ell-\alpha|)}.               \tag{3}
\]
Indeed the length bound after division by \(U\) is at most \(2/B\), and the other bound is \(1/(2B|\ell-\alpha|)\) away from zero. The second residue likelihood has the same estimate for its coefficients \(v_k\), with nearest center \(\beta=m'U/B\).

For one center pair and total frequency \(s=\ell+k\), the absolute convolution contribution is at most
\[
          \frac{128L}{B^2(1+|s-\alpha-\beta|)}.
\]
To see this, at least one displacement \(|\ell-\alpha|,|k-\beta|\) is at least \(|s-\alpha-\beta|/2\). Bound its reciprocal in (3) by \(2/(1+|s-\alpha-\beta|)\) and sum the other one. In either half the latter sum is at most \(2L\): there are at most two integer sites in each unit shell around a center and all displacements are at most \(2U\). Include both halves and the factor \(16/B^2\) from (3).

Since \(|m+m'|\le2B\), (2) controls the sum over unshared grid frequencies, also with \(1+|s-\alpha-\beta|\) in the denominator. Use at most \((2B+1)^2\le9B^2\) center pairs. The padded grid difference per joint cell is at most \(2304 L(B/K+L/p)\). Summing over the \(B^2\) cells gives padded TV at most
\[
                   1152\,(B^3L/K+B^2L^2/p).
\]
The stated \(K,P_0\) make this bound plus \(1/p\) less than \(\epsilon\), and likewise for the one-residue bound. In particular the estimates include the marginal error and the rare or empty cells. Conditioning further on an event of true mass \(\eta>\epsilon\) can increase TV to at most \(2\epsilon/\eta\); rejection from the public law costs at most \(1/(\eta-\epsilon)\) draws in expectation. No uniform conditional accuracy follows for an arbitrarily rare residue.

There is an exact special case on the padded grids. If \(B\mid U\), \(p>2B\), and \(p\nmid U/B\), the complete progression within each residue deletes every frequency except multiples of \(U/B\). This also holds for total frequencies in the product of two residue likelihoods. No nonzero such frequency in \(|s|<2U\) can be divisible by \(p\). Both padded laws therefore agree exactly.

## Producing the public draw

For the ordinary masks, including rational linear modulations, one can sample the fine public bins directly at any aperture, including \(U>N\). Given the public rational phase \(\theta\), write \(d_h=\operatorname{dist}(h-U\theta,U\mathbb Z)\). The sine quotient gives \(|D_U(\theta-h/U)|^2\le\min(1,1/(4d_h^2))\), using the bound one at zero. Give each bin of distance at most one envelope weight one, and the bins with \(2^j<d_h\le2^{j+1}\) weight \(2^{-2j-2}\), \(j\ge0\). The central group has at most three bins and shell \(j\) at most \(4\cdot2^j\), so the total envelope is at most five. The desired weights sum to one. Rational interval endpoints give exact shell populations and a uniform site in the at most two circular segments. Choose shells proportionally to population times envelope weight and accept with probability equal to the true weight divided by its envelope.

Exact random-bit comparison uses expected polynomial work. An integer value of \(\theta-h/U\) is detected by rational arithmetic. Away from this singularity the distance to an integer is at least the reciprocal of the written denominator of \(\theta-h/U\). Certified sine evaluation and division thus cost polynomial work in the phase bit length, \(\log(2U)\), and the requested bits of absolute precision, including the shell-weight division. An adaptive comparison with a uniform binary real remains undecided after \(b\) bits of precision with probability \(O(2^{-b})\). Repeat the public mask draw independently twice at the same retained grid point. Arbitrary aperture coefficients satisfy the preceding comparison bounds, but producing a public-grid draw for them requires a separately priced sampler. [Earlier bins at a supplied phase](paired-frequency-readings-and-cyclic-masks.md)

The arithmetic screens are deterministic and cost \(O(P_0+BK)\) divisions or gcds of polynomial bit length. This gives a coarse passive experiment at the stated price. It leaves open acquiring the resolving repeat at an individually prescribed fine bin.
