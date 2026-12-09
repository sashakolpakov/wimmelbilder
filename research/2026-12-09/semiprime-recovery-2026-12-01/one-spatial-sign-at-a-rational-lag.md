# A single signed spatial measurement at a rational lag

The hidden-conductor source and a positive convolution give an all-input reduction to a linear measurement. The target is the mean sign at a labelled spatial location, amplified by a public factor of order the square root of the chosen width. Computing that amplified mean at quarter cost remains open. The construction below gives the signal, an explicit estimator at higher cost, and the accuracy sufficient for factorization.

## An actual source and a public choice of widths

Set \(n=\lceil\log_2(N+1)\rceil\). Remove powers of two, test primality, reduce perfect powers, and trial-divide through 400. For a surviving odd composite with at least two distinct prime divisors, run the existing public sign-table setup. It costs expected \(\mathrm{poly}(n)\) per setup and per spatial record. With probability at least \(9/(32n)\) the location \(X\) is uniform on \(\mathbb Z/N\) and its sign \(\sigma\) has conditional mean \(\chi_s(X)\) for a fixed proper squarefree conductor \(s\mid N\). This good event is used only in the proof. All sign-table choices and the conductor are held fixed across a decoding trial. With \(Q=N/s\), the \(N\)-normalized Fourier transform of \(\chi_s\) vanishes except at \(Qj\) with \(j\) a unit modulo \(s\), where its absolute value is \(1/\sqrt s\). Conjugate frequencies have conjugate coefficients. These facts include repeated prime powers in \(N\). [Full sign-table law and success probability](isolating-one-divisor-in-the-ordered-fourier-bit-test.md)

Sweep powers of two \(A\le64N\). One choice satisfies \(32s\le A\le64s\). Apply twelve independent copies of the public translation that selects \(L\le A\) proportionally to \(L^2\) and subtracts two independent uniform integers in \([0,L)\). Add the total translation \(D\) to \(X\) and keep the same sign. On a good table the resulting location is uniform and
\[
       H_A(c)=\mathbb E[\sigma\mid X+D=c]=\mathbb E_D\chi_s(c-D).
\]
Every record is generated with expected polynomial bit cost. The earlier six-translation power calculation supplies the same single-translation multiplier \(m_j\) at angle \(j/s\). Here twelve translations control the amplitudes of a single signed measurement. [Multiplier derivation and constants](anonymous-character-convolution-and-its-energy.md)

## Reading a single frequency on each grid

At the good width let \(j^\sharp=\min(j,s-j)\) for \(1\le j<s\). The multiplier bounds derived from the geometric sum use only \(s\ge3\), so they apply to this composite conductor as well. In particular \(1\ge m_1\ge(s/A)^2/32\), and \(m_j/m_1\le(2/3)(2/j^\sharp)^2\) for \(j^\sharp\ge2\). The total absolute amplitude outside the pair \(\pm1\), divided by \(2m_1^{12}/\sqrt s\), is at most
\[
                T=(2/3)^{12}(1+2/23)<0.009.
\]
Indeed the sum over \(j^\sharp\ge2\) is bounded by its first term and the integral of \((2/x)^{24}\) from two to infinity. Restricting to the units only reduces that sum and retains both fundamentals.

Let \(B\) be any odd prime coprime to \(N\), \(t\) uniform modulo \(B\) and \(c_t=\mathrm{round}(Nt/B)\). Scale the linear reading by the public number \(\sqrt A/32\). There is a fixed unit complex number \(\omega=\sqrt{s}\,\widehat{\chi_s}(Q)\) and a positive amplitude
\[
 b=\frac{\sqrt{A/s}}{16}m_1^{12},\qquad
 b_0=\frac1{16}(32\cdot64^2)^{-12}\le b\le\frac12 ,
\]
such that, simultaneously for every \(t\),
\[
 \left|\frac{\sqrt A}{32}H_A(c_t)
      -b\,\mathrm{Re}\!\left(\omega e^{2\pi iQt/B}\right)\right|
      \le b(T+\pi/s)<0.017b.                                     \tag{1}
\]
The rounding moves the fundamental phase by at most \(\pi/s\); the other terms were bounded in absolute value before rounding. In particular the scaled target stays in \([-1,1]\) on every favorable trial. Neither a cosine phase nor an orientation is required in advance. The constants are deliberately conservative.

Suppose on good tables at the favorable width we can generate independent bounded responses \(Z\in[-1,1]\) with a uniform released label \(t\bmod B\), satisfying
\[
 \mathbb E_t\left|\mathbb E[Z\mid t]-(\sqrt A/32)H_A(c_t)\right|
       \le b_0/16.                                                 \tag{2}
\]
On each auxiliary grid estimate all complex Fourier coefficients of the mean from the same draws, using the observed \(t\). The sinusoid in (1) has coefficient of magnitude \(b/2\) at \(\pm Q\) and zero elsewhere, since \(B\) is odd and \(B\nmid Q\). The model and measurement errors change every coefficient by at most \(0.017b+b_0/16\). Finite-precision evaluation and independent-sample error jointly at most \(b_0/16\) still leave the correct pair strictly larger than every other coefficient. Hoeffding's inequality on the two coordinates and a union bound use \(O(b_0^{-2}\log(2\sum B))\) records per grid for total failure probability at most \(1/8\). Take a maximal residue on each grid, square it and recover \(Q^2\) by ordinary CRT over consecutive odd primes with product exceeding \(N^2\). Verify proper divisibility of its positive square root. Encountering a prime divisor of \(N\) while choosing grids already gives a split. The maximum grid prime is \(O(\log N)\).

If the expected cost of each complete response in (2) is uniformly \(L_N[1/4,O(1)]\), including the cost of obtaining the label, all good-width decoding work has that expected bound. Cap each whole width trial on every table, including its sampling overhead, at four times a valid good-width expectation bound; Markov loses at most \(1/4\) and the estimation event loses at most \(1/8\). Try the \(O(n)\) widths and initialize fresh tables between batches. Each batch succeeds with probability at least \((9/(32n))(5/8)\). With unknown time constants, double the trial cap by stages, running sufficiently many independent batches proportional to \(n\) per stage to bring stage failure below \(1/4\) once the sufficient cap is reached. All factorizations are verified. Recursing over \(O(\log N)\) nodes preserves the conditional expected budget. The proof assumes (2) on descriptions from the sign-table source, including its general composite inputs. A procedure promised only an integer with two comparably sized prime factors would require a separate reduction.

## The direct estimator and its cost

The one-record estimator can be implemented explicitly. Let \(w_A\) be the unwrapped one-translation law on the integers. For \(|d|<A\),
\[
 w_A(d)=\frac{(A-|d|)(A-|d|+1)}{2\sum_{L=1}^A L^2},
\]
and it is zero elsewhere. The twelve-fold convolution, wrapped modulo \(N\), has pointwise probabilities \(W_A\) computable in polynomial bit work. To see this, the Laurent generating polynomial of \(w_A\), multiplied by \((1-z)^3\), has only a constant number of nonzero coefficients. Third differences vanish away from the ends and the knot at zero; the remaining coefficients are obtained from the displayed formula. Raise this sparse numerator to the fixed twelfth power and read any coefficient after dividing by \((1-z)^{36}\) using binomial coefficients. The support before wrapping is \([-12(A-1),12(A-1)]\), so for \(A\le64N\) only a bounded number of coefficients wrap to any given residue.

For fixed \(c\), draw an original public sign-table record and return
\[
                         Y=\frac{\sqrt A}{32}N\sigma W_A(c-X).
\]
This is an ordinary real estimator that may have large magnitude. On a good table its expectation equals \((\sqrt A/32)H_A(c)\). The unwrapped \(w_A\) has supremum \(3/(2A+1)\). Wrapping at \(A\le64N\) multiplies this bound by at most 129. Further probability convolutions preserve the supremum bound, so \(\sup W_A=O(1/A)\). Uniformity of \(X\) now gives
\[
    \mathbb E Y^2=\frac{AN}{32^2}\sum_d W_A(d)^2=O(N).
\]
Averaging \(O(N b_0^{-2})\) independent copies and clipping their mean to \([-1,1]\) yields (2), after allowing a constant margin for numerical rounding. This follows from the mean absolute error bound by the standard deviation and the fact that clipping cannot increase distance to the favorable target. The estimator and its capped implementation can run on every table; its accuracy analysis uses good tables. It supplies an actual larger-cost construction of the requisite labelled response. A quarter-cost evaluator of this single spatial mean is the unresolved step.

## Reusing a signed record across a whole grid

The single-record cost improves on the balanced semiprime family if the decoder estimates the Fourier scores directly. For this argument \(B\) may be **any odd modulus** coprime to \(N\); equation (1) and the two-frequency test only use \(Q\not\equiv -Q\bmod B\), which holds for \(B>1\) and \(\gcd(B,Q)=1\). For a record \((X,\sigma)\), simultaneously project all the translated kernels by forming the vector with entries \((\sqrt A N/(32B))\sigma W_A(c_t-X)\); its unnormalized DFT gives an unbiased estimator of each scaled score on a good table. Set \(V(X)=\sum_t W_A(c_t-X)\). At most \(O(1+AB/N)\) terms can be nonzero because the translation before wrapping has support of length at most \(24A+1\) and the \(c_t\) lie on a rounded uniform grid. Here take \(B\le N\). This support bound, \(\sup W_A=O(1/A)\), and \(\mathbb E_X V=B/N\) give
\[
  \mathbb E\left|\frac{\sqrt A N}{32B}\sigma
       \sum_t W_A(c_t-X)e^{-2\pi i kt/B}\right|^2
       \le O\!\left(\frac{AN^2}{B^2}\right)(1/A+B/N)(B/N)
       =O(N/B+A).
\]
Accumulate the spatial vectors over independent records, then take one FFT per batch. The nonzero candidate indices for a record are enumerated by interval division on the rounded grid. Coordinatewise medians on the real and imaginary components cost logarithmically many batches for simultaneous fixed accuracy on all bins. With the absolute constants from (1) the total bit work, up to factors polynomial in \(n\), is
\[
                      (N/B+A)(1+AB/N)+B.
\]
The rational weights have polynomial bit length; the common scale and Fourier phases can be rounded with \(O(n+\log(1/b_0))\) precision bits and a fixed additional guard factor in the error budget. We use prime-power FFT lengths with fixed small radix below.

On \(p<q<2p\), a good table has \(s=p\) or \(s=q\), hence \(s\asymp\sqrt N\). The good dyadic width is among a constant number of public choices of order \(\sqrt N\). Use the smallest powers of each of \(3,5,7,11,13\) exceeding \(\sqrt N\). They are coprime after the small-prime screen, and their product exceeds \(N^2\). Each entire grid of scores costs \(O(\sqrt N\,\mathrm{poly}(n))\). Squaring its maximal residue and using CRT recovers and verifies \(Q\) on a good attempt, with the same independent retry argument as above. Work on unsuccessful tables is bounded by the stated record and FFT budgets. This is an unconditional price for this joint estimator on balanced inputs.

There is also a variance contribution at a true bin specific to this estimator. In the \(X\)-Parseval bound for its second moment, keep just the physical frequency with absolute index \(Q\), choosing its sign to match \(k=Q\bmod B\). Its contribution is at least \(A m_1^{24}\cos^2(\pi/s)/32^2\), since the phases from \(c_t-Nt/B\) differ from zero by at most \(\pi/s\). The squared mean is at most \((1.017b)^2\) by (1), and \(b^2=4A m_1^{24}/(32^2s)\). After the small-prime screen the true-bin variance is thus \(\Omega(A)\) for the good width. This estimate concerns the variance of the specified projected statistic. It supplies no lower bound on the work of an arbitrary factoring algorithm.

