# Twisted tensor powers on the idempotents of a composite

Alexander Kolpakov — Thanksgiving 2026

There is a concrete shell where a logarithmic number of shifted phase factors puts constant probability on records that split the input. The ambient group is the cyclic lattice \(\mathbb Z/n\mathbb Z\), and the shell is the solution set of \(u(u-1)=0\) in that ring. We give a matching order for the effective Fourier bandwidth needed on balanced semiprimes. For semiprimes a small number of complex output harmonics identifies a factor. For arbitrary odd composites, a polynomial number of magnitude readings at primitive frequencies suffices, with constant absolute error. We derive the complete exponential sum governing those readings.

## The tensor and its shell

Let \(n>1\) be odd, \(Q(u)=u(u-1)\), and \(e_n(x)=\exp(2\pi i x/n)\). Use the same site \(u\) in every tensor factor. For \(H=2^s\) take
\[
 F_H(u)=\prod_{j=0}^{s-1}\frac{1+e_n(2^j Q(u))}{2}
       =\frac1H\sum_{t=0}^{H-1}e_n(tQ(u)),\qquad W_H(u)=|F_H(u)|^2.        \tag{1}
\]
The equality follows from the binary expansion of \(t\). A single value of \(W_H\) to \(b\) absolute bits costs polynomial time in \(s,\log n,b\). The normalized law has probability \(W_H(u)/\sum_v W_H(v)\). Its definition couples the copies by evaluating them at one site.

Write \(R=2^{\omega(n)}\), where \(\omega(n)\) is the number of distinct primes dividing \(n\). Locally at each prime power the two consecutive integers \(u,u-1\) cannot both have positive valuation. Thus an idempotent chooses 0 or 1 on each prime-power component. There are \(R\) such sites by the Chinese remainder theorem. Each has \(W_H=1\), and the \(R-2\) choices using both values expose a proper factor through \(\gcd(u,n)\). On the projective line the rational function \(Q\) has divisor \([0]+[1]-2[\infty]\). Its zero locus consists of two disjoint sections of the affine line. The useful records choose different sections on different components of the base. Thus the lattice carrying the phases and the geometric set on which they concentrate are specified separately.

**Concentration theorem.** For every odd \(n\) with at least two distinct prime divisors, the first power of two \(H\ge16n\) gives a proper factor with probability at least \(64/130\) from one draw from the normalized law in (1), counting only nontrivial idempotents.

To prove the bound, let \(d\ne0\) be the least absolute representative of \(Q(u)\bmod n\). A finite geometric sum gives
\[
 W_H(u)\le \min\{1,n^2/(4H^2d^2)\}
\]
because \(|\sin(\pi d/n)|\ge2|d|/n\). With no arithmetic information at all this bounds the total off-shell weight by \(n^3/(4H^2)\). A sharper estimate counts the fiber over \(d\). Since 2 is invertible, its size is the number of roots of \(v^2=1+4d\bmod n\). At an odd prime power \(p^a\) this is at most \(2\sqrt{\gcd(1+4d,p^a)}\): below full valuation a unit square has at most two lifts after removing the even valuation, and at full valuation there are \(p^{\lfloor a/2\rfloor}\) solutions. Thus the fiber has size at most \(R\sqrt{5|d|}\), since \(1+4d\) is a nonzero integer. Summing over both signs and using \(\sum_{d\ge1}d^{-3/2}\le3\) bounds the total leakage by
\[
          R\,\frac{3\sqrt5}{2}(n/H)^2 .
\]
At \(H\ge16n\) this is less than \(R/64\), proving the assertion since \(R\ge4\). Primality tests, trial division by 2 and exact integer perfect-power tests handle the other inputs in the factoring reduction.

For squarefree \(n\), every fiber has size at most \(R\). Write \(r=H\bmod n\). Fourier orthogonality for the consecutive integers \(0,\ldots,H-1\) yields
\[
 \sum_{d=1}^{n-1}\left|H^{-1}\sum_{t<H}e_n(td)\right|^2
       =\frac{r(n-r)}{H^2}.                                                \tag{2}
\]
Indeed the \(n\) residue counts differ by at most one. The normalized variance of those counts gives the displayed sum after subtracting the value one at zero. Total leakage on the physical squarefree input is at most \(Rr(n-r)/H^2\). Already at \(H\ge n\), a distinct semiprime therefore has mixed-idempotent probability at least \(2/5\).

## What a small bank of input modes can accomplish

Take any \(k\) written frequencies \(a_j\) and coefficients \(c_j\), and replace \(F_H(u)\) by \(f(u)=\sum_j c_j e_n(a_j Q(u))\). Merge equal frequencies. A proper nonunit difference gives a factor by gcd. If every difference of distinct frequencies is a unit, the Gram matrix of this bank under the uniform input has diagonal one and every off-diagonal entry has magnitude \(1/\sqrt n\). Indeed for a unit \(h\) the modulus of \(\sum_u e_n(hQ(u))\) is \(\sqrt n\): square the modulus and set one argument equal to the other plus \(v\). The inner linear sum vanishes unless \(2hv=0\), which forces \(v=0\). For \(k-1<\sqrt n\), this gives
\[
 \mathbb E|f|^2\ge (1-(k-1)/\sqrt n)\sum_j|c_j|^2,\qquad
 \Pr_f(\text{mixed idempotent})
 \le \frac{(R-2)k}{n[1-(k-1)/\sqrt n]} .                                  \tag{3}
\]
The numerator bound uses that all characters equal one on the shell. This covers arbitrary selections and coefficients, even with knowledge of the factors. On a balanced semiprime an \(L_n[1/4,O(1)]\)-sized bank of such unit-difference terms gives probability at most \(n^{-1+o(1)}\) to the two useful shell points. Equation (1) uses its product description to combine many more modes.

The same small banks also have a bound on off-shell successes. At \(n=pq\), restrict \(u\) to \(pv\). The resulting Gram under uniform \(v\bmod q\) has diagonal one and off-diagonal entries of modulus \(1/\sqrt q\), because its quadratic coefficients are the units \(p(a_i-a_j)\bmod q\). The analogous estimate holds on multiples of \(q\). Therefore the probability of any proper numeric gcd is at most
\[
 \frac{p^{-1}(1+(k-1)/\sqrt q)+q^{-1}(1+(k-1)/\sqrt p)}
      {1-(k-1)/\sqrt n}.
\]
For balanced primes and \(k=L_n[1/4,O(1)]\) this is \(O(n^{-1/2})\).

For the actual product (1) the transition in bandwidth can also be bounded from below for the full proper-gcd event, including off-shell words. Let \(n=pq\) with distinct \(p,q\in[\sqrt n/2,2\sqrt n]\). For \(1\le H\le n\) its proper-gcd probability is \(O(\sqrt{H/n})\) with an absolute constant. To see this, write \(u=pv\) on multiples of \(p\). Then the phases in (1) become \(e_q(t v(pv-1))\), and this quadratic has fibers of size at most two over \(\mathbb F_q\). By (2) including the zero frequency, the total mass on multiples of \(p\) is at most \(2(1+q/H)\), using \(r(q-r)/H^2\le q/H\). The analogous estimate holds at \(q\).

If \(H\le\sqrt n/4\), the first \(H\) frequencies have unit differences, so their Gram bound gives total physical weight at least \(3n/(4H)\). Dividing the preceding numerator bound gives \(O(n^{-1/2})\). When \(\sqrt n/4\le H\le n\), the numerator is \(O(1)\). For every \(0\le u\le\sqrt{n/(8H)}\), we have \(0\le HQ(u)/n\le1/8\); the real part of the mean in (1) is at least \(1/\sqrt2\). This gives total weight \(\gg\sqrt{n/H}\), as required. Constant proper-gcd probability for this specific family consequently requires \(H=\Omega(n)\) on balanced semiprimes. To achieve probability \(\exp(-O((\log n)^{1/4}(\log\log n)^{3/4}))\), one still needs \(H=n\exp(-O((\log n)^{1/4}(\log\log n)^{3/4}))\) or larger. This bandwidth bound concerns the probability of success under (1).

## Which outputs would locate a record?

For every odd composite with at least two distinct prime factors, a prefix mass with constant absolute error suffices. Take the first dyadic \(H\ge4n^{3/2}\). For any interval, its unnormalized weight differs from its idempotent count by at most \(1/64\) by the first leakage bound. An absolute \(1/4\) approximation therefore rounds to the exact integer. Remove representatives 0 and 1 and binary-search for the first remaining root, using \(O(\log n)\) prefix sums. This gives a verified split; processing the factors recursively gives a full factorization. The same conclusion follows from a sampler with small constant total variation error at \(H\ge16n\).

On a distinct-prime semiprime there is a different option. Define the unnormalized output harmonic \(A_\ell=\sum_{u\bmod n}W_H(u)e_n(\ell u)\) and let \(S_\ell=\sum_{Q(u)=0}e_n(\ell u)\). At \(H\ge64n\), (2) implies \(|A_\ell-S_\ell|\le1/4096\) for all \(\ell\). The following recovery needs only \(O(\log n)\) harmonics and constant absolute accuracy, even though the relevant mixed sites are unknown.

Write the nontrivial roots of \(t^2=1\bmod n\) as \(t,-t\), where \(t=2u-1\). For any integer \(b\),
\[
 e_n(-b)S_{2b}=2\cos(2\pi b/n)+2\cos(2\pi bt/n).                        \tag{4}
\]
A measured \(A_{2b}\) to \(10^{-3}\) in complex absolute value therefore gives the last cosine to \(10^{-3}\), including elementary evaluation guards. Before a call test \(\gcd(b,n)\); a proper gcd splits the input and \(b=0\bmod n\) has known cosine one. Thus only primitive output frequencies have to be read.

Try a random residue \(a\). Check its gcd first. Trial division handles primes at most 17. Since \(t\) is a unit, at least a fixed fraction of residues \(a\) are units with \(|\cos(2\pi at/n)|\le1/2\): the corresponding arcs occupy one third of the circle and nonunits have fraction at most \(1/p+1/q\). Keep a trial if its measured absolute cosine is at most \(0.55\). Then the sine has magnitude greater than \(0.8\); choose a sign of \(t\) so this sine is positive. Let \(\theta=2\pi at/n\). For \(0\le j\le\lceil\log_2n\rceil+1\) read the cosines at \(2^ja\) and \((2^j+1)a\). Use
\[
 \sin(2^j\theta)
 =\frac{\cos(2^j\theta)\cos\theta-\cos((2^j+1)\theta)}{\sin\theta}.
\]
With input errors at most \(10^{-3}\), the positive square root for \(\sin\theta\) has error below \(0.002\), and the reconstructed sine has error below \(0.01\). Each resulting angle in turns is within \(1/32\) of the truth modulo one. Starting from the phase at \(j=0\), double the preceding real lift and choose the nearest lift of the new measured phase. This lift is correct because twice \(1/32\) plus \(1/32\) is less than one half. At the final depth divide by \(2^j\) and round \(n\) times that fraction to the nearest integer, recovering \(at\bmod n\) up to the one global sign. Invert \(a\), verify the square, and split via \(\gcd(t-1,n)\). All operations beyond the harmonic readings are polynomial in \(\log n\).

## The complete primitive harmonic

The exact shell harmonic has an elementary reduction to one Salié sum. With all fractions in \(e_n\) interpreted via modular inverses, write \(\epsilon_n=1\) if \(n=1\bmod4\) and \(i\) otherwise. For every unit \(\ell\bmod n\),
\[
 S_\ell=\frac{\epsilon_n e_n(\ell/2)}{\sqrt n}
 \sum_{h\in(\mathbb Z/n)^\times}
     \left(\frac hn\right)
       e_n\left(-\frac{h+\ell^2/h}{4}\right).                            \tag{5}
\]
To verify this insert \(n^{-1}\sum_{h\bmod n}e_n(hQ(u))\) for the shell indicator. If \((h,n)>1\), the quadratic sum in \(u\) vanishes since \((h,n)\nmid(\ell-h)\); this follows by translating \(u\) by \(n/(h,n)\). At unit \(h\), complete the square in \(h u^2+(\ell-h)u\). Its constant is \(\ell/2-(h+\ell^2/h)/4\), and its complete quadratic Gaussian is \(\epsilon_n(\frac hn)\sqrt n\). This proves (5) also at odd nonsquarefree \(n\). The prime Salié identity and related averages over composite moduli are classical. [Classical quadratic Gauss evaluation, §3](https://doi.org/10.1007/s44007-022-00030-1), [Williams, “Note on Salié's sum”](https://people.math.carleton.ca/~williams/papers/pdf/044.pdf), [Louvel, “The first moment of Salié sums”](https://doi.org/10.1007/s00605-011-0366-5).

For squarefree \(n\), one can see exactly which terms ordinary Jacobi characters account for. Group the unit \(h\) by \(v=h+\ell^2/h\bmod n\). At a prime \(p\mid n\), its signed fiber weight is
\[
   \chi_p(v+2\ell)+\chi_p(v-2\ell).
\]
Indeed, for each root \(h\) of \(h^2-vh+\ell^2=0\), the two arguments are \((h\pm\ell)^2/h\). Two distinct roots have the same character, a repeated root supplies one nonzero term, and a nonsquare discriminant makes the characters opposite. Taking the product over primes and expanding gives the global signed fiber
\[
      \sum_{t^2=1\bmod n}\left(\frac{v+2\ell t}{n}\right).
\]
The terms \(t=1,-1\) give two ordinary translated Jacobi characters with computable complete Gauss transforms. For a distinct semiprime exactly two further translates occur. Their Fourier contribution contains the unknown mixed roots in (4); replacing the full signed fiber by the two known translates deletes the signal.

A specified unit term costs polynomial bit time, using a Jacobi symbol, modular inversion and phase evaluation. Uniformly sampling \(h\bmod n\) and multiplying this unit term by \(\epsilon_n e_n(\ell/2)\sqrt n\), with zero at nonunits, gives an unbiased estimate of \(S_\ell\). Its mean squared deviation is exactly \(\varphi(n)-|S_\ell|^2\). For a balanced semiprime \(|S_\ell|\le4\), so the independent-sample mean has mean squared error of order \(n/T\) after \(T\) trials. Combining the unit terms of (5) at constant absolute output error on arbitrary semiprimes, or computing the prefix sums above for arbitrary composites, remains the arithmetic step required at \(L_n[1/4,O(1)]\). Neither a single point evaluation of (1) nor an individual quadratic Gauss sum supplies that operation.

## Magnitudes alone on arbitrary odd composites

There is also an all-input receiver for the complete primitive harmonics. It works even when the number of local prime-power components is unknown and large. Its query is the **unnormalized magnitude** \(|S_{2k}|\) at a chosen unit \(k\bmod n\). A fixed absolute error suffices. The proof gives conservative absolute constants; the simpler semiprime decoder above has substantially smaller constants.

**Theorem.** Given these magnitude readings to absolute error \(2^{-42}\) at requested unit addresses, one can split any odd composite with at least two distinct prime divisors in expected polynomially many queries and additional bit operations in \(\log n\). The result also applies to \(|A_{2k}|\) for the first dyadic \(H\ge2^{24}n^{3/2}\) at the same reading accuracy. The latter intrinsic error is at most \(2^{-50}\) by the absolute leakage bound. This assertion only needs a small absolute bound on every response; errors may depend on earlier queries.

Write \(d=p^a\Vert n\) for a full prime-power factor and \(b_d=(n/d)^{-1}\bmod d\). The change of variables \(t=2u-1\) gives, by CRT,
\[
 |S_{2k}|=\left|\sum_{t^2=1\bmod n}e_n(kt)\right|
          =\prod_{d\Vert n\ {\rm prime\ power}}
                       2|\cos(2\pi k b_d/d)|.
\]
The real function \(g(k)=\log\max(1,|S_{2k}|)\) takes values in \([0,\log n]\). Taking the positive part of the logarithm is 1-Lipschitz on nonnegative magnitudes, including at zero. A fixed absolute reading error therefore gives a fixed absolute error in \(g\). At a proper nonunit input address the receiver immediately returns its gcd with \(n\). At address zero it uses zero for \(g(0)\). For the analysis first extend the exact function to all addresses by the displayed product. Replacing just \(g(0)\) by zero changes any normalized Fourier coefficient by at most \(\log(n)/n\). The receiver on the true composite agrees with this experiment up to a successful gcd exit.

We prove that the extended function has a Fourier coefficient of absolute constant size at a proper nonunit frequency. Use the normalized Fourier transform \(\widehat g(h)=n^{-1}\sum_k g(k)e_n(-hk)\). Carry out trial division through 101 and treat \(n<2^{42}\) by trial division, both bounded costs here. Fix a component \(d\), and take \(k\) uniform over *all* residues. The contributions
\[
 X_d=\log(2|\cos(2\pi k b_d/d)|)
\]
are independent by CRT. They have mean \((\log2)/d\): the absolute product of \(1+e_d(2x)\) over \(x\bmod d\) equals 2, by evaluating \(T^d-1\) at \(-1\). No factor of \(n\) is used in generating an address.

Here are explicit uniform moment bounds. If \(d>101\), each of the arcs \(|\cos(2\pi x/d)|\ge\sqrt3/2\) and \(|\cos(2\pi x/d)|\le1/2\) contains at least \(d/4\) residues, since their respective arc lengths have total \(1/3\) of the circle and endpoint rounding costs at most four sites. On those two sets \(X_d>1/2\) and \(X_d\le0\) respectively. Comparing two independent copies proves \(\operatorname{Var}X_d\ge1/64\). Also \(\Pr(X_d<-v)\le3e^{-v}\) for \(v\ge0\): the relevant arcs around \(1/4,3/4\) have total normalized length at most \(e^{-v}/2\), and at most four sites are lost to rounding. If the event is nonempty then \(2/d\le e^{-v}\), since the angular grid is at least \(1/(4d)\) turn from those two quarter points. Integration of this tail and \(X_d\le\log2\) give \(\mathbb E|X_d|^4\le73\) and \(\mathbb E|X_d-\mathbb EX_d|^4\le600\).

Let \(Y=\sum_{d'\ne d}X_{d'}\) and \(Z=Y-\mathbb EY\). With at least one other component, independence gives \(\mathbb EZ^4\le4\cdot10^6(\mathbb EZ^2)^2\). Indeed, if there are \(j\) summands, the fourth moment is at most \(600j+3(\mathbb EZ^2)^2\) and the variance is at least \(j/64\). Hölder's inequality yields \(\mathbb E|Z|\ge(\mathbb EZ^2)^{3/2}/(\mathbb EZ^4)^{1/2}\). Since \(\mathbb E Z_+=\mathbb E|Z|/2\), Cauchy–Schwarz gives \(\Pr(Y\ge0)\ge\Pr(Z>0)\ge1/(16\cdot10^6)\).

Condition on \(Y\) and put \(C=\cos(4\pi k b_d/d)\). Its local mean is zero and \(X_d=\frac12\log(2+2C)\). Both \(C\) and \((Y+X_d)_+\) are increasing functions of \(C\), so their covariance is nonnegative by comparison with an independent copy. When \(Y\ge0\) the two arcs above have \(C\)-gap at least one and positive-part gap at least \(1/2\). Their two cross orderings in the covariance identity give conditional covariance at least \(1/32\). Thus
\[
 \Re\widehat g\bigl(2b_d n/d\bigr)
   \ge 1/(512\cdot10^6).
\]
In particular after changing \(g(0)\), a coefficient at that frequency still exceeds \(\tau=2^{-32}\). The frequency has gcd \(n/d\) with \(n\). It is a spectral address that exposes a factor even when there are many CRT idempotents. The component \(d\) and its address are used only in the proof.

### Locating a frequency with bounded-error queries

We describe the search to account for the cost of selecting output modes. Partition the canonical frequency interval into four nearly equal consecutive intervals, then bisect retained intervals until singletons remain. For an interval \(I\) of \(w\) sites take an integer midpoint \(c\) and use the Fejér kernel
\[
 K_w(t)=w^{-1}\left|\sum_{j=0}^{w-1}e_n(jt)\right|^2 .
\]
Its uniform mean is one. The convolution \(g_I(x)=\mathbb E_t K_w(t)e_n(ct)g(x-t)\) has Fourier multiplier \((1-|h-c|_n/w)_+\), where \(|\cdot|_n\) is circular distance. The multiplier is at least \(1/2\) throughout \(I\). The initial widths ensure that its triangular Fourier support does not overlap itself modulo \(n\).

A shift \(t\) from law \(K_w(t)/n\) costs polynomial expected time in \(\log n\). Give \(t=0\) envelope \(w\); on each signed dyadic distance block \(D\le|t|_n<2D\) give it \(\min(w,n^2/(4wD^2))\). This bounds the kernel by the geometric formula. Its uniform mean is \(O(1)\) by summing the block masses on the two sides of \(n/w\). Draw a block by its rational envelope mass, choose a site uniformly and accept by the kernel-to-envelope ratio. Sine evaluations to \(b\) bits have polynomial cost in \(\log n,b\); lazy comparison with a uniform binary fraction makes the coin exact. Endpoints with \(t=0\) or vanishing numerator are detectable directly with integer arithmetic.

Write \(B=\max(1,\log n)\), and let \(\|g_I\|_2=(\mathbb E_x|g_I(x)|^2)^{1/2}\). At a sampled uniform \(x\), average independent copies of \(e_n(ct)g(x-t)\) under this shift law. The values have magnitude at most \(B\); by bounded-variable concentration, polynomially many in \(B,1/\tau,\log(1/\alpha)\) give complex error at most \(\tau/32\) with failure probability at most \(\alpha\). The actual readings add pointwise error less than \(\tau/64\), even if their errors change between calls. For independent uniform \(x\), the empirical mean of the *true* \(|g_I(x)|^2\) likewise approximates its expectation to within \((\tau/32)^2\), using \(O(B^4\tau^{-4}\log(1/\alpha))\) samples up to an absolute constant. Applying the triangle inequality for the empirical Euclidean norm to the inner estimates gives an estimate of \(\|g_I\|_2\) to within \(\tau/8\), with the stated failure budgets allocated to all samples. This argument does not require repeated readings to have the same numerical error.

Keep \(I\) if the estimated norm is at least \(\tau/3\). A bin containing a coefficient of magnitude at least \(\tau\) has true norm at least \(\tau/2\) by Parseval. Every retained bin on the successful estimation event has true norm greater than \(\tau/5\). At a fixed depth the triangular supports have bounded overlap: before bisection of singletons the widths differ by at most one, the bin interiors are disjoint, and enlarging each bin to twice its width intersects only a bounded number of its neighbors. The total of the squared filtered norms at that depth is at most an absolute constant times \(B^2\). Cap the number of retained bins accordingly at \(O(B^2/\tau^2)\), for example \(1000B^2/\tau^2\) with the stated partition. A union bound over this cap and the depth \(O(\log n)\) gives constant success probability for each full trial by choosing polynomially small failure probabilities for the estimates. Test every surviving singleton by gcd and restart on a failed trial. The heavy native frequency proves the expected query bound. Prime and perfect-power recognition, followed by recursion on verified splits, gives full factorization given the same reading procedure on each composite cofactor.

Consequently a chosen-frequency supplier of the primitive Salié magnitudes in (5), scaled as there and with the stated constant absolute accuracy, would give an all-input \(L_n[1/4,O(1)]\) algorithm if each query meets that time bound. The proof locates the necessary frequencies without knowing the hidden prime powers. The independent single-term estimator below (5) still has numerical variance on balanced inputs.

## Finite checks

The first protocol used \(n=5,9,13,15,21,25,27,35,45,49,77,105,125,143,175,385,1001\), the least dyadic \(H\) with \(H^2\ge16n^3\), and 192-bit real and complex interval arithmetic. For each site compare all prefixes of (1) with the geometric-series formula, compare the two normalized cumulative distributions at all cuts, and for \(n\le105\) additionally sum the remaining period directly. There were 35,655 product-versus-geometric site comparisons. For \(n=9,15,25,27,35,77,105,143\) take all unit-difference subsets of size at most three in \(\{0,\ldots,5\}\). Compare the Gram lower bound against sign vectors. For each of the 252 banks maximize the mixed-idempotent quotient directly by computing \((R-2)\mathbf1^*G^{-1}\mathbf1/n\). The bank \(\{0,5\}\) at \(n=35\) exposes its factor before this calculation.

A second protocol tested (2) on squarefree \(n=15,21,35,77,105,143,221,385,1001\) at the least dyadic \(H\ge n\). It also tested every integer \(1\le H\le n\), using the geometric sum interpretation, on \(15,21,35,77,143,221,437\). For the latter sweep the initial implementation repeatedly multiplied complex interval enclosures until they became too wide to grade a long prefix. Indexing precomputed roots of unity by the exact exponent residue restored adequate enclosures. The input set, precision and inequalities stayed fixed.

For (5), evaluate both sides in 192-bit or higher complex balls on every odd \(3\le n\le193\), using the distinct unit residues among \(1,2,5,-1\). All 364 checks agreed. At every odd squarefree \(3\le n\le121\) and the same frequencies, compare the signed fiber formula at every residue with direct Jacobi-weighted summation. All 11,455 integer comparisons agreed; using only the two known translates changed 3,889 entries.

The constant-error decoder was tested on prime pairs \((3,5),(5,7),(7,11),(7,23)\), and \((2305843009213693951,2305843009213693487)\). Use the four literal roots only to produce reference harmonics and to grade results. Choose the first positive unit multiplier giving absolute measured cosine below \(0.54\); also test its negative. At every harmonic use exact reference values, fixed real noise \(10^{-3}\), or imaginary noise of magnitude \(10^{-3}\) with sign determined by the parity of the reduced query frequency. The decoder received the modulus, multiplier and noisy readings. Of 30 cases, 12 decoded a mixed root and 18 returned a proper gcd of a frequency. The largest observed phase error was \(0.000179\) turn. Both signs on the 122-bit input used 248 reference harmonic readings each, with unit frequencies throughout. Separate controls covered a zero query index at 33 and a nonunit initial multiplier at 77. These are tests of the receiver with reference readings; they do not evaluate (5) efficiently at the 122-bit input.

For the magnitude receiver, a separate registered check used the inputs 3, 9, 25, 49, 15, 35, 45, 63, 77, 105, 135, 165, 225, 315, 385, 945 and 1155. At each of the 3,751 addresses compare the literal idempotent harmonic magnitude with the product of local cosines. Compute the normalized Fourier transform of the clipped log by enumeration. All 37 predicted prime-power coefficients were positive; the smallest exceeded \(0.166887\). Then search every nonzero frequency for a coefficient with real part exceeding \(1/32\) and test its gcd. Use exact magnitudes, the same magnitudes perturbed by \(1/512\) with alternating sign, and the perturbed profile with entries at \(k=1\bmod97\) replaced by 16. All 39 profiles on inputs with at least two distinct primes returned proper factors. The last noise profile is an additional finite stress test. Neither its tolerance nor the measured coefficient minimum is used in the theorem.

The positive-kernel search was checked separately. At \(n=15,35,45,77,105\), for every width up to \(\lceil n/4\rceil\), compare the discrete transform of \(K_w\) with the triangular multiplier and check the rejection envelope at every site. There were 5,290 comparisons of each kind. For \(n=35,45,77,105\) perform the tree search using direct finite physical convolutions and separately graded Fourier coefficients. Apply two choices of perturbation, with signs depending on the band, site and shift, of magnitude at most \(0.005\) per query. All eight trees returned factors and kept every native coefficient above the fixture-specific threshold \(0.1\); 1,656 norm comparisons were checked. The exhaustive convolutions test the filtering estimate. They do not benchmark the asymptotic number of oracle queries. Separately draw 32 shifts for each of \(n=15,77,1001\) at widths \(1,2,\lfloor n/4\rfloor\), and for \(n=2^{127}-1\) at widths \(1,2^{31},2^{63}\). The 384 draws took 734 proposals. The 127-bit calculation drew Fejér shifts and used no root-harmonic oracle.
