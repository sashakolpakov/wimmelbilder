# Zero-mass estimates at uniform and tilted targets

Let \(n>1\) be odd. A uniform unit \(U\) and a uniform monic quadratic \(f\) give evaluations at \(U,U^2\). Each unit evaluation at a native prime power is multiplied by a fresh uniform unit square, and each nonunit evaluation receives a fresh uniform unit fill. Given the two prescribed unit outputs \(1,b\), let \(G_n(b)\) denote the probability that the two polynomial evaluations agree modulo the entire modulus. Write \(H_n\) for uniform measure on the target units. The target distribution studied here is
\[
              d\nu_n(b)=G_n(b)\,dH_n(b)/\mathbb E_{H_n}G_n.
\]
The posterior is normalized separately at each target before this reweighting. The local mass formula and the uniform-target factoring reduction are proved in [Zero-displacement masses for two polynomial observations](https://github.com/sashakolpakov/wimmelbilder/blob/4c010d9af813849035798ba31dd36ed65c41ae70/research/2026-12-12-091304-684017Z-hourly-2623dc796ab4/zero-displacement-masses-for-two-polynomial-observations.md).

A uniform cost cap and a cost averaged over \(\nu_n\) give different reductions. Under a uniform cap, even an accuracy guarantee averaged only over \(\nu_n\) implies the full uniform-target factoring reduction by fixed-power padding. Under the tilted average for both work and error, the scalar operation on a *supplied* \(b\) is equivalent, up to polynomial overhead and a fixed accuracy-exponent loss, to a fine square-target scalar and a bounded-error decision whether a supplied unit is a square. This second reduction applies on all odd inputs. It gives complete factorization for inputs with two distinct prime bases, including arbitrary multiplicities, and for balanced squarefree triples. Finally, when the target is generated together with its negative-prime list there is a cheaper calibration; using this list to estimate an integral over uniform targets permits an explicit square-root improvement in the second moment on balanced semiprimes.

## Local coordinates of the tilt

Let \(p\) run over the distinct primes dividing \(n\), let \(w\) be their number and let \(L=\lceil\log_2(2n)\rceil\). For a unit \(b\) set \(E_b=\{p:(b/p)=-1\}\). The cited formula states
\[
 G_n(1)=\frac{\tau(n)}n\prod_{p\mid n}\frac{2p-1}{p+1},
 \qquad \frac{G_n(b)}{G_n(1)}=\prod_{p\in E_b}r_p,\qquad
 r_p=\frac{p+1}{(2p-1)(p-1)}.                                      \tag{1}
\]
Here \(\tau(n)\) counts the positive divisors. On \(H_n\) the negative-prime flags are independent fair bits. On \(\nu_n\) they remain independent, now with probabilities
\[
              \theta_p=\frac{r_p}{1+r_p}=\frac{p+1}{2(p^2-p+1)}.
\]
Conditional on the flags, both target measures are uniform on that square class. Thus the density and class bounds
\[
 \sup_b\frac{dH_n}{d\nu_n}(b)=
     \prod_{p\mid n}\left(p-2+\frac3{p+1}\right)\le\operatorname{rad}(n),
 \quad
 \min_C\nu_n(C)\ge\frac1{2^w\operatorname{rad}(n)},\quad
 \nu_n(C_+)\ge(1+w)^{-2}                                            \tag{2}
\]
hold, with \(C\) ranging over sign classes and \(C_+\) the all-positive class. In the first bound the maximum is attained when every sign is negative. For the second, \(1/(2p)\le\theta_p\le1/p\), and for the third use \(1+r_p\le(1-1/p)^{-2}\) and \(\prod_{p\mid n}(1-1/p)^{-1}\le1+w\), by ordering the primes. Every bound on the right of (2) stays the same on replacing \(n\) by \(m=n^a\), even though the modulus and the square-target mass change.

There is an exact polynomial-expected-work sampler for \((b,E_b)\) under \(\nu_n\). Take a single uniform residue modulo \(n\) and factor its gcd with \(n\) by trial division. Prime proposals are independent with probabilities \(1/p\), and the expected trial count is at most \(1+\sum_{p\mid n}p/p\), up to polynomial cost per trial and for multiplicities. At each named prime independently retain it with probability \(p\theta_p\). Generate a uniform nonsquare unit at every retained full power, using the known prime and a Legendre test. On the remaining cofactor square a uniform unit. CRT gives exactly the indicated target with the retained primes as \(E_b\), including uniform higher digits. With this extra list \(G_n(b)/G_n(1)\) is an exact rational obtained by (1). For two such generated targets the common calibration cancels. Attaching the same list to an independently prescribed target is a different input operation.

The recorded list also gives a nonnegative unbiased pointwise estimator with a uniform relative-variance bound. Put
\[
 C_n=\prod_{p\mid n}\left(1-\frac{3}{2(p+1)}\right)
       =\frac{nG_n(1)}{\tau(n)2^w}.
\]
Two independent uniform-residue gcd tickets propose each prime with probability \(h_p=1-(1-1/p)^2\ge3/[2(p+1)]\), independently between primes. At each named proposal reject with probability \(3/[2(p+1)h_p]\), using independent coins. The bit \(B\) that none rejects has mean \(C_n\), at polynomial expected cost. Use tickets independent of the recorded target. Then \(B\prod_{p\in E_b}r_p\) estimates \(nG_n(b)/[\tau(n)2^w]\) unbiasedly for this particular \((b,E_b)\). Its variance divided by its squared mean is \(C_n^{-1}-1\) for every list; \(C_n\ge\prod(1-1/p)^2\ge(1+w)^{-2}\). On a balanced semiprime \(C_n^{-1}-1=O(1/P)\) for primes of size \(P\), and the known multiplier \(16/n\) gives an unbiased estimate of \(G_n(b)\) itself. One ordinary zero-collision indicator at fixed \(b\) has relative variance \(G_n(b)^{-1}-1\). The improvement uses the generator's recorded prime information and, for this absolute estimate, the known divisor count and number of bases.

## Two accuracy and cost contracts

Fix some \(\delta>0\). In the following the estimator takes only the modulus and the numerical target; it is not given a native sign list. When its input is averaged, its coins are averaged as well. Use fresh calls. Consider a per-modulus bound \(S(n)\) on the average bit work, with a known envelope stable under smaller inputs and fixed power enlargements at the claimed complexity scale. For example \(S(n)=\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\), up to polynomial factors. Polynomial time is another such scale. The scalar accuracy convention is mean relative error \(\mathbb E|\widetilde G/G-1|\), and binary input and output lengths are charged. Clipping estimates to \([n^{-2},1]\) is legitimate by (1).

If mean relative error over \(\nu_m\) is \(O(m^{-\delta})\) and work is uniformly bounded in expectation at every target, (2) bounds the mean relative error over \(H_m\), on \(m=n^a\), by \(O(n^{1-a\delta})\). The uniform shift of the Walsh grid in the cited paper requires exactly this uniform-target error. Conversion to clipped log error costs \(O(\log m)\). Taking any fixed \(a\) with \(a\delta>2\) gives \(o(1/n)\), enough to round every separated native coefficient and verify the prime bases of \(n\). A uniform-target average work bound also suffices here. This is an all-input factoring reduction.

Now allow work itself to be averaged only over \(\nu_n\). The following two operations characterize that contract when the precision requirement is some fixed power saving. The first is estimation of \(G_n(1)\) on every odd modulus with mean relative error \(O(n^{-\delta'})\) and expected work at the stated scale. The second is a bounded-error decision on every supplied odd modulus and unit whether that unit is a square modulo the modulus. Any positive fixed \(\delta'\) suffices in the reverse direction; the forward direction may take any fixed \(\delta'<\delta\).

To obtain the first operation, give the estimator the square of a uniform unit. The class has \(\nu_n\)-mass at least \((1+w)^{-2}\); \(G_n\) is constant on it. Both the time and the error change by at most this reciprocal factor. For the decision, take \(m=n^a\) with \(a\delta>3\). The ordinary integer representative of the supplied unit \(b\) is still a unit at \(m\) and has the same signs. Independently multiply it by a uniform unit square at \(m\), giving the uniform law on its native class. Generate a second, all-positive, reference target by squaring a fresh unit at \(m\). For either class the conditional mean relative error is \(O(n^2 m^{-\delta})\) by (2), because \(2^w\operatorname{rad}(n)\le n^2\). Consequently both unconstrained estimates have relative error below \(1/10\) except with arbitrarily small constant probability on all large inputs. Direct handling covers the bounded ones.

Cap both calls at a sufficiently large constant times \((1+L)^2 S(m)\), using the advertised upper bound and a polynomial charge for handling the inputs. On timeout answer nonsquare. A square test target and the reference both return within the cap with probability greater than \(0.95\) by Markov's inequality, adjusting the constant. On completing both calls, compare the test estimate to \(0.65\) times the reference. At a square their true masses agree. At any nonsquare their ratio is at most \(r_3=2/5\), since \(r_p\) decreases with \(p\). The two intervals with \(1/10\) relative error are separated by this threshold. Late termination at a nonsquare is already the correct decision, and a wrong completed answer requires an inaccurate estimate. This gives a bounded-error all-input test with a uniform time cap. Independent repetition amplifies it.

Conversely suppose the square-target calibration and the decision are available uniformly as specified. At a supplied \(b\), first test whether it is a square on the entire remaining cofactor. On a negative answer, try trial divisors in increasing order until a prime divisor is found, remove its full power, compute its Legendre sign, and repeat the square test on the cofactor. If the trial range reaches the remaining integer itself this identifies its last base. An empty cofactor needs no test. On a correct path this identifies all native negative primes, and the greatest trial needed is at most \(\max(E_b)\), with zero for the empty set, apart from polynomial overhead for multiplicities. The scan does not restart at two. Therefore
\[
                     \mathbb E_{\nu_n}\max(E_b)
                     \le\sum_{p\mid n}p\theta_p\le w.               \tag{3}
\]
Combining the square-target estimate with the rational product in (1) gives the same relative accuracy. Use fresh decision calls, amplified to error at most \(n^{-C}/(L+1)\) individually. There are at most \(L+1\) of them even after wrong answers. Errant scans cost at most \(O(n)\) trials; after clipping, even their relative output error is at most \(n^2\). Thus by choosing \(C\) large enough both their expected work and their contribution to the target error are negligible. A uniformly expected-time decision can be capped and amplified first. This proves the equivalence, including the costs of all residual moduli. In particular a quick and accurate answer on a square can be fundamental even when the estimator may run slowly on most prescribed nonsquare inputs. No general procedure for the fine square-target scalar is assumed here.

## Recovery with two native bases and with balanced triples

For \(n=p^e q^f\) with distinct odd primes, ordinary root and primality tests handle the single-base case. At \(m=n^a\) for sufficiently large fixed \(a\), estimate the all-positive scalar as above, with high constant confidence. Enumerate \(1\le e',f'\le L\). For the true exponents \(\tau(m)=(ae+1)(af+1)\), so continued fractions applied to \(m\widetilde G_m(1)/[(ae'+1)(af'+1)]\) recover exactly
\[
                  W=\frac{(2p-1)(2q-1)}{(p+1)(q+1)}=u/v.
\]
Its reduced denominator is at most \(2n\), and \(1<W<4\). Relative error \(o(n^{-2})\) suffices; \(a\) can absorb the polynomial conditioning loss. On bad exponent guesses, attempt bounded-denominator reconstruction and keep only rational candidates in this interval. Substitution of the rational expression for \(q\) into \(p^e q^f=n\) gives the nonzero integer polynomial
\[
 X^{e'}[(2v+u)X+u-v]^{f'}-n[(4v-u)X-(2v+u)]^{f'} .
\]
The true \(p\) is an integer root. Its degree and coefficient bit lengths are polynomial in \(L\). Factor each polynomial over the rationals and verify candidate integer divisors in \(n\); on a successful trial the resulting prime bases can be divided out completely. There is no balance assumption in this two-base result.

For three distinct balanced primes \(p,q,r\) with squarefree product \(n\), recover the rational \(W=u/v=\prod(2p-1)/(p+1)\) the same way, now using \(\tau(n^a)=(a+1)^3\) and a denominator bound \(3n\). Here \(0<8-W\le36/(\min(p,q,r)+1)\), so \(v\ge(\min(p,q,r)+1)/36\), regardless of cancellation in the ratio. With \(g=(p+1)(q+1)(r+1)/v\), the quadratic symmetric coefficient cancels:
\[
                 (u+4v)g=12n+6(p+q+r)+3 .
\]
A fixed upper bound on the balance ratio bounds the unknown sum by a constant times \(n^{1/3}\); the spacing of \(g\) in this last numerator is at least a fixed positive constant times \(n^{1/3}\). Test the bounded list of integer \(g\)'s. It gives \(p+q+r\) from the displayed equation and \(pq+qr+rp=gv-n-(p+q+r)-1\). The integer roots of the resulting cubic give verified prime bases. This argument does not extend the square-target calibration alone to arbitrary many unrelated bases.

## A lower-variance use of the generated negative-prime list

On a balanced semiprime with primes of order \(P\), backward importance weighting of a \(\nu_n\) target by \(dH_n/d\nu_n\) has second moment
\[
            \mathbb E_{\nu_n}(dH_n/d\nu_n)^2
                =\prod_{p\mid n}\frac{(1+r_p)(1+r_p^{-1})}{4}
                \asymp P^2 .
\]
With the exact generator above, the event \(E_b\ne\varnothing\) already reveals the full factorization of this two-prime input. Its probability \(\beta=1-\prod(1+r_p)^{-1}\) is of order \(1/P\). On this event one can calculate \(\beta\) and generate a new uniform target with nonempty negative set, including the actual list. To estimate the uniform-target expectation of any bounded, evaluable function \(F(b,E_b)\) with \(|F|\le1\), always generate an independent uniform square and take one quarter of \(F\) there. Add zero off the generator's nonempty event and \(3F/(4\beta)\) for the new target on that event. This is unbiased; the second moment is \(O(P)\), with polynomial expected generation cost. For \(F=\mathbf1_{E_b\ne\varnothing}\), any estimate forced to be zero unless its sole generator call reveals a negative prime has second moment at least \((3/4)^2/\beta\) by Cauchy–Schwarz, attained by this construction. This last comparison concerns support-preserving reweighting from one tilted draw, and imposes no lower bound on other scalar algorithms.

The public finite check enumerates all unit targets at thirteen moduli including native powers, checks all class probability ratios, and tests the two-base reconstruction and two balanced triple controls. Its results also give the exact second moments for four semiprimes. The supplied-target, uniform-cap, and averaged-work statements above rely on the probability and reconstruction arguments rather than on sample timings.
