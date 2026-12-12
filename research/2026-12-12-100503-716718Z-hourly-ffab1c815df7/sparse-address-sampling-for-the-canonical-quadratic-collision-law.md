# Sparse arithmetic addresses for the canonical quadratic collision law

The equal-target quadratic experiment at an odd modulus \(n>1\) uses \(h=\lceil\log_2(2n)\rceil=L\) monic quadratics on one hidden unit \(U\), with square-masked unit readings \((1,1)\) for every row at \(U,U^2\). Nonunits receive fresh uniform unit fills at each native prime power. We give an implementation of the joint coefficient and collision-mask sampler using only rational random choices, modular arithmetic and primality decisions. It probes a small random set of integer addresses per dyadic band. Even an unusually distant selected address needs only a divisibility test and a primality decision. There is no long interval scan on that path.

A second construction uses short divisor windows in place of individual integers. It gives an unbiased estimate in \([0,1]\) of the failure probability on every odd input, with relative variance \(O(n^{1/4})\). This exponent is a power of the numerical modulus. It does not establish \(L_n[1/4,O(1)]\) acquisition of the scalar.

## Independent indicators from a rational Poisson construction

Let a band have \(S\ge1\) equiprobable addresses. Suppose an address \(i\) can be tested and assigned a rational parameter \(d_i\) satisfying \(0\le d_i\le\min(1/S,1/2)\). We can return precisely the addresses of independent Bernoulli variables with these means. Unused addresses in an incomplete terminal band have \(d_i=0\).

Propose \(K\) uniform addresses independently with replacement, where \(K\) is Poisson with mean two. For each occurrence independently draw \(J\) with \(\Pr(J=j)=2^{-j-1}\), \(j=0,1,\ldots\). Keep that occurrence with rational probability
\[
                 \frac{S d_i(2d_i)^J}{J+1}.
\]
The bound on \(d_i\) makes this probability at most one. Its mean over \(J\) is
\[
 \frac{S d_i}{2}\sum_{j\ge0}\frac{d_i^j}{j+1}
      =-\frac{S}{2}\log(1-d_i).
\]
Keep an address if it has any accepted occurrence. By Poisson splitting the proposal counts at distinct addresses are independent Poisson with mean \(2/S\). For example their joint probability generating function is \(\exp[(2/S)\sum_i(z_i-1)]\). Independent thinning gives mean \(-\log(1-d_i)\) for the accepted count there, hence nonempty probability exactly \(d_i\). Deduplicate after processing each occurrence with its own random choices.

Poisson counts require no transcendental numerical evaluation. To draw a Poisson variable with mean one, propose the above geometric integer \(k\) and accept it with probability \(2^k/(2k!)\). The unnormalized probability of each accepted \(k\) is \(1/(4k!)\), and the total acceptance is \(e/4\). Two independent copies add to Poisson with mean two. All rational coins can use uniform integer rejection. The geometric integers and numbers of attempts have exponential tails.

## A runnable exact sampler at the canonical count

At each distinct \(p\mid n\), the chance of \(U\ne1\bmod p\) is
\[
 d_p=(p-2)/[p-2+(2-1/p)^h].
\]
The indicators are independent. Trial-handle \(p\le\max(h,5)\). For other primes use the complementary address \(s=n/p\) in each full band \([S,2S)\) of integer complements. An address gets parameter zero unless it divides \(n\) and its quotient is a qualifying prime. By Bernoulli's inequality \((2-1/p)^h\ge2^{h-1}\ge n\). Hence \(d_p<1/2\) and \(d_p\le p/n=1/s\le1/S\). The preceding algorithm gives every noncoincident prime and requires only \(O(L)\) proposed addresses in expectation across all bands.

At a selected prime choose a common field parent outside \(\{0,1\}\) and two independent squares of uniform field elements per quadratic. These squares have the posterior singleton law, including mass \(1/p\) at zero. Interpolate the two free monic coefficients on the distinct field sites and lift the coefficients uniformly to \(p^a\parallel n\). This determines which rows agree at that prime.

On the remaining cofactor each field parent is one. For every row independently choose the prime bases where its field value at one is zero, now with parameter \(d_p=1/(2p-1)\). Run the same rational algorithm on the **prime address** \(p\in[S,2S)\), with parameter zero unless it is a prime divisor of the remaining cofactor. These parameters again obey both bounds. On marked components choose a uniform multiple of \(p\), and on the other components square a uniform unit. Combine these pieces into \(Y\) by CRT. Choose the linear coefficient \(A\) uniformly on this cofactor and set the constant coefficient to \(Y-1-A\). This yields the true posterior law of the coefficients, including on repeated prime powers. The common field value on each remaining component also determines agreement there. If the true radical is supplied or the input is promised squarefree, the field parents can be lifted uniformly and combined to return \(U,U^2\) as well. Details of these local laws, the higher-digit distinction and the sampler at other counts appear in [Sampling repeated equal-target quadratics by searching complementary divisors](https://github.com/sashakolpakov/wimmelbilder/blob/2d61ef3eb1b411bad8bf4a516dbe15d141b486f3/research/2026-12-12-095938-389871Z-hourly-845733da6aca/sampling-equal-target-quadratics-by-the-complementary-divisors.md).

There are \(O(L^2)\) bands in the whole canonical coefficient bank, counting the fresh zero flags in every row. A primality decision is made only for a candidate divisor. Given a deterministic polynomial-time primality test, expected bit work is polynomial in \(L\). For any \(b\ge1\), a public cap polynomial in \(L,b\) suffices with total variation error \(2^{-b}\). To see this, cap geometric integers and consecutive unsuccessful attempts by a sufficiently large constant times \(b+\log(2L)\), and increase thresholds by \(O(\log(2+b))\) when taking a union bound over the resulting polynomial number of tests. Uniform-unit rejection has success probability at least \(1/(1+L)\), by ordering the distinct prime divisors in the Euler product. Multiply its attempt cap by \(1+L\). On these caps all individual denominators, factorials and powers have polynomial bit length. Return a fixed fallback on any timeout. This bound includes the short interval near the end of a band and every rejected primality candidate.

The companion Python program implements the elementary rational algorithm. Its parameters include a provable primality predicate, a supplied-radical option, and a squarefree promise. It defaults to the practical python-flint proven-primality interface. The polynomial cap is for a polynomial-time primality backend and the mathematical algorithm; no performance guarantee for FLINT's choice of primality backend is needed for the correctness of a draw. The square root seeds of the auxiliary observation multipliers are integrated out. [FLINT documentation for proven primality](https://flintlib.org/doc/fmpz/fmpz_is_prime.html)

## An all-input variance bound using divisor windows

Let a band of possible prime divisors be \(2^j\le p<2^{j+1}\), clipped to \([2,n]\). Split the full band into
\[
             A_j=2^{\,j-\lfloor j^2/L\rfloor}
\]
aligned blocks of length \(2^{\lfloor j^2/L\rfloor}\). Given a block, all divisors in it can be listed in polynomial bit work: it is one fixed outside-bit word with a low-bit window, including the constant many subwindows in the univariate small-root construction. Keep only verified prime divisors in increasing order. There are at most \(L\) of them in a block. This construction uses the actual numerical interval in the given modulus. [Divisors in an addressed bit window, §2](https://github.com/sashakolpakov/wimmelbilder/blob/ca1ab9bc1e50118834ecbbbd59ea9b44141c8802/research/2026-12-09/semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

For each rank \(1\le r\le L\), use an independent instance of the rational Poisson procedure on the \(A_j\) *block* addresses. Within a proposed block the candidate is its \(r\)-th prime if it exists. Give that candidate inclusion parameter \(\pi_j=1/A_j\); empty slots have parameter zero. For \(A_j=1\) inspect the one block directly. Independent ranks and the Poisson splitting over blocks yield independent inclusion of all native primes, including those in the same block. No full list of blocks or native primes is needed. Since \(j-j^2/L\le L/4\), every native prime has proposal probability \(\pi_j\ge2^{-1-L/4}\). This sampler requires polynomial expected work even on the proposals which identify factors. It also admits a cap polynomial in \(L,b\) for error \(2^{-b}\) as above.

At \(h=L\) the conditional failure probability of the first quadratic at prime \(p\) is \(e_p=d_p(1-1/p)^2\), with \(d_p\) from the parent formula. Let \(F=1-\prod_{p\mid n}(1-e_p)>0\). Independently of the window proposals, use the complementary-address procedure to name prime flags of means \(e_p\), treating small primes directly. Take the union of both lists. The resulting independent flags have computable local probabilities \(\rho_p=1-(1-\pi_j)(1-e_p)\). Return
\[
             Z=1-\prod_{p\ {\rm flagged}}(1-e_p/\rho_p).
\]
The empty product is one. Independence gives \(\mathbb EZ=F\). Since \(\rho_p\ge e_p\), \(0\le Z\le1\) on every draw. Write \(I_p\) for the independent flags. Successively exposing them, the squared martingale-difference contribution to the variance is at most \(\operatorname{Var}(I_p e_p/\rho_p)\): all the other product factors and their conditional means lie in \([0,1]\). It follows that
\[
       \operatorname{Var} Z\le \sum_{p\mid n}e_p^2/\rho_p
                        \le 2^{1+L/4}\sum_{p\mid n} e_p^2 .
\]
For \(F\le1/2\), \(\sum e_p\le-\log(1-F)\le2F\). For \(F>1/2\), the bounded range directly gives \(\operatorname{Var}(Z)/F^2\le1\). This proves the all-input \(O(n^{1/4})\) relative-variance bound, with polynomial expected bit work per estimate and no factor advice. This additional algorithm assumes the divisor-window lattice routine. The companion program implements the integer-address sampler.

For balanced squarefree \(n=pq\), \(p,q\asymp\sqrt n\), the window probabilities are \(\Theta(n^{-1/4})\) while \(e_p,e_q=\Theta(n^{-1/2})\). Thus this particular estimate returns zero except with probability \(\Theta(n^{-1/4})\); on a hit the algorithm already knows a proper factor. Unbiasedness and the bounded range do not put factor recovery at the quarter subexponential scale. An operation that estimates the canonical probability to its factor-sensitive accuracy on all inputs remains open.
