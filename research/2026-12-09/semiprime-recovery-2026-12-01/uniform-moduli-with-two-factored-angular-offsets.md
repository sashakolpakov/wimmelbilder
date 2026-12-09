# Uniform moduli with two factored angular offsets

Let \(U\) be uniform on the \(3N\) integers \(3N\le D<6N\), and put
\[
       m_+=D-N,\qquad m_-=D+N,\qquad Y=\sqrt{7N}.
\]
Let \(E\) require \((D,N)=1\) and a prime factor exceeding \(Y\) in **each** of \(m_+,m_-\). For sufficiently large balanced semiprimes, and more generally whenever the least prime factor of \(N\) exceeds \(n^2\) with \(n=\lceil\log_2(2N)\rceil\),
\[
                     U(E)\ge 2\log 2-1-o(1).                 \tag{1}
\]
In particular the density exceeds \(0.38\) for all sufficiently large such \(N\). There is an exact sampler for \(U\) conditioned on \(E\) which returns both complete offset factorizations. It takes \(O(\log^2(2N))\) expected proposals and polynomial expected bit work in \(n\). For an arbitrary odd composite, trial division through \(n^2\) first returns a proper factor or reaches the stated range for sufficiently large \(N\).

## Counting the two shifts

Each \(m_\pm\) ranges over \(3N\) consecutive positive integers below \(7N\). An integer in either interval has at most one prime factor exceeding \(Y\), with exponent one. For each prime \(Y<\ell\le7N\) the count of its multiples in the interval is \(3N/\ell+O(1)\), with an absolute error at most one. Hence either marginal probability of a factor above \(Y\) is
\[
 \sum_{Y<\ell\le7N}\frac1\ell+O\!\left(\frac{\pi(7N)}N\right)
                   =\log 2+o(1).
\]
The sum is over primes. Partial summation of the prime number theorem on \([Y,7N]\) gives \(\log(\log(7N)/\log Y)+o(1)\); the endpoint error tends to zero and the integral of \(1/(t\log t)\) over this range is bounded. The two marginal counts therefore give a simultaneous fraction at least \(2\log 2-1-o(1)\) by the union bound. Each prime dividing \(N\) divides precisely a fraction \(1/p\) of the moduli in the interval. Removing nonunits costs at most \(\sum_{p\mid N}1/p=o(1)\) under the stated least-factor condition, since \(N\) has at most \(n\) distinct prime factors. This proves (1) for each input in that range. [Prime number theorem](https://dlmf.nist.gov/27.11)

## Inverting the two cofactor congruences

For \(D\in E\) write
\[
       m_+=b_+\ell_+,\qquad m_-=b_-\ell_- ,
       \qquad \ell_\pm>Y\ \text{prime}.
\]
The two positive integers \(b_\pm\) are determined by \(D\), and \(b_\pm\le B=\lfloor Y\rfloor\). Moreover \((b_+,b_-)\mid(D-N,2N)\mid2\) since \((D,N)=1\). Other complementary-cofactor constructions use specified spatial prime bands and count the Fourier weight of each compatible tuple. Here each admissible modulus has target weight one. [Opposite-mode cofactor construction](factored-opposite-angular-modes-from-two-spatial-readings.md)

Let \(L=1+\lfloor\log_2 B\rfloor\). Independently for each cofactor choose an integer \(i\) uniformly from \(0,\dots,L-1\), then choose a uniform **factored** integer \(b\) in \([2^i,2^{i+1})\). Draw up to \(2^{i+1}-1\) with factorization and reject the lower prefix to implement this interval draw, costing at most two calls in expectation. If either cofactor exceeds \(B\), restart the whole proposal. The subprobability of each allowed \(b\) per proposal is the known rational
\[
              q(b)=\frac1{L\,2^{\lfloor\log_2 b\rfloor}}
                      \ge \frac1{Lb}.
\]
This gives an exactly priced proposal comparable to harmonic weights on the whole cofactor range. [Kalai's uniform factored-integer sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Reject if \(g=(b_+,b_-)>2\). Solve the two congruences
\[
                 D\equiv N\bmod b_+,\qquad
                 D\equiv -N\bmod b_- .
\]
When compatible, the solutions form one class of stride \(b_+b_-/g\). Count its \(M\) members in \([3N,6N)\) by two integer divisions. Restart on incompatibility or \(M=0\); otherwise choose one of these \(M\) moduli uniformly. Test \((D,N)=1\) and test that \((D-N)/b_+\) and \((D+N)/b_-\) are primes whose squares exceed \(7N\). An accepted test has exactly the displayed cofactor pair as its preimage. Finite primality tests may use a deterministic polynomial-bit algorithm.

For the final rejection coin put \(V=M/(q(b_+)q(b_-))\). The stride bound gives
\[
      V\le L^2 b_+b_-\left(1+\frac{3Ng}{b_+b_-}\right)
                 \le 13NL^2 ,
\]
using \(b_+b_-\le B^2\le7N\) and \(g\le2\). Accept with probability \(V/(13NL^2)\). For each eligible \(D\), multiplication by the preceding proposal mass \(q(b_+)q(b_-)/M\) leaves exactly \(1/(13NL^2)\) per trial. Therefore the success probability is \(3U(E)/(13L^2)\), and the output is uniform over \(E\). Append the two certified primes to their respective cofactor lists. Integer arithmetic, exact rational coins, and writing the factors take polynomial expected bit work per trial; independent restarts give the asserted total bound.

## Fresh readings and changes of law

At any public positive integer height \(H\), a retained modulus supports fresh exact spatial draws at the prescribed angular labels \(+D\) and \(-D\). Their required offsets in absolute value are precisely \(m_+\) and \(m_-\). For each retained \(D\) the fixed-mode sampler returns the factorization of its spatial label with expected work polynomial in \(\log(2NH)\) and the appropriate \(\tau(m_\pm)\). For any fixed integer \(c\ge1\), under the original uniform modulus,
\[
        \mathbb E_U\tau(m_\pm)^c
          \le \frac{1}{3N}\sum_{m\le7N}\tau(m)^c
          \ll_c (1+\log(7N))^{2^c-1}.
\]
This follows from \(\tau^c\le\tau_{2^c}\) and the elementary summatory bound for the ordered divisor function. Conditioning increases the bound by at most \(1/U(E)=O(1)\). Thus each prescribed fresh draw has expected bit work polynomial in \(\log(2NH)\) averaged over the certified modulus. Conditional on the retained modulus, a prescribed sequence of fresh draws uses independent randomness and the expected costs add. [All-frequency conditional sampler](high-angular-spatial-refresh-from-factored-offsets.md) · [Divisor moment bound](nearby-factored-products-for-the-primitive-angular-spectrum.md)

For clarity, if a trial draws a fresh certified modulus and a prescribed set of readings, has mean work \(W\), and passes a further test with actual joint probability \(p>0\), independent repetitions cost \(W/p\) in expectation. If a modulus is held fixed across retries, the corresponding expected cost averages the conditional ratio \(W_D/p_D\) and must account for any \(p_D=0\). The acquisition above supplies the stated offset law and conditional readings. It gives no factor-success lower bound for a subsequent test.

There is a simple total variation statement for ordinary residue labels. For any other prior \(U'\) on the modulus interval with \(\|U'-U\|_{\rm TV}\le\epsilon<U(E)\), its conditional law on the same event is within \(\epsilon/U(E)\) of \(U(\cdot\mid E)\). Indeed, the common mass \(\sum_{D\in E}\min(U(D),U'(D))\) is at least \(\max(U(E),U'(E))-\epsilon\). Normalizing the two laws gives the bound. Applying the same affine map \(D\mapsto(aD+c)\bmod M_0\), or another common randomized kernel, can only decrease this distance. This compares **two conditioned laws**. Uniform \(D\) before certification does not by itself imply a uniform residue after certification. Likewise the generated Fourier modulus has a different prior, weighted by its nonzero-multiple mass. Equation (1) and the conditional work estimate do not transfer to that prior without control of its weight on \(E\). [Generated Fourier modulus law](independent-fourier-readings-at-one-generated-modulus.md)
