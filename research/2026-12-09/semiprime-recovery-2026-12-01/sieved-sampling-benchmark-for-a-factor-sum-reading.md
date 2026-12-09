# A sieved sampling benchmark for a factor-sum reading

Let \(N=pq\) for distinct odd primes, \(s_*=p+q\), and let \(I\) be a public interval of \(L\) consecutive integers containing \(s_*\). On a requested lag \(h\bmod U\), with \(U>2s_*\), a single tested candidate gives a sign of exact mean
\[
       \gamma_I\cos(2\pi h s_*/U),\qquad
       \gamma_I=\frac{1}{L}
       \exp\!\left((\log 2+o(1))\frac{\log L}{\log\log L}\right).
       \tag{1}
\]
The asymptotic is uniform as \(L\) grows on inputs passing the preliminary trial divisions. The sampler costs expected polynomial time in the input, lag and interval bit lengths. The arithmetic sieve is Hittmeir’s hyperbolic sieve for Fermat factorization. Here it gives a precise sampling benchmark for the [single-label Fourier reading](two-labeled-thresholds-for-the-factor-sum.md) and the [swap reading](swap-test-for-the-factor-sum.md). [Hittmeir, *Integer factorization as subset-sum problem*, Lemma 3.4 and §§3–4](https://arxiv.org/html/2205.10074v2#S4)

## One exact uniform draw

Take the largest initial product \(M\) of consecutive odd primes, starting at 3, with \(M\le L\). Use \(M=1\) if necessary. Sieve these primes and test each against \(N\), returning any proper factor. For each remaining \(\ell\mid M\) make the table
\[
 H_\ell=\{u+N/u\bmod\ell:\ u\in\mathbb F_\ell^\times\},\qquad
 |H_\ell|=(\ell+\chi_\ell(N))/2
\]
where \(\chi_\ell\) is the Legendre symbol. The involution \(u\mapsto N/u\) has \(1+\chi_\ell(N)\) fixed points, and its orbits are exactly the fibers of the displayed map. In particular \(s_*\bmod\ell\in H_\ell\). Uniform sampling of the distinct table entries gives the desired image law. A uniform hyperbola point \(u\) gives twice as much mass to two-element fibers as to singletons. One can convert this actual point source to the uniform image by accepting \(u+N/u\) with probability reciprocal to its fiber size, **separately at each prime**, at most two expected draws per coordinate.

Let \(A\subseteq I\) comprise the integers passing every local table. To draw from \(A\), choose the local images independently and uniformly and combine them by CRT to obtain \(r\bmod M\). Let \(a_r\) be the least integer in that class at or above the left endpoint of \(I\). Choose \(j\) uniformly from \(0,\ldots,\lceil L/M\rceil-1\) and propose \(a_r+jM\). On overflow beyond \(I\) retry the entire draw. Each admissible integer has the same proposal probability, and acceptance is at least \(\lfloor L/M\rfloor/\lceil L/M\rceil\ge1/2\). Only the individual prime tables are enumerated.

For the accepted \(s\), test whether \(s^2-4N\) is a nonnegative integer square, whether \((s\pm\sqrt{s^2-4N})/2\) are positive integers, and whether they give a proper factorization of \(N\). Only \(s=s_*\) passes. One may return the verified factor on success. To produce the reading, instead emit a sign of mean \(\cos(2\pi hs/U)\) on success and an independent fair sign otherwise. Comparing independent uniform random bits against a progressively refined cosine probability costs expected polynomial time. Thus \(\gamma_I=1/|A|\) exactly, and the cyclic Fourier coefficients at \(\pm s_*\) are \(\gamma_I/2\).

Writing \(j_M\) for the number of primes dividing \(M\), complete periods and the possible final partial period give
\[
      |A|\asymp L\,2^{-j_M}\prod_{\ell\mid M}(1+\chi_\ell(N)/\ell)
\]
with absolute constants, since \(M\le L\). The prime number theorem gives largest included prime \((1+o(1))\log L\) and \(j_M=(1+o(1))\log L/\log\log L\). The logarithm of the correction product is \(o(j_M)\) uniformly, for instance by the harmonic sum bound up to the largest prime. This proves (1) and makes the local table sizes polynomial in \(\log(2L)\). Short intervals can use the exact counts or the displayed constant-factor bounds directly. The exact uniform sampler never needs \(|A|\) as input. The scalar signal is obtained by a verified guess; the local image alone contains many other traces.

## Balance and a small discriminant

For \(3<p<q<2p\), \(X=\lceil\sqrt N\rceil\) and \(I=[1,3X]\) supply (1) on every input passing trial division. The exponential factor in (1) multiplies the unsieved gain \(1/(3X)\), giving \(X^{-1+o(1)}\). This exceeds the order-\(1/X\) gain of the single-label crossed-product sampler while using a direct candidate check. For any ratio one may use \(I=[1,N+1]\) and the same proof. An interval with several proper factor-pair sums, as can occur for a general composite, instead gives one cosine per verified distinct sum, each multiplied by \(1/|A|\).

There is also an input-adaptive improvement when the odd part of the gap is small. Write \(B_*=(p+q)/2\), \(B_0=\lceil\sqrt N\rceil\), \(v=(q-p)/2=2^e u\) with \(u\) odd, and \(n=\lceil\log_2(2N)\rceil\). Then
\[
 B_*^2-N=v^2,\qquad B_*-\sqrt N=\frac{4^e u^2}{B_*+\sqrt N}.
\]
Draw \(e',j\) independently and uniformly in \(0,\ldots,n\), set \(D=4^{e'}\), \(H=2^j\), and list the roots of \(B^2=N\bmod D\) by binary lifting (one class at \(D=1\), at most four otherwise). Choose uniformly among root classes meeting \([B_0,B_0+H)\); if there are none emit a fair sign. In a chosen class write \(B=r+Dz\). For the consecutive interval of admissible \(z\), of length \(L'\), run the sampler above using the inverse images of \(H_\ell\) under \(z\mapsto 2r+2Dz\bmod\ell\). This affine map is invertible at every odd sieve prime, so all local counts and prices carry over. Test the resulting \(s=2B\) as before. This combines two existing pieces of arithmetic on the actual candidate interval. [Dyadic gap progressions and their direct search cost](factor-gap-and-labeled-readings-on-shifted-windows.md)

On the choice \(e'=e\) and the first \(H>B_*-B_0\), the correct root class is chosen with probability at least \(1/4\). Its length satisfies \(L'\asymp W\), where \(W=1+u^2/(B_*+\sqrt N)\), by the second identity and the endpoint rounding of the progression. This branch gives gain at least
\[
 \frac{1}{4(n+1)^2 L'}
 \exp\!\left((\log 2+o(1))\frac{\log L'}{\log\log L'}\right)
 \qquad(L'\longrightarrow\infty).
\]
For bounded \(L'\) use \(1/[4(n+1)^2L']\). All other branches either verify the same unique proper factorization or contribute a fair sign. Mixing this experiment in equal proportions with the full balanced-interval sampler preserves at least half of each guarantee. For an unknown ratio, one may give a third fixed share to \([1,N+1]\) and keep \([1,3X]\) as a potentially empty-of-target component. A public lag modulus greater than \(2(N+1)\) works across these choices. All possible sieve primes for this mixture are bounded by a polynomial in \(n\), so preliminary trial division through that public bound can handle factor exits before any sign queries.

For comparison, guessing the factor itself uniformly among the primes in \([X/2,2X]\) gives order \((\log X)/X\) balanced success by the prime number theorem; uniform integer proposals and primality testing cost expected polynomial time per selected prime. At each odd sieve prime the candidate factors already range over all units. For the local hyperbola-point proposal the true trace has mass \((2-\mathbf1_{\ell\mid(p-q)})/(\ell-1)\). It can help when both factors give distinct roots, but repeated roots can occur simultaneously at several primes. The image sampler equalizes those masses without any assumption about the gap. The dyadic progression above extracts real information from a large power of two dividing the gap. Adding further odd sieve primes whose product exceeds the interval length loses the complete-period acceptance argument; the cost of obtaining a surviving candidate in that interval must then be established separately.

## Information in a returned bit

On a fixed input with passed preliminary checks, suppose only the sign is disclosed, with fresh independent randomness at each lag. Its mean is \(\gamma\cos(2\pi hs_*/U)\) for the chosen sampler or mixture. For one sign of conditional bias \(z\), total variation from fair is exactly \(|z|/2\) and relative entropy is \(d(z)=((1+z)\log(1+z)+(1-z)\log(1-z))/2\), with \(0\log0=0\). Its maximum over lags is \(d(\gamma)\), attained at \(h=0\), and \(d(\gamma)\le\gamma^2\) by chi-squared divergence. For \(m\) adaptive lags, the chain rule and Pinsker’s inequality bound transcript total variation by \(\min(1,\sqrt{m d(\gamma)/2})\le\min(1,\gamma\sqrt{m/2})\), including the caller’s own coins and public calculations in both experiments. For the full balanced interval, even \(m=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) contributes \(o(1)\) total variation. The sampler itself sees and verifies its proposed trace, with success probability \(\gamma_I\) per draw. Observing that verification uses more information than observing its returned sign.
