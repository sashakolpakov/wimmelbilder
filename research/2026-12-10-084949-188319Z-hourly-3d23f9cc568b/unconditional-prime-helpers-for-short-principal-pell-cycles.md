# Unconditional prime helpers for short principal Pell cycles

Let \(N>1\) be odd and nonsquare, and put \(L=\lceil\log_2(2N)\rceil\). In expected polynomial bit work in \(L\), one can generate a prime \(r\le8N^2\) satisfying
\[
                    r\equiv1\pmod4,\qquad (N/r)=-1 .                 \tag{1}
\]
One can obtain any requested number \(K\) of distinct such primes in expected polynomial work in \(K+L\). If \(N\equiv1\bmod4\) and some prime divisor of \(N\) is \(3\bmod4\), **every** prime passing (1) makes the fundamental positive norm-one unit of \(\mathbb Z[\sqrt{rN}]\) give a proper divisor of \(N\). A bounded continued-fraction scan implements the readout whenever that unit meets the specified height cap.

A separate count below gives balanced semiprimes for which a fixed finite menu shortens the regulator and yields the split. The occurrence of a short unit in a randomly generated prime-helper bank remains an additional arithmetic condition. The earlier helper source gives numerically polylogarithmic primes under its stated zero-free estimate, and proves the single-prime sign criterion for Blum semiprimes with \(r\equiv N\bmod8\). The earlier squareful-input extension proves the global-sign obstruction in the actual order for \(rN\equiv1\bmod8\). [Prime-helper source, §§1–3](https://github.com/sashakolpakov/wimmelbilder/blob/9c35ae7f79a7b97429a855453438fcaef3189af8/notes/real-fundamental-unit-mixed-sign-helper-source.md) · [Squareful inputs and the conductor](squareful-input-mixed-unit-helper.md)

## Generating the prime and its certificate

Choose \(a,b\) independently uniform in \(\{1,\ldots,2N\}\), with the factorization of \(z=a^2+b^2\) supplied by the sampling procedure. Draw a factored Gaussian integer uniformly in the first quadrant of the disk of norm at most \(8N^2\) and retain the indicated square. The square occupies a constant fraction of its lattice points. Gaussian primes have rational norms equal to primes or prime squares, so the rational prime factors of \(z\) are available. The disk sampler takes polynomial expected bit work. [Lebowitz-Lockard and Pomerance, Theorem 2](https://math.dartmouth.edu/~carlp/kalai.pdf#page=6)

Keep the draw when \(z\) is odd, \(\gcd(z,N)=1\), and the Jacobi symbol \((z/N)=-1\). Opposite parity has probability \(1/2\), independently of the reductions modulo the odd prime powers of \(N\). At an odd prime \(p\mid N\), reduction of \(a+ib\) is uniform in \(\mathbb F_p[i]\). Its unit probability is \((1-1/p)^2\) in the split case and \(1-1/p^2\) in the inert case. On units the norm is uniform on \(\mathbb F_p^\times\), by multiplication of the two split coordinates or by surjectivity of the finite-field norm. The Legendre signs are independent and fair conditional on all unit tests. At least one prime exponent in \(N\) is odd, so their product with these exponents is a fair Jacobi sign. The full retention probability is at least \((\varphi(N)/N)^2/4\ge1/[4(L+1)^2]\), by ordering the distinct primes and multiplying \(1-1/p\).

Some odd prime divisor \(r\) of \(z\) then has both odd valuation and \((r/N)=-1\). All primes \(3\bmod4\) have even valuation in a sum of two squares. Thus \(r\equiv1\bmod4\) and quadratic reciprocity gives (1). The public certificate consists of a primality test, the congruence and the Jacobi test.

For \(K\) distinct outputs, write \(J=K+L+1\), \(B=64J^3\). At each draw take a square of side length
\[
      M=2NB\prod_{\substack{r\ {\rm already\ returned}\\r\le B}}r
\]
and use the disk of norm at most \(2M^2\). The box gives independent uniform residues modulo 2, \(N\), and the product of the indicated old primes. Impose the same retention tests and exclude norms divisible by those old primes. Their added unit factors leave probability at least \(1/(4J^2)\), by the same ordered-prime product bound. For any old \(r>B\), the two lines \(a^2+b^2=0\bmod r\) give probability at most \(2/r+2/M\) even before conditioning, by counting \(b\) for each \(a\). Excluding all these incidences costs at most \(4K/B\), leaving at least \(1/(8J^2)\). Every accepted norm yields a new prime. Since \(\log M=O(L+K\log J)\), every retry and prime factor inspection fits the stated expected bit cost.

An alternative implementation uses only ordinary uniform factored integers. In either square of side \(M\), let \(\delta\) be the lower bound just proved on its good fraction. Each good norm contains a new prime passing (1). Each norm \(z\) has at most \(4\tau(z)\) representations as a sum of two squares, where \(\tau\) counts positive divisors. Also \(\tau(z)^2\le\tau_4(z)\), the number of ordered factorizations into four positive factors, and \(\sum_{z\le X}\tau_4(z)\le X(1+\log X)^3\) by three harmonic sums. Cauchy–Schwarz gives at least \(c\delta^2 M^2/(1+\log(2M^2))^3\) distinct good norms for an absolute \(c>0\). A uniform factored integer in \([1,2M^2]\) therefore contains an eligible new prime with inverse-polynomial probability. Check all the listed primes and repeat. [Kalai, *Generating Random Factored Numbers, Easily*](https://www.microsoft.com/en-us/research/publication/generating-random-factored-numbers-easily/)

## Why the first unit gives a divisor

Assume the two additional hypotheses on \(N\), let \(D=rN\), and write the first positive norm-one unit as \(\epsilon=x+y\sqrt D>1\) in the integral order. The coprimality \(\gcd(r,N)=1\) makes \(D\) nonsquare. Since \(D\equiv1\bmod4\), the Pell equation forces \(y\) even and \(x\) odd. The coprime integers \(A=(x-1)/2\) and \(B_1=(x+1)/2\) satisfy
\[
                         B_1-A=1,\qquad AB_1=rN(y/2)^2.
\]
If \(x\) has a single sign modulo \(N\), all prime powers in \(N\) divide the same member of this pair. Assign the whole factor \(N\) to that member and \(r\) to the member it divides. After division both quotients are coprime positive integers with square product, hence squares. This argument includes repeated prime factors in \(N\).

If both factors went to \(A\), then \(A=Dv^2,\ B_1=u^2\) and \(u+v\sqrt D\) is a smaller positive unit of norm one whose square is \(\epsilon\). If both went to \(B_1\), the same construction from \(A=u^2,\ B_1=Dv^2\) gives a norm-minus-one unit, impossible modulo an input prime \(3\bmod4\). In the two remaining cases the difference \(B_1-A=1\) gives \(Nu^2\equiv1\) or \(-1\bmod r\). Both contradict (1) since \((-1/r)=1\). Thus \(x\) has both signs on the prime-power factors of \(N\), and \(1<\gcd(x-1,N)<N\).

For a public numerator cap \(2^H\), scan successive convergents \(x/y\) of \(\sqrt D\) until \(x>2^H\). Test \(x^2-Dy^2=1\) with positive \(x,y\), then verify the gcd. Every positive Pell solution is reduced and satisfies \(|x/y-\sqrt D|=1/[y^2(x/y+\sqrt D)]<1/(2y^2)\), so it occurs as a convergent. The first solution encountered is therefore fundamental. Convergent denominators grow at least as Fibonacci numbers and partial quotients are at most \(2\lfloor\sqrt D\rfloor\), giving \(O(H+1)\) steps on \(O(H+\log D)\)-bit integers, including the stopping comparison. The running time is polynomial in the numerical numerator bit cap \(H\). [Bounded Pell scan](semiprime-recovery-2026-12-01/bounded-pell-multipliers-and-balanced-inputs.md)

## An unconditional family with a shorter padded regulator

Write \(\mathcal R_D=\log\epsilon_D\) for the natural logarithm of the fundamental positive norm-one unit in the integral order. For every fixed \(\eta>0\) there are a finite public menu of squarefree helpers \(c>1\), all \(1\bmod8\), and an absolute fixed exponent \(k\), such that for all sufficiently large \(X\) at least \(\gg_\eta\sqrt X/(\log X)^k\) distinct \(N=pq\le X\) satisfy
\[
 p\equiv q\equiv7\pmod8,\quad p<q<(1+\eta)p,\quad
 \mathcal R_N\ge\log N-O_\eta(1),\quad
 \mathcal R_{cN}=\tfrac12\log N+O_\eta(1)
\]
for a menu member whose fundamental unit separates \(p,q\). Both logarithms give the maximal-order regulator here. The radicands \(D=N,cN\) are squarefree and \(1\bmod8\), odd half-coordinates cannot solve the norm equation modulo eight, and a prime \(3\bmod4\) excludes negative norm.

Use Heath-Brown's slope construction with a choice of its common translate. Construct \(k\) distinct integers \(a_i>0\) satisfying \(\gcd(a_i,a_j)=|a_i-a_j|\) for \(i\ne j\). Start with 1 and replace a set by \(\{T\}\cup\{T+a_i\}_i\), taking \(T\) a multiple of every \(a_i\). The old pairwise differences still divide the entries in their pairs, and each new difference \(a_i\) divides \(T\). At each step take \(v_2(T)\) even and at least three larger than all old valuations, and give \(T\) odd part \(1\bmod8\). Such multiples exist by increasing the 2-power and multiplying the odd part of the least common multiple by its inverse modulo eight. All entries keep even 2-adic valuation and odd part \(1\bmod8\). The final translate can be made large enough to give \(\max a_i/\min a_i<1+\eta/2\). [Banks, Pollack and Pomerance, Lemma 3.1 and its attribution](https://arxiv.org/pdf/1908.06161#page=3)

The forms \(8a_i t-1\) are admissible because \(t=0\) avoids zero for every prime. Maynard's theorem gives a fixed \(k\) large enough that at least two of them are prime for \(\gg T/(\log T)^k\) integers \(t\in[T,2T]\). Replacing \(t\) by \(t+1\) gives positive intercepts if required. For \(a_i<a_j\) put \(g=a_j-a_i,\ u=a_j/g,\ v=a_i/g\), so \(u=v+1\). The menu contains the squarefree kernel \(c\) of each \(uv\), written \(uv=cw^2\). Consecutive positive \(u,v\) are coprime and cannot both be squares, so \(c>1\). Since \(uv=a_i a_j/g^2\), its 2-adic squareclass gives \(c\equiv1\bmod8\). [Maynard, Theorem 3.4](https://compositio.nl/Content/prize2018_maynard.pdf#page=5)

For prime values \(p=8a_i t-1,\ q=8a_j t-1\), one has \(up-vq=-1\). Therefore \(x=up+vq\) satisfies
\[
           x^2-4cw^2N=1,\qquad x-1=2up,\qquad x+1=2vq .
\]
Discard a finite initial range so \(p,q\) exceed every menu coefficient. The displayed unit \(x+2w\sqrt{cN}\) is fundamental for sufficiently large \(N\). It is \(O_\eta(\sqrt N)\), whereas the square of any positive nontrivial norm-one unit of the integral order exceeds \(cN\). Its signs at the odd primes of the helper are also prescribed, positive on the primes of \(u\) and negative on the primes of \(v\).

For the unpadded first unit the same consecutive-factor decomposition forces \(p,q\) onto opposite sides, since either common-side allocation yields a smaller positive unit or a negative-norm unit. Thus \(p i^2-q j^2=e\) for positive integers \(i,j\) and \(e=\pm1\). The relation \(up=vq-1\) gives \(q(vi^2-uj^2)=i^2+ue\). Its parenthesis is a nonzero integer since \(u/v\) is nonsquare, hence \(i^2\ge q-u\). The unpadded unit's scalar is \(2p i^2\pm1\), giving the stated lower bound. Finally choose \(T\asymp_\eta\sqrt X\) with all candidate products at most \(X\). Each fixed index pair gives strictly increasing products, bounding multiplicity by \(\binom{k}{2}\). The helpers in this count may be composite. The finite menu can also recover these factors by testing \(1+4uvN\) for squareness. The count measures a shortening of the principal cycle on this family. It gives no incidence estimate for primes generated in the first section.

## Prior unconditional prime counts

For distinct Blum primes the archive already implies an unconditional prime bank at a larger polynomial numerical scale. In its interval \((X,2X]\), \(X=\max(8N,m_0)^C\) for a sufficiently large absolute \(C\), sum the four prime cells with \(\chi_{-4}=+1\) and \(\chi_N=-1\), where \(\chi_N(r)=(r/N)\). Their principal share is \(1/4\). Among the nontrivial characters constant on these cells, \(\chi_N\) and \(\chi_{-4}\chi_N\) take value \(-1\), so an exceptional zero for either increases the share. The remaining character \(\chi_{-4}\) has no positive real zero, since its Dirichlet beta series is positive by pairing successive terms. All other character corrections cancel on summation. Taking the archive's uniform error per cell small proves a constant lower bound on the accepted fraction of primes. Uniform rejection thus already supplies distinct helpers on this semiprime branch, for example any polynomial number in \(L\) on sufficiently large inputs. The factored-norm proof above applies to every odd nonsquare \(N\) and gives the explicit single-helper bound \(8N^2\). [Earlier signed cell estimate (1)](semiprime-recovery-2026-12-01/pointwise-polynomial-conductor-mixed-pell-fields.md) · [Thorner and Zaman, Corollary 1.4](https://arxiv.org/pdf/2108.10878v2#page=3)
