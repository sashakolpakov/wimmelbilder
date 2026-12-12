# A fixed deleted shift and a single bit for factorization

Alexander Kolpakov — Thanksgiving 2026

Deleting one value from a finite average can leave the sign of its bias computationally significant. Here the deleted value is always \(1\); the reported bit reveals neither of the two hidden factors nor the shift at which their character was evaluated. Even the auxiliary prime is fixed by the input length. A supplier on all odd composite inputs that improves on the fair-bit bound by a fixed fraction suffices for randomized polynomial-time factoring, apart from the cost of its calls. The reduction preserves bit length up to an absolute constant factor, which matters at the \(L_n[1/4,O(1)]\) target.

## The canonical bit

For odd composite \(N\), let \(p\) be its least prime and put \(v=N/p\). Let \(\ell=\ell(N)\) be the first prime congruent to \(3\bmod4\) at least \(\max(7,\operatorname{bitlen}N)\). Use a fair output if \(\ell\mid N\). Otherwise write \(\chi\) for the Legendre symbol at \(\ell\), set \(\epsilon=-\chi(N)\), and choose \(a\) uniformly from \(\mathbb F_\ell^\times\setminus\{1\}\). Return the sign
\[
                  \chi((a+p)(a+\epsilon v)),
\]
replacing a zero with a fresh fair sign. This defines one Bernoulli law per integer, with no shift or prime argument to the supplier.

For \(d=\epsilon N\), \(\chi(d)=-1\). The involution \(a\mapsto d/a\) pairs the nonzero shifts without a fixed point. On a pair, \(a+d/a\) is constant and \(\chi(a)\) has opposite signs. Since \((a+p)(a+\epsilon v)=a(a+d/a+p+\epsilon v)\), the mean on the full nonzero set is zero, including the fair fills. Consequently the mean after deleting a prescribed \(u\ne0\) is exactly
\[
                  -\frac{\chi((u+p)(u+\epsilon v))}{\ell-2}.                 \tag{1}
\]
Taking \(u=1\) gives the canonical law. Given the factors there is a simple exact implementation. With probability \(1/(\ell-2)\) return \(-\chi((u+p)(u+\epsilon v))\), filling a zero fairly, and otherwise emit a fair sign. Using an exact factoring routine only on that first branch gives expected cost \(\operatorname{poly}(\log N,\log\ell)+F(N)/(\ell-2)\) if \(F(N)\) bounds the expected cost of obtaining the least prime. This also works for a separately supplied large \(\ell\). [Reciprocal-pair identity and the true zero](https://github.com/sashakolpakov/wimmelbilder/blob/5233d2614b29621935fd75ae361446ff3172eb2f/research/2026-12-12-180404-992156Z-hourly-c090a7bd3b76/a-reciprocal-quotient-for-an-anonymous-shifted-character.md).

## Reduction using only padded integers

**Theorem.** Suppose that for each queried odd composite \(N\) the supplier generates independent signs whose law is within \((1-\eta)/(2(\ell(N)-2))\) total variation of the canonical law, for a known \(0<\eta\le1\). A common lower bound on \(\eta\) throughout the padding range suffices. On input \(n\) one can obtain a verified proper divisor with constant success probability using queries on integers of \(O(\log n)\) bits and \(\operatorname{poly}(\log n,1/\eta)\) additional bit work and calls. An oracle giving just the direction of every nonzero bias suffices as well, with arbitrary choices at ties. The padded inputs are generally outside the semiprime promise. Independent retries and recursive factoring give a verified full factorization. In particular the target cost is preserved by a supplier on all these inputs with expected time and reciprocal margin at most \(L_n[1/4,O(1)]\) uniformly over the queried range. Given full factorization, the canonical sign can conversely be generated at polynomial additional cost.

Remove factors of two and apply primality testing first. Write \(n=pq\) with \(p\) its least prime and \(L=\operatorname{bitlen}n\). Use target primes \(\ell\equiv3\bmod4\) in \([X,2X]\) for \(X\ge\max(2L+10,512)\). If any divides \(n\), division gives the result. For each target prime choose a uniform prime \(r\) in the interval
\[
                 U\le r<2U,\qquad U=2^{\ell-1}/n .
\]
Thus \(r>n\), and \(N=rn\) has bit length exactly \(\ell\). Its least prime is \(p\) even when \(n\) has repeated factors, and its complementary factor is \(rq\). The supplier sees only \(N\). Sample primes by rejection from the integer interval with primality tests. The prime number theorem gives expected polynomial work in \(\ell\). [Prime number theorem](https://dlmf.nist.gov/27.12) and [polynomial-time primality testing](https://annals.math.princeton.edu/2004/160-2/p12).

Let \(t=-\chi(nr)r\bmod\ell\), computable from public data. Its distribution need not be uniform. For all sufficiently large \(L\) each residue has probability at most \(32/\ell\); bounded inputs can be handled directly. In fact \([U,2U)\) contains at least \(U/(2\log U)\) primes, and the Brun–Titchmarsh inequality bounds the number in any reduced residue class modulo \(\ell\) by \(2U/((\ell-1)\log(U/\ell))+O(1)\). Here \(U\ge\ell^2\) for large inputs. At most two residues of \(r\) map to a given \(t\). This argument uses no lower bound for primes in any specified residue class. [Montgomery and Vaughan, *The large sieve*, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3).

On an arm where \(\ell\nmid p+1\), the direction of the mean in (1) for \(N=rn\) is
\[
                     -\chi((1+p)q)\,\chi(t+q^{-1}).                       \tag{2}
\]
The first factor is a fixed orientation at this arm. The sign at \(t=-q^{-1}\) can be taken arbitrarily for the purpose of the reduction. For a nonzero bias, the supplied sign has the same direction in expectation, with magnitude at least \(\eta/(\ell-2)\). At a fixed pad average \(O(\ell^2/\eta^2)\) fresh signs and take the direction of the mean to get an observation \(V\in\{-1,1\}\) of (2) with conditional error at most \(1/32\), by Hoeffding's inequality. No correct direction is required at a tie.

For each candidate \(z\bmod\ell\) consider the score \(B_z=\mathbb E[V\chi(t+z)]\) over independent pads and observations. In absolute value the true score at \(q^{-1}\) is at least \((1-32/\ell)(1-2/32)>3/4\). Furthermore, with \(g(b)=\Pr(t=b)\mathbb E[V\mid t=b]\),
\[
 \sum_z|B_z|^2
  =\ell\sum_b g(b)^2-\Big(\sum_b g(b)\Big)^2
  \le \ell\max_b\Pr(t=b)\le32 .
\]
The character inner product is \(\ell-1\) for identical translates and \(-1\) for distinct translates, by the fractional linear change of variables. Estimate every score to \(1/8\) from \(O(\log(2XK))\) independent pads per arm, where \(K\) is the number of arms, with simultaneous success probability at least \(7/8\) by choice of the absolute constant. Keep nonzero \(z\) with empirical absolute score at least \(1/2\), list their inverses as candidates for \(q\bmod\ell\), and always list \(-n\bmod\ell\). This last entry covers the exceptional case \(p=-1\bmod\ell\), when every native bias vanishes on that arm. The number of entries is at most \(1+32/(3/8)^2<230\) on the simultaneous good event. Restart the run if a list is oversized.

Choose the interval so that \(P=\prod\ell>n^{231}\). The prime number theorem for the fixed progression \(3\bmod4\) ensures \(X=O(L)\) by starting at the stated lower bound and doubling until the product test passes. Form a monic polynomial of degree 230 at each prime by taking the product of the linear factors for the list and padding with powers of the variable. Combine coefficients by the Chinese remainder theorem. On the simultaneous good event the resulting monic polynomial modulo \(P\) vanishes at \(q\); its integer representative satisfies \(q<P^{1/230}\). The monic small-root theorem lists all such roots in polynomial bit time. Test each by division into \(n\). This proof uses the same target factor \(q\) on every arm even though the sign in (2) can change. The bit lengths of \(r,N\) stay \(O(L)\). [Cohn and Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2) and [prime number theorem in fixed progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2).

## A public exclusion with corrupted prime and shift labels

There is also a joint-law result before fixing \(u=1\). At each native input \(n=pq\) with a fixed decomposition, choose a uniform prime \(\ell\) in the same kind of band and a uniform \(u\ne0\) in its field. Return \((\ell,u,Y)\), where \(Y\) uses a fresh uniform \(a\ne0,u\) and (1) gives its conditional mean. A uniform independent sign has exact whole-law error
\[
 w=\frac1K\sum_\ell \frac{1-2/(\ell-1)}{2(\ell-2)}
\]
because the product at the deleted shift has exactly two distinct roots. Suppose an independent-record supplier attains error at most \((1-\eta)w\) on the full distribution, allowing corruption of all three entries. Then a polynomial choice of the numerical \(X\) in \(L,1/\eta\) suffices for factor recovery. This version does not use padding.

Estimate the full histogram to TV error at most \(\eta w/4\) with high constant probability using polynomially many records. There are \(O(KX)\) cells; one extra cell may collect invalid records. Write \(\mu_{\ell,u}=1/[K(\ell-1)(\ell-2)]\). The true signed mass (positive-label mass less negative-label mass) is \(\mu_{\ell,u}a_s(u)\), where \(s=p+\epsilon q\) and \(a_z(u)=-\chi(u)\chi(c(u)+z)\), \(c(u)=u+\epsilon n/u\). Clip each empirical signed mass to \([-\mu_{\ell,u},\mu_{\ell,u}]\) and divide by \(\mu_{\ell,u}\) to get \(v_{\ell,u}\). The unscaled signed-mass error is at most twice the joint TV error, and clipping only decreases it. Since the true signed masses have total absolute value \(2w\), it follows that
\[
 \sum_{\ell,u}\mu_{\ell,u} v_{\ell,u} a_s(u)\ \ge\ 3\eta(2w)/4 .
\]
The two zero positions per arm contribute zero. The scores \(S_\ell(z)=\sum_{u\ne0}v_{\ell,u} a_z(u)/(\ell-1)\) are bounded in magnitude by one. Their weighted mean at the true \(s\), with weights proportional to \(1/(\ell-2)\), is at least \(\eta/2\) for \(\ell\ge7\). These weights differ by a factor of at most three across the band. At least \(\eta K/12\) arms therefore have true score at least \(\eta/4\). For each arm \(\sum_z|S_\ell(z)|^2\le2\ell/(\ell-1)\), by the same translate identity as above after combining the two preimages of every attainable \(c(u)\) with their factors \(-\chi(u)\). Indeed the squared norm of these unnormalized combined values is at most \(2(\ell-1)\). Thus each list of candidates above threshold has size at most \(A=\lceil 40/\eta^2\rceil\) for \(\ell\ge7\).

Map each listed trace \(z\) to \(z^2-2\epsilon n\bmod\ell\), targeting the same integer \(H=p^2+q^2<n^2\) on every arm. The product of the agreeing primes is at least \(P^{\eta/24}\). Combine the local monic list polynomials of degree \(A\) into one polynomial modulo \(P\). Its evaluation at \(H\) has gcd at least \(P^{\eta/24}\). Choose \(X\) by doubling until \(2\log n<(\eta/24)^2\log P/A\). Then the monic small-root theorem with unknown divisor lists \(H\). The numerical \(X\) is polynomial in \(L,1/\eta\) by the same fixed-progression prime number theorem. Recover \(p+q\) and \(|p-q|\) by integer square roots of \(H\pm2n\) and verify each factor. The use of clipped signed masses lets the comparison be made at the scale of the small bias.

## Numerical controls

The small-field check enumerated 366,264 shift and fair-fill outcomes across 68 arms. It verified (1) for all 3,124 deleted fibers, including 136 deletions with zero bias, and checked 192,572 entries of the character Gram matrices. Repeated prime factors occur in the test set.

For the public-exclusion experiment we used a 239-bit semiprime and 53 primes. Each of two trials generated a histogram over 31,234 signed cells by multinomial and binomial draws, representing 1,307,777,481,248 independent records per trial. The simulator used the known factors and binary64 probabilities. The decoder saw the histogram and the public input. With unaltered records, all 53 winning residues were correct. In the second trial, the simulator halved the biases at 51 primes and changed the traces at 283 and 331. The resulting whole-law error was \(0.52750825\,w\), where \(w=0.00095923935\). Those two winners were wrong; continued-fraction reconstruction on the 484-bit CRT product nevertheless returned both factors, which passed division. This experiment checks a specified corruption pattern and the decoder using the winning residue on each arm. The general corruption guarantee uses the lists proved above.

For fixed deletion at \(1\), a separate test enumerated 39,253 prime pads at six small input/prime pairs and checked a further zero-bias example at \(\ell=43\), \(p=257\). At the same 239-bit semiprime used above, 22,013 odd proposals produced 256 certified prime pads, 128 each at \(\ell=487\) and \(491\). The padded inputs had the prescribed lengths in every case. To simulate a supplier with half the native bias we generated binomial counts of repeated signs using the known factors and binary64 probabilities. The two arms represented 1,926,963,200 and 1,958,879,232 signs respectively. The decoder's winning residues for \(q^{-1}\) were 276 and 392, with opposite orientations. Both matched the held-out answer. This last experiment stops at the two local residues. Acquisition of a useful sign bias from an unfactored input within \(L_n[1/4,O(1)]\) remains open.
