# Random prime padding and residue tests

Fix a sufficiently large odd \(n\), an integer \(4\le b\le4\sqrt n\) and a fixed integer \(a\ge4\). Put \(S=n^a\), \(t=4n/(b+1/2)^2\) and \(\eta=1/(100b)\). Draw a prime \(Q\) uniformly from \([S,2S]\), then a prime \(P\ne Q\) uniformly from \([tQ,(1+\eta)tQ]\). These are the two primes used to test for a unitary divisor \(e\parallel n\) in \((b/4,b]\), where \(\gcd(e,n/e)=1\). The joint probability of any two specified residues of \(P,Q\) modulo \(n\) is at most \(C_a/\varphi(n)^2\). This gives a direct comparison with two independently sampled units for any test using the residues.

## What the pads count

Write \(D_b(n)=\#\{e\parallel n:b/4<e\le b\}\). For every eligible \(P,Q\), the number of **unordered** coprime factorizations of \(nPQ\) with factor ratio at most four is exactly \(D_b(n)\). The primes exceed \(4n\), so they must occur on opposite sides. Label the factor containing \(P\) as \(Pe\). The other factor is \(Qn/e\), and the ratio test says \(U/4\le e\le U\) with \(U=2\sqrt{nQ/P}\). Our choice gives \(b<U<b+1\), so the integer points are precisely those in the stated window. This is a bijection, including when \(4\mid b\). In particular averaging this count over the pads returns \(D_b(n)\) exactly. [Balanced-divisor window and prime sampler](sparse-errors-in-balanced-divisor-decisions.md)

## Pointwise comparison with independent uniform units

Let \(\mathcal U_n=(\mathbb Z/n\mathbb Z)^\times\). In an interval \((x,x+Y]\) with \(Y>n\), the Brun–Titchmarsh inequality bounds the number of primes in each specified residue from \(\mathcal U_n\) by \(2Y/(\varphi(n)\log(Y/n))\). Rounding or including an endpoint can be handled by enlarging the interval by two. [Montgomery and Vaughan, *The large sieve*, Theorem 2, equation (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

In the first draw \(x=Y=S\). In the second draw, conditional on **any exact first prime** \(Q\), we have \(x=tQ\gg n^a\), \(x\ll n^{a+1}\), and \(Y=x/(100b)\gg x^{1-1/(2a)}\). In both cases \(\log(Y/n)\gg_a\log x\). The prime number theorem in short intervals supplies \(\gg Y/\log x\) eligible primes, uniformly here since \(Y\ge x^{3/4}\) for large \(n\). Removing the single prime \(Q\) preserves this lower bound. [Huxley's zero-density estimate](https://doi.org/10.1007/BF01418933) · [Uniform short-interval statement, Bazzanella, p. 83](https://doi.org/10.1017/S1446788709000020)

Dividing these bounds gives \(O_a(1/\varphi(n))\) for each individual residue in either draw. Sum the conditional bound over all possible first primes in the specified residue to get
\[
  \Pr(P\bmod n=u,\ Q\bmod n=v)\le \frac{C_a}{\varphi(n)^2}
  \qquad (u,v\in\mathcal U_n).
\]
With capped rejection sampling the same inequality holds for the probability of **emitting** the indicated pair, counting exhaustion as failure. Capping can only decrease each prime's emitted probability at each stage. With \(L^3\) trials per draw, \(L=\operatorname{bitlength}(n)\), both draws succeed with probability \(1-\exp(-\Omega_a(L^2))\). Conditioning on this success changes the constant by a bounded factor.

## Consequences for verified tests

Let \(F(u,v)\in[0,1]\) be the success probability of a test with independent internal coins. The test may use \(n,b\). If \(U_1,U_2\) are independent uniform units modulo \(n\), then
\[
    \Pr_{\rm pads}(\text{success})\le C_a\,\mathbb E F(U_1,U_2)
\]
whenever the test reads the pads through their two residues. Uniform units are directly obtainable by gcd rejection. The expected number of trials per unit is \(n/\varphi(n)\le1+\omega(n)\), by ordering the distinct prime divisors \(p_i\ge i+1\) in the Euler product for this ratio. Several checks on the same pair can be combined into a single success event.

For a test chosen from previous observations and run on a **fresh** pair, the one-step comparison holds at each fixed history. If the corresponding fresh-unit success probability at step \(i\) is at most \(\alpha_i\) uniformly over histories, the chance of at least one success in \(k\) steps is at most \(C_a\sum_{i=1}^k\alpha_i\). For a procedure whose history consists of emitted residue pairs and independent coins, comparing an arbitrary event on all \(k\) successive successful draws by multiplication of conditional bounds instead gives \(C_a^k\), allowing the bounded conditioning factor in \(C_a\). These estimates concern residue observations.

For example, on \(n=pq\) with distinct odd primes, consider \(\gcd(n,P^j-Q^j)\) for a supplied positive integer \(j\). Under the independent-unit proposal the ratio is uniform in \(\mathcal U_n\). Put \(r_\ell=\gcd(j,\ell-1)/(\ell-1)\). The probability of a proper factor is exactly \(r_p(1-r_q)+r_q(1-r_p)\), by cyclicity at each prime and CRT independence. The padded test has at most \(C_a\) times this probability. If \(p-1\mid j\) and \(q-1\nmid j\), the direct proposal already succeeds with probability at least \(1/2\) using \(O(\log(2j))\) modular multiplications.
