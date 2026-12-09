# Two registration marks and an odd dark site

Let \(N=pq\) for distinct odd primes. The dark bins of the public Jacobi spectrum are the multiples of either prime. We omit the publicly recognizable multiples of \(N\) and use odd addresses. The [rational-width decoder](rational-width-parity-and-factor-residues.md) used means across several grids. Here a parity scan selects a single dark site. Every admitted, fully registered record yields a factor. From \(N\) one can sample any two of its three registers given admission, and in specified ranges part of the third one too.

## Selecting the site

Take an integer \(J\) uniformly in \(0,\ldots,X-1\). Let \(D_J\) consist of \(2j+1\) for \(0\le j<J\) and \(1<\gcd(2j+1,N)<N\). Admit when the count is odd. Split the current set according to the next least significant address bit, and keep the unique child with odd count. At precision \(T=2^h\) this determines a residue modulo \(T\). At full precision the leaf contains one \(W<2X\), with \(\gcd(W,N)\) proper. These are parity readings on submasks of one common prefix. The cutoff is hidden.

Write \(c_r=(r-1)/2\) and \(n_r=\lfloor(J+c_r)/r\rfloor\) for \(r=p,q\). The odd multiples of \(r\) in the prefix are \(r,3r,\ldots,(2n_r-1)r\). Adding the two lists modulo two cancels each shared site. The admission sign is \((-1)^{n_p+n_q}\). For \(J\) uniform on a full \(N\)-cycle its mean is \((-1)^{(N-1)/2}/N\). Indeed each floor has the parity of \(J+c_r-((J+c_r)\bmod r)\). The two least residues are independent by CRT and each has alternating-sign mean \(1/r\). The constant sign is \((-1)^{c_p+c_q}=(-1)^{(N-1)/2}\). Translation by \(N\) preserves the admission sign. Thus whenever \(X\) is a positive multiple of \(N\), the exact admission probability is
\[
 A_N=\tfrac12\bigl(1-(-1)^{(N-1)/2}/N\bigr).
\]

## Two reference marks

Use a power of two \(B>4X\) and place reference marks at 0 and 2. Draw an independent uniform odd \(a\bmod B\) and uniform \(b\bmod B\), then apply the same registration \(x\mapsto ax+b\) to the sites and marks. This map permutes residue classes at each depth and respects their subdivisions. Hence the recorded leaf is \(Y_*=aW+b\bmod B\). The other registers are \(Y_0=b\) and \(Y_2=2a+b\bmod B\). The bits of \(Y_*\) specify every branch taken and both children's parity signs along the path.

Conditional on **any** admitted cutoff, each pair has a public exact sampler. Start with one uniform register. For the pair of marks add twice a uniform odd residue. For either pair containing the site add a uniform odd residue, since \(W\) and \(W-2\) are odd. At \(X=N\), the exact admission coin gives the unconditional pair sampler, including rejection, in expected polynomial bit work. The conditional laws also serve an observer who requests one more register after seeing the first.

The two marks together give \(a\bmod B/2\) by halving their difference. A full triple then yields
\[
 W\equiv (Y_*-Y_0)a^{-1}\pmod {B/2}.
\]
The least residue is \(W\), since \(0<W<2X<B/2\). One joint draw at \(X=N\) therefore gives a verified factor with probability \(A_N\). With both full marks and only the bottom \(h\) site bits, the recovered quantity is \(W\bmod T\), for \(T\le B/2\). Conversely, a sample of that residue with its correct admission law suffices to generate the partial joint record using independent \(a,b\).

## How much of the third register can be generated?

The path through depth \(h\) depends on \(n_p,n_q\bmod T\) and the prime classes modulo \(T\). A full run of \(T\) consecutive odd multipliers visits each odd class twice. Hold \(n_q\) fixed and let \(n_p\bmod T\) be uniform. The experiment rejects with probability one half and otherwise selects a uniform odd residue for **every** choice of the prime classes. To prove this, fix the admitted parity of \(n_p\). Toggling bit \(i\ge1\) adds or drops \(2^i\) consecutive odd multiples. They hit each odd class modulo \(2^{i+1}\) once and every odd class modulo \(2^i\) twice. Earlier selections stay the same and the next choice reverses. The \(h-1\) free bits of \(n_p\) therefore map bijectively to the \(h-1\) nontrivial bits of the selected residue. The proof works with the primes exchanged.

For the longer cutoff \(X=TN\), an explicit error bound needs no preprocessing. Conditional on \(J\bmod T=t\), the \(p\)- and \(q\)-coordinates are independent by CRT. For a count \(u\bmod T\), the number of local lifts producing it is
\[
 r/T+\mathbf1_{t\in I_{r,u}}-d_r/T,\qquad
 d_r=r\bmod T,\qquad I_{r,u}=ur-c_r+\{0,\ldots,d_r-1\}\pmod T.
\]
This counts positions of residue \(t\bmod T\) in \(r\) consecutive sites modulo \(rT\). Divide by \(r\) for the probability. Averaging the product over \(t\) cancels both centered linear terms. The remaining covariance divided by \(N\) has absolute value at most \(1/(4N)\) by Cauchy–Schwarz for indicators. The total variation distance of the pair of counts from independent uniforms is at most \(T^2/(8N)\). Taking the path and applying an independent registration can only decrease the error. In particular, a fair admission coin and a uniform odd residue on acceptance simulate both full marks and \(h\) bits of the leaf to this accuracy. Drawing the marks and residue takes \(O(\log X)\) random bits when \(B\) is the first power of two above \(4X\).

The **short** cutoff admits a different bound. Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). For \(T=2^h\ge2\) and \(1/\eta,T\le\exp(O(Q_N))\), take \(X=\lfloor N^{3/4}\rfloor\), or \(X=N^{3/4}\exp(O(Q_N))\) rounded to an integer. A deterministic \(\exp(O(Q_N))\) preliminary check returns a factor or certifies that the same simulator is within \(\eta\) total variation of the partial joint law. The simulated record includes rejection. Actual admission on the continuing branch is at least \(1/2-\eta\). The bounds hold asymptotically for fixed constants in the stated size conditions.

For the proof put \(p\le q\). Drop the incomplete final block of \(pT\) possible cutoffs at variation cost at most \(pT/X\). On the remaining law \(J=r+pTk\) with \(r\) uniform in one block and \(k\) uniform in \(0,\ldots,M-1\), where \(M=\lfloor X/(pT)\rfloor\). The count \(n_p\bmod T\) is fixed by \(r\) and uniform over \(r\). For each fixed \(r\), a value of \(n_q\bmod T\) tests one interval of length \(1/T\) for the circle rotation of step \(p/q\). If \(q\|jp/q\|>D\) for \(1\le j\le H\), the finite geometric sum and the Erdős–Turán inequality give total variation from independent uniform counts bounded by
\[
 pT/X+C T\left(H^{-1}+q(1+\log H)/(MD)\right)
\]
for an absolute \(C\). Each of the \(T\) circle intervals has discrepancy at most an absolute constant times the parenthesized expression. The bound holds conditional on \(r\) for the second count and can then be averaged. [Erdős–Turán inequality, Theorem 2.2 in the arXiv version](https://arxiv.org/pdf/1509.01752#page=3)

Choose \(H=\lceil C_1T/\eta\rceil\) and \(D=\lceil C_2 NT^2(1+\log H)/(X\eta)\rceil\) for sufficiently large fixed constants. Enumerate \(1\le j,k\le H\). Inspect only the integers \(s\) between \(2\sqrt{jkN}\) and \(\sqrt{4jkN+D^2}\). If \(|jp-kq|\le D\), these include \(jp+kq\) and \(s^2-4jkN\) is a square. Try both signs to recover a prime and verify divisibility. Integer square roots implement the bounds. There are \(O(1+D^2/\sqrt N)\) candidates per pair, so the whole check fits the quarter budget. When it continues and \(p>D\), a near relation to zero is impossible as well. The discrepancy estimate is then at most \(\eta\) for sufficiently large \(N\).

The algorithm need not know whether \(p\le D\). In that case divide the cutoffs into at most \(X/q+2\) intervals where \(n_q\) is constant. Complete periods of length \(pT\) within each interval give uniform \(n_p\bmod T\). Replacing the unfinished pieces by that same conditional distribution costs at most \(pT(1/q+2/X)\). With \(p\le D=N^{1/4}\exp(O(Q_N))\) this is \(o(\eta)\). The bit-flip bijection finishes the proof. Only the explicitly described public integer checks and random draws enter the cost.

## Depth needed for recovery

On balanced inputs \(p,q\asymp\sqrt N\), \(W\) has a prime divisor at least \(c\sqrt N\) with fixed \(c>0\). Given \(W\bmod T=w\), search \(W=w+Tz\) for \(0\le z<2X/T\). Multiplying by \(T^{-1}\bmod N\) makes the polynomial in \(z\) monic. Apply the linear unknown-divisor small-root bound on consecutive blocks of length a sufficiently small constant times \(N^{1/4}\), and check gcds. A divisor bound \(c\sqrt N\) gives this block scale by taking \(\beta=1/2+\log(c)/\log N\). The work is \(O((1+X/(TN^{1/4}))\operatorname{poly}(\log N))\) for the stated sizes of \(X\). [Monic interval search](translate-bank-incidence-and-search.md#three-paid-searches)

At the short cutoff this fits the quarter budget for \(T=N^{1/2}\exp(-O(Q_N))\) if the actual residue is supplied. The proved simulator covers \(T=\exp(O(Q_N))\). There is a simple test of extrapolating the uniform law. There are at most \(X/p+X/q+2\) possible witnesses below \(2X\), by counting odd multiples of the primes. The conditional law of \(W\bmod T\) is therefore at total variation distance at least
\[
 1-\min\{1,\,2(X/p+X/q+2)/T\}
\]
from a uniform odd residue. At the useful short-cutoff depth on balanced inputs this is at least \(1-N^{-1/4+o(1)}\). The two-register marginals remain exact at that depth. The missing operation is a correlated third register supported on the residues of actual multiples.

## Checks and a comparison with the fifth-width reading

The [implementation and finite checks](registered_dark_parity.py) compute the reference law directly by gcd for 142,662 prefix endpoints over 105 modulus and precision pairs. All satisfied the exact full-cycle admission formula and the variation bound. At \(N=15,X=15,B=64\), all 16,384 admitted full registrations gave the correct divisor-bearing address, and all three pair tables had the stated uniform laws. The public sampler needs no factors for these pair laws. The code also includes the short-cutoff resonance check with explicit size tests. As a positive control, it returned \(1{,}000{,}000{,}007\) from \(N=1{,}000{,}000{,}016{,}000{,}000{,}063\) at \(X=\lfloor N^{3/4}\rfloor,T=2,1/\eta=2\). This is a close-prime input caught by the square-discriminant check.

I also checked a direct way to compute the earlier width-\(N/5\) reading on some positive-Jacobi inputs. In \(A=(\mathbb Z/N)[z]/(1+z+z^2+z^3+z^4)\), use conjugation \(z\mapsto z^{-1}\) and take \(u=v/\bar v\) when \(\bar v\) is invertible. At a prime \(r\ne5\), the norm-one subgroup is a product of two cyclic groups of order \(r-1\) if \(r=1\bmod5\), a product of two of order \(r+1\) if \(r=-1\bmod5\), and cyclic of order \(r^2+1\) otherwise. This follows from the Frobenius permutation of the primitive fifth roots and the finite-field norm map. For a publicly factored smooth exponent \(M\), powering \(u\) by \(M\) and its prime-factor quotients can give an identity at exactly one prime divisor of \(N\). A gcd of the four coefficients of the difference from 1 with \(N\) returns that divisor. This uses classical cyclotomic factorization. [Bach and Shallit, *Factoring with Cyclotomic Polynomials*](https://www.ams.org/journals/mcom/1989-52-185/S0025-5718-1989-0947467-1/S0025-5718-1989-0947467-1.pdf)

For example, \(N=89951\), \(v=2+z\) gives the four coefficients of \(u\) as \((65420,24533,16355,32710)\). For \(E=2\cdot5^2\cdot13\cdot17\cdot29\cdot101\), \(u^{E/2}=77058\) with all nonconstant coefficients zero. The gcd of \(77057\) and \(89951\) is 307. These exponents can be obtained by stripping prime factors from \(\operatorname{lcm}(1,\ldots,128)\) using identity tests. A certified order above \(N\) in this ring already separates the two primes this way: the local order at the smaller prime is at most \(p^2+1<N\), so some prime-factor removal from the order kills only that local component. An all-input lower bound on the probability of acquiring such orders at quarter cost remains unproved.
