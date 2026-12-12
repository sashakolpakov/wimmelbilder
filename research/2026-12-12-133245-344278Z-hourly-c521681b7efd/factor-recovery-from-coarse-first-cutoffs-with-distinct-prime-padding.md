# Factor recovery from coarse first cutoffs with distinct prime padding

Alexander Kolpakov — Thanksgiving 2026

For an odd nonsquare integer \(m\), write
\[
 J(m)=\min_{de=m,\ 1\le d<e}(d+e)/2 .
\]
The minimum is an integer. In the range \(J(m)^2<2m\), this is also the first cutoff where the alternating quadratic mean differs from its diagonal value. The question here is how accurately one must locate this cutoff on a supplied modulus to recover a factor.

**Theorem.** Fix \(0<\delta\le1/2\) and \(0<\gamma\le1\). Suppose a procedure on an incoming odd nonsquare \(m\) returns a number within \(C m^{1/2-\delta}\) of \(J(m)\) whenever \(J(m)\le1.01\sqrt m\), except on a set of at most \(C X^{1-\gamma}\) such moduli in each dyadic interval \([X,2X)\). A success probability at least \(2/3\) per good input suffices. Given the procedure at a uniform resource cap, there is a randomized algorithm for complete integer factorization with verified output. All its calls have \(O_{\delta,\gamma}(\log n)\)-bit arguments when the original input is \(n\). A cap of
\[
 \exp\big(O((\log m)^{1/4}(\log\log m)^{3/4})\big)
\]
therefore preserves that same expected complexity in \(n\). For a procedure warranted only on squarefree inputs, the proof gives complete factorization on squarefree inputs. It permits two distinct prime multipliers and a completely factored squarefree cofactor of a supplied squarefree native input. An unknown squarefree decomposition of an arbitrary input is not assumed.

On this promised region \(\sqrt m\) itself approximates \(J(m)\) to \(0.01\sqrt m\). The theorem concerns a fixed power improvement in absolute error and a power saving in the number of exceptional **moduli**. It uses just one scalar from a good input. The procedure furnishing it remains an assumption.

## An input with a publicly certified positive reading

Remove small primes and handle primality and perfect powers first. In this proof it suffices to remove primes through \(10^5\) and through the last small prime used in the construction below. A successful gcd or division already gives a factor. For the remaining odd composite \(n\) put
\[
 t=\lfloor n/2\rfloor,\quad W=\lfloor99t^2/100\rfloor,\quad B=\lfloor t^2/200\rfloor.
\]
Every factor pair of an odd nonsquare multiple \(w\) of \(n\) in this box with half-sum at most \(t\) gives a proper divisor of \(n\) by gcd. In fact its larger operand is at most \(t+\sqrt{t^2-W}<n\), and a coprime operand would force the other operand to contain all of \(n\). Previously one could draw a uniform multiplier \(k\) and use the inverse-polylogarithmic density of suitable \(w=nk\). Here a known factored multiplier certifies existence on every generated input. [Prescribed-operand construction](https://github.com/sashakolpakov/wimmelbilder/blob/a81062ba0f3cd5f6c07e6bbf562166aebf170e77/research/2026-12-12-131939-408415Z-hourly-0a6eefb4c6d2/positive-quadratic-readings-with-a-prescribed-divisor-on-one-operand.md).

We use a fixed small certificate. The product \(D_0\) of the odd primes through 37 is \(3710369067405\). It has divisors at both endpoints of \([A_0,B_0]=[9867,376038215]\), and the ratio of consecutive divisors in this interval is at most \(26/25\). The following finite check generates all 2,048 divisors.

```python
divisors = [1]
for prime in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
    divisors += [prime * d for d in divisors]
cover = sorted(d for d in divisors if 9867 <= d <= 376038215)
assert (cover[0], cover[-1]) == (9867, 376038215)
assert all(25 * b <= 26 * a for a, b in zip(cover, cover[1:]))
```

If every real \(x\in[A_0,B']\) has some divisor of \(D\) between \(25x/26\) and \(x\), adjoining a new prime \(r\) with \(r A_0\le B'\) extends the covered interval to \([A_0,rB']\). The two old intervals, one multiplied by \(r\), overlap. Starting from \(D_0\), adjoin successive odd primes until \(D^3\ge n^2\), checking \(\gcd(D,n)\) by the individual primes. The first new prime is 41 and \(B_0/A_0>38000\). Bertrand's inequality for consecutive primes maintains the overlap inductively. At the end \(B'/D=B_0/D_0\), and the required last prime is \(O(\log n)\) by the usual Chebyshev bound for the product of the primes up to a limit. Thus \(n^{2/3}\le D\ll n^{2/3}\log n\) for large \(n\), and all the work is polynomial in \(\log n\). [Shoup, Sections 5.1 and 5.2](https://www.shoup.net/ntb/ntb-v2.pdf).

Draw a prime \(\ell\) in \([W/(nD),(W+B)/(nD)]\) by trying uniform integers and testing primality. The endpoints tend to infinity with fixed positive relative separation, so the ordinary prime number theorem gives polynomial expected bit work. For large \(n\) these primes exceed all primes in \(D\) and are below \(n\). Split on a gcd with \(n\). Otherwise set \(k=D\ell\) and \(w=nk\). The valuation at \(\ell\) guarantees that \(w\) is an odd nonsquare. All factors of \(k\) are known, and squarefreeness of \(n\) is preserved. The finitely many small input sizes can be handled directly. [Prime number theorem and certified primality](https://www.shoup.net/ntb/ntb-v2.pdf).

For the proof of positivity, write \(n=pq\) with \(p\le\sqrt n\) its least prime factor. Put \(x=p\sqrt{k/n}\). For large \(n\), \(x\ge0.49p>A_0\), while \(x\le\sqrt n\le B'\). Choose \(b\mid D\) with \(25/26\le b/x\le1\). The half-sum of the operands \(qb\) and \(pk/b\), divided by \(\sqrt w\), is at most
\[
 \frac12\left(\frac{25}{26}+\frac{26}{25}\right)<1.001<\frac{1}{\sqrt{0.995}}\le \frac{t}{\sqrt w}.
\]
This proof uses the hidden prime to establish the guarantee. Generation of \(w\) needs only \(n\) and the reported cofactor \(k\). Obtaining \(J(w)\) exactly now suffices. Put \(z=\sqrt{J(w)^2-w}\) and check the two integral operands \(J(w)\pm z\) and their gcds with \(n\).

## Amplifying the cutoff

First consider a single odd prime \(g>2t\) coprime to \(w\). Every eligible pair for \(g^2 w\) with half-sum at most \(gt\) has both operands smaller than \(g^2\). Exactly one copy of \(g\) must therefore appear on each side. The full witness-count function satisfies \(C_{g^2 w}(j')=C_w(\lfloor j'/g\rfloor)\) for \(j'\le gt\). In particular \(J(g^2w)=gJ(w)\). The square family can occupy a small exceptional set, which motivates the next construction.

Take distinct primes \(r<s\) coprime to \(w\), with \(r>2t\). The base minimizer supplies a pair at half-sum at most \(sJ(w)\). At any competing pair at or below that value both primes cannot occur on one operand, since \(rs>2st\). Removing one prime on each side yields another base factor pair. Hence
\[
 rJ(w)\le J(rsw)\le sJ(w).                                                \tag{1}
\]
This inequality also admits a more precise centered expression involving the base operand difference, but the one-sided estimate already suffices. The earlier two-prime constructions separate multipliers while searching for a factor pair. Here their small relative gap controls the recovery of a particular integer cutoff by rounding. [Earlier prime-pair construction](https://github.com/sashakolpakov/wimmelbilder/blob/c94c6965ebfab35dd07cd272d78aca1a7893d9dc/research/2026-12-12-124329-508916Z-hourly-2445103ac507/exceptional-moduli-for-the-first-quadratic-mean-square-deviation.md).

Set \(G\) to a power of two comparable to \(n^a\), where the constant \(a\) exceeds \(\max(3,2/\delta,4/\gamma)\). Let \(H=\lfloor G/(100(t+1))\rfloor\). Partition \([G,2G)\) into adjacent cells of \(H\) integer slots, padding the last cell with dummy slots. Draw a uniform cell and two independent uniform slots in it. Reject if either is dummy, if they coincide, or if either is not prime. Sort the two primes on acceptance. For large \(n\) they exceed \(w\), so they are coprime to it. Write \(P_G\) for the number of primes in \([G,2G)\), \(K=\lceil G/H\rceil\), and \(u_i\) for the prime count of each cell. Cauchy–Schwarz gives
\[
 \sum_i u_i(u_i-1)\ge P_G^2/K-P_G\gg GH/(\log G)^2
\]
by \(P_G\asymp G/\log G\) and \(H\gg\log G\). Thus the draw takes polynomial expected bit time and each unordered prime pair has the same probability, at most \(O((\log G)^2/(GH))\). No distribution theorem for primes in each short cell is needed.

The input \(m=rsw\) is in the accuracy promise because \(J(m)/\sqrt m\le\sqrt{s/r}\,t/\sqrt w<1.01\) for large \(n\). If \(y\) is a good reading, then
\[
 \left|\frac{y}{r}-J(w)\right|
 \le \frac{C(4G^2 w)^{1/2-\delta}}{G}+\frac{Ht}{G}<\frac14 .             \tag{2}
\]
The first term tends to zero by our choice of \(a\), and the second is below \(1/100\). Rounding and the exact discriminant/gcd check produce a proper factor.

For fixed \(w\), distinct unordered prime pairs give distinct moduli in \([wG^2,4wG^2)\). This interval intersects only a bounded number of dyadic blocks. The probability of landing on an exceptional modulus is therefore
\[
 O\left((wG^2)^{1-\gamma}\frac{(\log G)^2}{GH}\right)
 =O\left(w^{1-\gamma}(t+1)G^{-2\gamma}(\log G)^2\right)=o(1).           \tag{3}
\]
This is why the exponent in the exceptional-inventory promise is measured in moduli. It does not assert tolerance for the same exponent applied to a much larger space of modulus/cutoff pairs. Retry with fresh randomness after a failure of verification, stopping each query at the supplied uniform cap. Every prime or power exit and every successful split is verified. One can interleave a deterministic trial-division search from the start to handle finite exceptional sizes without knowing a numerical onset for the distribution estimates. Recursing on the factors costs a polynomial number of calls in expectation, which proves the theorem.

## Smaller improvements with a faster scalar procedure

For a procedure polynomial in its argument's bit length there is a second tradeoff. Let \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\). A bound on its per-input error of
\[
 \sqrt m\exp\left[-c\frac{(\log\log m)^4}{(\log\log\log m)^3}\right]   \tag{4}
\]
for fixed \(c>0\) suffices for the same expected quarter factoring target, with the same power saving in exceptional moduli. Choose \(G\) with \(\log G=\exp(A Q_n+O(1))\), for a sufficiently large constant \(A\). Writing and testing these primes and running the scalar procedure now takes \(\exp(O(Q_n))\) bit work. In (2), the scalar's divided error is at most \(O(\sqrt w)\) times the exponential in (4). Since \(Q_n^4=(\log n)(\log\log n)^3\) and \(\log Q_n\sim\frac14\log\log n\), taking \(A\) large makes this smaller than \(1/8\). The cell construction and (3) still apply. This variant charges the enlarged bit lengths explicitly. The theorem with a quarter-time scalar uses the previous constant-factor log inflation.

The outstanding operation is to approximate the first cutoff on a supplied modulus with the promised accuracy. Positivity on the planted inputs above is already certified before the read. Producing that label or drawing another factored positive instance does not compute the value in (2).

## Finite controls

The reference checker verified 2,425 exact square-dilation endpoints on 485 odd nonsquares, and 23,958 padded minima in the distinct-prime experiments. Both signs of a perturbation of one eighth of the smaller pad prime rounded to the original cutoff in every tested case. For \(w=15,r=11,s=59\), the earliest padded pair is \((59,165)\), which descends to \((1,15)\), even though \((3,5)\) is the earliest pair at the base. Here the multipliers still separate, but their ratio is too large for accurate rounding. Small multipliers also need the separation check, as \(J(45)=7\ne3J(5)=9\).

The independent pad check enumerated 1,530 divisors in the certified central interval. Its largest adjacent ratio is \(20387/19635<26/25\). Five full construction and first-cutoff fixtures included prime-power inputs. On \(n=490000022400000031\), the public construction used \(D=D_0\) and \(\ell=32693\). Direct enumeration with the known test factorization gave the base cutoff \(243800199269745416\). The discriminant/gcd recovery returned \(700000031\). This last calculation checks the receiver with a supplied reading. It does not evaluate that reading on an unlabelled modulus.
