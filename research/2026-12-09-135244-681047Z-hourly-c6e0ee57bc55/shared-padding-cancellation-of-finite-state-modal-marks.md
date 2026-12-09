# Shared padding cancels from finite-state modal marks

Let \(b>1\) be odd. For any odd modulus \(N\), define
\[
 H_N(w)=\sum_{D=p^e\parallel N}(N/D)^2 r_D^{(N)}(w),\qquad
 r_D^{(N)}(w)=\text{least signed residue of }2(N/D)^{-2}w\pmod D .
\]
The sum runs over the whole prime powers of \(N\). With \(w\) the canonical low representative, \(H_N(w)=2w+N x_N(w)\) defines an integer \(x_N(w)\). At a unit low the modal lift \(U_*=w+NJ_*\) satisfies \(2U_*\equiv H_N(w)\bmod N^2\), and \(2J_*\equiv x_N(w)\bmod N\). For a small modulus \(t\), the finite-state **mark** is exactly \(Z_N(w)=[H_N(w)]_t\), where brackets denote the least nonnegative residue. [Modal congruences and the doubled-low factor readout](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

Each individual mark in the experiment below is exactly uniform on \(t\) states and admits an exact factor-free draw of polynomial bit cost. The joint law of two marks with a shared hidden coordinate determines a core residue exactly. A polynomial-size family of such joint laws yields all-input factorization with polynomial expected overhead at padded moduli of bit length \(O(\log b)\). The shared-padding construction arose in joint discussion with ROOT.

## Two marks with a shared coordinate

Take an odd \(t\ge3\) coprime to \(b\) and an odd prime \(P\equiv1\pmod{2t}\) coprime to \(b\). Put \(N=bP\). At a written unit \(u\bmod b\), choose a hidden uniform unit \(\rho\bmod P\). The two lows satisfy
\[
   w_\pm\equiv\pm P^2u\pmod b,\qquad w_\pm\equiv\rho\pmod P .
\]
The experiment returns only \((Z_N(w_+),Z_N(w_-))\). Neither the hidden coordinate nor the full lows are observations. For every whole prime power \(D\parallel b\), multiplication by \(P^2\) in the core coordinate cancels the \(P^{-2}\) in the local inverse. The signed representatives at the negative address are the negatives of those at the positive address. Thus, as ordinary integers,
\[
    H_N(w_\pm)=\pm P^2H_b(u)+b^2s,\qquad
    s=\text{least signed residue of }2b^{-2}\rho\pmod P.                \tag{1}
\]
The variable \(s\) is uniform on the two intervals \(\pm\{1,\ldots,(P-1)/2\}\). Each interval consists of whole blocks of \(t\) consecutive integers. Multiplication by \(b^2\) permutes residues modulo \(t\), so either mark alone is exactly uniform independently of the written core low. For these signed unit intervals exact uniformity requires \(t\mid(P-1)/2\), since the zero count is \(2\lfloor(P-1)/(2t)\rfloor\) and must equal \((P-1)/t\). This endpoint condition also applies when \(t\) is even.

Subtract the two returned marks. The result is \(2P^2H_b(u)\bmod t\). Since \(2P^2\) and \(b\) are units modulo \(t\), the difference yields \(x_b(u)=(H_b(u)-2u)/b\bmod t\). Conversely given that residue, compute \(H_b(u)\bmod t\), draw a single uniform state, and use the known difference to obtain an exact joint draw. Independent draws from the two uniform marginal laws would have a uniform difference. Revealing a hidden low would give a different interface, since it also identifies \(s\).

## A small menu determines the signed core integer

Set \(L=\lceil\log_2(2b)\rceil\), \(K=16L\). Preprocess primes, perfect powers, and prime bases through \(200L\). Thereafter each prime \(\ell\le K\) is coprime to the current core \(b\). For every prime \(5\le\ell\le K\), take its largest power \(t\le K\). Find the first prime \(P\equiv1\bmod 2t\) by scanning the progression and testing primality. Heath-Brown's unconditional Theorem 6 gives \(P\ll(2t)^{5.5}\), so even trial division on every candidate costs polynomially many bit operations in \(L\). If \(P\mid b\), it is already a proper factor of the remaining composite. Otherwise (1) applies. In particular \(\log(bP)=\log b+O(\log(2L))\). [D. R. Heath-Brown, Theorem 6 on the least prime in an arithmetic progression](https://ora.ox.ac.uk/objects/uuid%3Ab63b8b4f-ad21-4de4-a86b-c82fdfc87997/files/m23439806c997d19e6ad333ac00b75a12)

The menu is pairwise coprime. Its product is at least \(2^K/((K+1)K^2)>b\), since the full least common multiple through \(K\) is divisible by every \(\binom Kj\), and omission of the largest two- and three-powers costs a factor at most \(K^2\). After the small-prime pretest, \(|x_b(u)|/b\le\tfrac12\sum_{D=p^e\parallel b}D^{-1}+2/b<1/16\). One shared pair per retained denominator therefore gives the **signed** integer \(x_b(u)\) by centered CRT. This uses \(O(L)\) pair calls and polynomial bit work at one core low. [Short-integer bound and CRT size](reciprocal-multiplier-comparisons-at-small-denominators.md)

Draw a uniform residue \(u\bmod b\), return a proper gcd immediately, and restart at zero. For a unit, recover the integers at \(u,u'=[2u]_b\). Form \(J=2^{-1}x_b(u)\bmod b\), and similarly \(J'\). Test the gcd with \(b\) of \((u'-2u)/b+J'-2J\). At each whole prime power \(D\parallel b\), this expression is a unit multiple of the signed doubling carry \((r_D^{(b)}(u')-2r_D^{(b)}(u))/D\) modulo \(D\). That carry takes the values \(0,\pm1\). On unrestricted uniform lows, the zero-carry probabilities lie in \([1/3,2/3]\) and are independent between prime bases. Thus on a core with at least two distinct primes the probability of a verified split or earlier nonunit exit is at least \(4/9\) per run. Independent restarts and recursion on verified factors give the claimed reduction. Both written core addresses are uniformly distributed on units on a unit run. A uniform polynomial or quarter-scale expected supplier cost at the queried moduli and these written core addresses therefore preserves that scale in \(b\).

## An explicit padding integer without a prime search

Suppose the interface also accepts a supplied padding integer \(W\) of arbitrary factorization, with one uniform hidden unit modulo \(W\) shared by both marks. For each \(t=\ell^e\) above write \(s=t/\ell\) and take
\[
                     W_t=(2^t+1)/(2^s+1).
\]
This odd integer exceeds one and has \(O(t)\) bits. Every prime \(p\mid W_t\) has multiplicative order \(2t\) for the element \(2\bmod p\). Indeed \(2^t\equiv-1\bmod p\), so the order is \(2\ell^j\) for \(0\le j\le e\). If \(j<e\), then \(2^s\equiv-1\bmod p\). The alternating \(\ell\)-term quotient evaluated at \(2^s=-1\) is \(\ell\bmod p\). This would give \(p=\ell\), whereas \(2^{\ell^e}+1\equiv3\bmod\ell\) and \(\ell\ge5\). Hence \(p\equiv1\bmod 2t\), and the integers \(W_t\) are pairwise coprime for distinct menu members. Compute \(\gcd(W_t,b)\). A proper gcd already splits \(b\), and \(b\mid W_t\) occurs for at most one denominator. Omit that denominator if needed. The product of the remaining moduli is still at least \(2^K/((K+1)K^3)>b\).

At a retained \(t\) set \(N=bW_t\) and use core coordinates \(\pm W_t^2u\bmod b\). All pad terms in \(H_N(w_\pm)\) are identical between the two lows, so their difference is \(2W_t^2H_b(u)\). For exact marginal uniformity, at each \(p^a\parallel W_t\) the local signed residue is uniform on the units in the centered interval modulo \(p^a\). The two intervals \(\pm\{1,\ldots,(p^a-1)/2\}\) consist of complete \(t\)-blocks. The excluded multiples of \(p\) are \(p\) times two intervals of length \((p^{a-1}-1)/2\), also complete blocks as \(p\equiv1\bmod 2t\). Each residue modulo \(t\) therefore has the same remaining multiplicity. The scalar multiplier \((N/p^a)^2\) is a unit modulo \(t\), and the pad coordinates are independent by CRT. Thus their sum is uniform. This proof uses the factors only to establish the law. Constructing \(W_t\), the gcd pretests, and decoding from the two returned marks use polynomial bit work with \(\log(bW_t)=O(\log b)\).

At these preprocessed cores the mark is also a function of the modal lift alone. Indeed \(2|H_N|/N^2\le\sum_{D=p^e\parallel N}1/D\). The core contributes at most \(1/200\). A prime pad contributes \(1/P\), and a pad \(W_t\) contributes at most \(\log_2(W_t)/(2t+1)<(t+1)/(2t+1)\). In either case \(H_N\) is exactly the least signed representative of \(2U_*\bmod N^2\). Reducing that signed integer modulo \(t\) gives the mark.

## A binary reference mark

For \(t=2\) and \(5\nmid b\), use the prime pad \(P=5\). Here use core lows \(P^2u,P^2\bmod b\) with the same hidden unit modulo five. The corresponding binary marks are individually fair. Their difference gives \(H_b(u)-H_b(1)\bmod2\) since \(P^2\) is odd. Encoding this bit as a sign gives \(f_b(u)f_b(1)\), with \(f_b(u)=(-1)^{x_b(u)}=(-1)^{H_b(u)}\). The unknown global sign preserves all Fourier magnitudes. Proper nonunit addresses already split the core, and both choices of sign at the zero address can be tried. Thus the written-address modal-parity receiver applies with \(2^{O(\omega(b))}\operatorname{poly}(\log b)\) expected overhead. This case uses a fixed core reference. The odd-denominator construction instead uses opposite core lows and recovers a signed integer with polynomial overhead for every number of prime bases. [Fourier search from modal parity](parity-of-a-modal-lift-from-coarse-conic-projections.md)
