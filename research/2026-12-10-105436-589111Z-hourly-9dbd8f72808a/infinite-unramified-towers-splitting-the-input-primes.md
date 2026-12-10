# Infinite unramified towers splitting every prime above the input

For every odd integer \(N>1\) that is not a perfect power, one can construct a totally real field \(F\) and an elementary abelian 2-extension \(E/F\) in deterministic polynomial time in the bit length of \(N\). The field \(E\) is contained in an infinite, everywhere-unramified pro-2 extension of \(F\) in which **every prime above \(2N\) splits completely at every finite stage**. The construction uses \([F:\mathbb Q]=O(\sqrt{\log(2N)})\). For a product of two distinct odd primes, degree 29 suffices, with \([E:F]=2^{14}\). The algorithm outputs a defining polynomial for \(F\), the radicands for \(E\), and a certificate of their independence. The assertion about the higher stages is an existence theorem.

## The explicit elementary extension

For odd \(h\ge5\) put \(b_i=2i-1\) for \(1\le i<h\), and \(Q(Y)=\prod_{i<h}(Y-b_i^2)\). The construction for the nonmonic pencil selects a positive \(k\equiv-1\bmod 16\) and presents \(F=\mathbb Q(y)\) by
\[
                 1+N(y+k)Q(y)=0.
\]
Its \(h\) roots are real, and the equation is irreducible for the stated inputs. The radicands are \((y-b_i^2)/(y-b_{i+1}^2)\) for even \(2\le i\le h-3\), together with \((y+k)/(y-1)\). They are totally positive units. They are local squares at the primes above \(2N\), and at all other finite places their square roots give unramified extensions. The source selects \(k\) by CRT, using a matrix of quadratic characters at simple roots modulo auxiliary primes to certify independence. Thus their square roots generate \(E/F\) of degree \(2^t\), \(t=(h-1)/2\). The bit work is polynomial in \(h+\log(2N)\), and the construction requires no factors of \(N\). [Elementary extension and its certificate](unramified-squareclasses-and-factor-tests-in-a-nonmonic-pencil.md#selecting-the-parameter-and-certifying-the-rank)

## Counting the primes that must split

Let \(T\) be the set of primes of \(F\) above \(2N\), and let \(g_p\) be the number above \(p\). For \(p^e\parallel N\), normalize \(v(p)=1\) at each place above \(p\). The defining equation forces \(v(y)<0\), since otherwise its left side reduces to 1. Then \(v(y+k)=v(y-b_i^2)=v(y)\), so \(v(y)=-e/h\). Each local ramification index is divisible by \(h/\gcd(h,e)\). Summing the local degrees gives \(g_p\le\gcd(h,e)\). Hence
\[
         |T|=g_2+\sum_{p\mid N}g_p\le h+\sum_{p\mid N}e_p
              \le h+\log N/\log 3.
\]
At 2 the monic local equation \((Y+k)Q(Y)+1/N\) reduces to \((Y+1)^h+1\) over \(\mathbb F_2\). It is separable since \(h\) is odd. Hensel factorization therefore gives \(g_2\) equal to the number of its distinct irreducible factors.

Let \(G\) be the Galois group of the maximal everywhere-unramified, \(T\)-split pro-2 extension of \(F\), with real places remaining real. The elementary layer gives generator rank \(d(G)\ge t\). The Shafarevich relation bound for \(S=\varnothing\) gives \(r(G)-d(G)\le h+|T|\), since \(F\) is totally real and contains \(\mu_2\). A nontrivial finite pro-2 group satisfies \(r(G)>d(G)^2/4\). Consequently \(G\) is infinite whenever
\[
                      t\ge 2+2\sqrt{h+|T|+1}.
\]
The group in the relation bound is defined by requiring complete splitting in each finite Galois subextension. Its infinite extension thus preserves this splitting above \(E\) as well. [Hajir and Maire, definition of the tower, Theorem 2.3 and Proposition 2.4](https://doi.org/10.4153/CJM-2017-032-9)

For a factor-free choice at all inputs let \(L\) be the bit length of \(N\) and take \(h=45+8\lceil\sqrt L\rceil\). Then \(|T|\le h+L\) and \((h-5)^2\ge16(2h+L+1)\), which proves the criterion. For a product of two distinct odd primes each odd marked prime is totally ramified. At \(h=29\), the order of 2 modulo 29 is 28, since \(2^{14}\equiv-1\) and \(2^4\not\equiv1\). Thus \((Y+1)^{29}+1\) has one linear and one degree-28 factor, so \(|T|=4\) and \(14\ge 2+2\sqrt{34}\). This is the first odd degree certified by this rank estimate for such semiprimes. For \(h\le25\) even \(t\ge2+2\sqrt{h+1}\) fails, and at \(h=27\) the linear dyadic factor and its nonconstant complement already give \(|T|\ge4\) and \(13<2+2\sqrt{32}\).
