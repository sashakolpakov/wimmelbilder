# Simple nonsquare roots in finite prime pools

A simple nonsquare root of \(F\bmod\ell\) certifies that a root of the irreducible integral polynomial \(F\) is a nonsquare in its own field. On the native reciprocal family with a square at \(-1\), one can sample a single integer \(F\) conditional on any prescribed pattern of these certificates at a list of primes. The expected cost is polynomial in the degree and the written input even for patterns of exponentially small probability. For a typical field from the original law, the fraction of certifying primes in a much larger finite pool concentrates near \(1-e^{-1/4}\).

## The field law and its admissible lists

Use the native square radix \(m=s^2\), \(M=m+1\), padded input \(N\), and public evaluation \(F(m)=T=\kappa N\). The law is uniform on monic reciprocal \(F\) of degree \(2k\), with \(F\bmod2=h\) a fixed irreducible, \(\|F\|_\infty\le B\), and \(F(-1)\) an integer square. One may retain previously imposed ordinary local square identities at a list of distinct odd primes away from \(M\), of product \(P\) (use \(P=1\) for an empty list). The endpoint construction supplies a feasible \(F_0\) with height \(A\) and writes \(F=F_0+2X(X-m)(mX-1)E\), where \(E\) is reciprocal of formal degree \(2k-4\). [Endpoint source and local root law](exact-square-endpoints-in-a-reciprocal-coefficient-box.md).

Take \(k\ge4,\ m\ge100k,\ B\ge100k\max(A,m^2)\), and set
\[
 U=\left\lfloor\frac{B+A}{2(m-1)^2}\right\rfloor,\qquad
 V=\left\lfloor\frac{B-A}{2M^2}\right\rfloor .
\]
For the additional tests use distinct primes \(\ell\ge7\) away from \(2mMP\). Let \(Q\) be their product, \(R=PQ\), and require \(V\ge4096kR^2\). Each query bit is the existence of a simple linear root \(a\in\mathbb F_\ell^\times\) of \(F\) with \(a\) a nonsquare. Indeed if \(\alpha=\beta^2\) in \(\mathbb Q(\alpha)\), the minimal polynomial \(G\) of \(\beta\) satisfies \(F(X^2)=G(X)G(-X)\). For nonsquare \(a\), the irreducible \(X^2-a\) is invariant under \(X\mapsto-X\), so its multiplicity in that product is even. A simple root \(a\) gives multiplicity one. This certificate works even when other roots collide modulo \(\ell\). [Global square identity](coefficient-height-census-for-reciprocal-global-squares.md#2-a-square-root-has-only-k-free-coefficients).

## One prime and one prescribed bit

Write \(F(Y)=Y^k f(Y+Y^{-1})\) with \(f\) monic of degree \(k\). The positive integral endpoint root has the form \(Mt\) with \(t\) odd. At a new prime the unrestricted local pair is uniform on \((f,t_\ell)\) with
\[
    f(m+m^{-1})=T/m^k,\qquad f(-2)=(-1)^kM^2 t_\ell^2 .
\]
The sites are distinct because \(\ell\nmid M\). Choose \(t_\ell\) uniformly, then interpolate a uniform monic \(f\) at these two values. The number of completions is \(\ell^{k-2}\) for each \(t_\ell\).

The nonsquares \(a\ne\pm1\) form inverse pairs. They give
\[
           J_\ell=\frac{\ell-1-2\mathbf1_{\{\ell\equiv3\bmod4\}}}{4}
\]
distinct sites \(u=a+a^{-1}\). These avoid \(-2\) and \(m+m^{-1}\), since \(m\) is a square. At each such \(u\), a simple root of \(f\) gives two simple roots of \(F\), as \(1-a^{-2}\ne0\). A root at \(a=\pm1\) has even multiplicity by \(Y+Y^{-1}\mp2=(Y\mp1)^2/Y\). Thus the bit tests precisely for a simple zero at one or more of the \(J_\ell\) sites.

Condition on either pair of endpoint values. At any one site the probabilities of a zero and of a double-or-higher zero are \(1/\ell\) and \(1/\ell^2\), respectively. Two distinct sites both vanish with probability \(1/\ell^2\). These follow by interpolation modulo the corresponding coprime linear factors, allowing a squared factor for the derivative, with total prescribed degree at most four. Hence the local hit probability satisfies
\[
 \frac1{16}\ \le\
 J_\ell(1/\ell-1/\ell^2)-\binom{J_\ell}{2}/\ell^2
 \ \le\ p_\ell\ \le\ J_\ell/\ell\ \le\ 1/4 .                          \tag{1}
\]
The first inequality uses \(J_\ell/\ell\ge1/7\) for \(\ell\ge7\). Both requested bits therefore cost a constant expected number of local draws. To test a draw, form \(D=\gcd(F,Y^{(\ell-1)/2}+1)\) by binary modular powering. The polynomial \(D/\gcd(D,F')\) is the product of the certifying linear factors. It can be returned with the actual integer \(F\), or factored to give all the certifying roots.

More precisely, the ordinary zero indicators at any \(j\le k-2\) distinct sites have joint expectation \(\ell^{-j}\). The inclusion–exclusion bounds of orders \(k-3,k-2\) for the event of at least one zero are therefore the same as for \(J_\ell\) independent rate-\(1/\ell\) indicators. Their gap is at most \(\binom{J_\ell}{k-2}\ell^{-(k-2)}\le4^{-(k-2)}/(k-2)!\), with the binomial zero beyond \(J_\ell\). Removing repeated zeros costs at most \(J_\ell/\ell^2\). Since \(J_\ell=\ell/4+O(1)\), this gives, uniformly in the prescribed values,
\[
                 p_\ell=1-e^{-1/4}
                   +O\!\left(\ell^{-1}+4^{-(k-2)}/(k-2)!\right).          \tag{2}
\]

## Combining tests on one integer polynomial

At each old prime take the endpoint source's uniform eligible local polynomial/root pair. At each new prime, draw the preceding pair independently, retrying only that prime until its prescribed bit occurs. One may also leave any bit unrestricted. Invert the affine map on \(E\bmod\ell\) and combine coordinates by CRT. For each of the \(k-2\) noncentral free coefficients \(e_j\) draw a uniform lift in its progression in \([-U,-U+S-1]\), where \(S=R\lceil(2U+1)/R\rceil\). With \(\sigma=-(-1)^{k-2}\), the middle coefficient is now determined by
\[
  t^2=c+2\sigma e_{k-2},\qquad
  c=F_0(-1)/M^2-4\sum_{j<k-2}(-1)^je_j .
\]
Take a uniform slot among \(2+\lceil\sqrt U/R\rceil\) slots for the positive roots \(t\) in their required class modulo \(2R\) and with \(t^2\in[c-2U,c+2U]\). Reject empty slots and failures of the actual height bound, redrawing the entire proposal. Every admissible \(F\) determines one positive integral \(t\), every local pair and all integer ranks. Their proposal weights are equal. This samples the exact jointly conditioned field law. The extra work for the new sites is additive within each proposal. The endpoint source proves an absolute lower bound \(\gg k^{-1/4}\) for acceptance **at every fixed tuple of local pairs**. Its proof uses only the residue tuple and the displayed size guards, so it also applies to these new conditions. [Root ranks and uniform lower bound](exact-square-endpoints-in-a-reciprocal-coefficient-box.md#expected-number-of-proposals).

There is a matching \(O(k^{-1/4})\) upper bound, uniform in the tuple. To see it, write \(b=S/R\). Every noncentral coefficient has \(b\) equally likely progression ranks. Pair rank \(i\) in the lower half with \(i+\lfloor b/2\rfloor\), leaving at most one unpaired rank. A coordinate is paired with probability at least \(1/2\), independently across the \(k-2\) coordinates. Except with probability \(O(e^{-c_1k})\) for an absolute \(c_1>0\), at least \((k-2)/4\) are paired. Given the paired coordinates, their lower ranks, and the unpaired ranks, the random part of \(c\) is a translated fair binomial times the common spacing \(4R\lfloor b/2\rfloor\gg U\). Reversing the fair bits absorbs the alternating signs. Each interval of length \(U\) therefore has probability \(O(k^{-1/2})\), by the central binomial coefficient bound.

For \(c<-2U\) there are no slots. At \(c\in[jU,(j+1)U]\), \(j\ge3\), the interval of permissible real roots has length \(O(\sqrt{U/j})\). Dividing the number of sites in that interval by the slot budget gives \(O(j^{-1/2}+R/\sqrt U)\). The range \(-2U\le c<3U\) has probability \(O(k^{-1/2})\). Up to \(j=\lfloor\sqrt k\rfloor\) sum the \(j^{-1/2}\) term using the interval probability \(O(k^{-1/2})\), and above that cutoff use \(j^{-1/2}=O(k^{-1/4})\). The additive term \(R/\sqrt U=O(k^{-1/2})\) is paid once after averaging. This proves the upper bound even before the final height check.

In particular, under the original integer law, the probability of **any** event in the unrestricted new local pairs is between two absolute constant multiples of its probability under independent local sampling. To prove this, introduce the new primes with no bit restrictions in the integer algorithm. Conditional acceptance at every full tuple is \(\Theta(k^{-1/4})\), and dividing by its mean gives a likelihood ratio bounded in both directions. Thus even the all-miss pattern on \(r\) primes has physical probability at most \(C(15/16)^r\), whereas sampling conditional on that pattern takes polynomial expected work.

## Frequency for a held field in a larger prime pool

Let \(\mathcal L\subset[Y,2Y]\) be a fixed pool of eligible new primes, \(Y\ge7\). Let \(1\le r\le|\mathcal L|\) satisfy
\[
                         4096k\,[P(2Y)^r]^2\le V.                         \tag{3}
\]
The product of the entire pool can exceed the bound in (3). Draw one \(F\) from the original endpoint law with its old conditions. Write \(\gamma(F)\) for the fraction of \(\mathcal L\) giving a certificate on that same \(F\). With absolute constants and \(\eta=C_0(Y^{-1}+4^{-(k-2)}/(k-2)!)\),
\[
  \Pr_F\!\left\{|\gamma(F)-(1-e^{-1/4})|>\eta+2\epsilon\right\}
       \ \le\ C_1\exp(-c_2r\epsilon^2),\qquad r\epsilon^2\ge1 .          \tag{4}
\]
Indeed, introduce an independent uniform subset of \(r\) distinct pool primes. For each fixed subset, the average of its hit bits in the independent local model differs from its mean by more than \(\epsilon\) with probability at most \(2e^{-2r\epsilon^2}\), by Hoeffding's inequality. Its mean is within \(\eta\) of \(1-e^{-1/4}\) by (2). The likelihood bound transfers this tail to the original integer law uniformly over the subset. Conversely, conditional on \(F\), the subset fraction has mean \(\gamma(F)\) and variance at most \(1/(4r)\) by sampling without replacement. If the event on the left of (4) holds, the subset fraction lies outside the interval of radius \(\eta+\epsilon\) around \(1-e^{-1/4}\) with conditional probability at least \(3/4\), by Chebyshev. Averaging proves (4).

For example, let \(L=\lceil\log_2(2N)\rceil\), \(P=1\), \(B\ge m^6\) with the stated guards, \(k\asymp(L/\log L)^{1/4}\), and take all eligible primes in \([L^2,2L^2]\). There are \(\gg L^2/\log L\) such primes by the prime number theorem, even after excluding divisors of \(2mM\). At the native radix \(2k\log m=\log N+O(k)\) and \(V\gg m^4\). Thus (3) permits \(r=\lfloor c_3 L/(k\log L)\rfloor=\Theta(k^3)\) with a sufficiently small absolute \(c_3>0\). Each fixed positive tolerance in (4) has exceptional probability \(\exp(-\Omega(k^3))\) as \(N\) grows. For all other fields a fresh uniformly chosen pool prime supplies a certificate with probability bounded below by a positive constant when the tolerance is smaller than \(1-e^{-1/4}\). Such primes can be sampled by primality and gcd rejection, and the certificate is verified on the held \(F\) by the polynomial gcd above. [Prime number theorem](https://dlmf.nist.gov/27.12.E5).
