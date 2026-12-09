# Divided finite fiber counts and torus orbits

The signed quaternary congruence count has a public slice whose divided count is linear in the complementary prime. Twisting the variable coefficient makes the signed count modulo four equivalent to access to the selected quadratic character. The natural torus actions locate the missing fixed-point tests, and an exact chart enumeration computes the residues with work linear in \(N\). This does not give a quarter-cost residue extractor.

Let \(N=sq\) be an odd squarefree semiprime. Keep a good two-column quadratic naming table with unit words \(u_b\), and a fixed tag \(\sigma_b=\chi_s(u_b)\) selecting the prime \(s\). The two prime-local sign vectors of a uniform word are independent and uniform. For a public unit \(d\) used to twist the word coefficients, and a supplied unit lag \(h\), use
\[
 Q_{b,d}(a,x,z,w)=2ax+z^2-du_bw^2=h\bmod N.
\]
This is the finite congruence underlying the four-arm source. [The coherent four-arm construction](coherent-four-arm-lift-readings.md)

## A linear signed slice and a character bit

At a prime \(l\), the binary count at a nonzero \(h\) is
\[
 \#\{z^2-du_bw^2=h\}=l-\chi_l(du_b).
\]
For a square coefficient, this follows by factoring into two linear coordinates. For a nonsquare it is the size of the kernel of the finite-field norm. With \(a\ne0\bmod l\), the quaternary equation uniquely determines \(x\) given \(z,w\). With \(a=0\bmod l\), the binary equation applies and \(x\) is arbitrary. The local full quaternary count is \(l^3-l\chi_l(du_b)\).

For fixed public \(a\), average the count over the four words with their signs. At \(q\) the unsigned mean is \(q^2\) whether or not \(q\mid a\). At \(s\) the signed mean is zero if \(s\nmid a\), and is \(-s\chi_s(d)\) otherwise. Thus the signed slice count is exactly
\[
 -Nq\,\chi_s(d)\,\mathbf1_{\{s\mid a\}}.
\]
In particular \(a=0\) is a public slice. Dropping its free \(x\) variable gives the signed binary count
\[
 D(d)=\tfrac14\sum_b\sigma_b\#\{(z,w)\bmod N:z^2-du_bw^2=h\}
      =-q\,\chi_s(d).
\]
Summing the quaternary slices gives
\[
 M(d)=\tfrac14\sum_b\sigma_b\#\{Q_{b,d}=h\bmod N\}
      =-Nq^2\,\chi_s(d).
\]
In particular \(D(1)\bmod B\) directly determines \(q\bmod B\). If an implementation works with unsigned counts, reduction modulo \(4B\) before signed addition suffices. The divisible residue is then divided by four over the integers. There is no assumption that four is invertible modulo \(B\).

The untwisted \(M(1)\bmod8=-N\bmod8\) is public. Its first potentially informative dyadic residue is modulo 16, which specifies \(\chi_q(2)\) since \(q^2\equiv1\) for \(q\equiv\pm1\bmod8\) and \(q^2\equiv9\) for \(q\equiv\pm3\bmod8\). A public square multiple of a known table word already has its local quadratic signs available from that word and the Jacobi symbol.

For the twisted family there is information at a smaller modulus:
\[
                         M(d)\equiv -N\chi_s(d)\pmod4 .
\]
Thus a divided-count extractor modulo four would evaluate the fixed local character at every public unit \(d\). Given the good table and its tag, this extractor is equivalent as an oracle to deciding quadratic residuosity for Jacobi \(+1\) units modulo \(N\). In one direction, on such a unit, \(\chi_s(d)=1\) precisely when both local signs are positive. In the other direction choose a known table word \(v\) of Jacobi \(-1\). Apply the residuosity test directly to Jacobi \(+1\) inputs and to \(dv\) for Jacobi \(-1\) inputs, recovering \(\chi_s(d)\) using the known sign \(\sigma_v\). This is a reduction between these acquisition tasks and gives no lower bound on either.

Direct cofactor CRT requires a fixed conductor. Given \(D(1)\bmod B\) with \(\gcd(B,N)=1\), set \(q_0=-D(1)\bmod B\). Then \(q_0+Nq_0^{-1}\equiv s+q\pmod B\) uniquely, whichever prime the tag selected. Factor-sum CRT therefore combines these residues even if the orientation changes between auxiliary moduli, with one branch per modulus. The count identities do not supply a growing-modulus residue source. [Receivers for supplied modular count residues](modular-unit-quadric-count-receivers.md)

## Torsion data and the first orbit parity

It suffices to consider \(h=1\) for the binary count. For a unit coefficient \(d'\), let \(T_{d'}\) denote the norm-one group in \((\mathbb Z/N)[\tau]/(\tau^2-d')\). Its two local factors are cyclic of orders \(l-\chi_l(d')\), so
\[
 |T_{d'}|=(s-\chi_s(d'))(q-\chi_q(d')).
\]
Multiplication by \(-1\) is a free involution, and conjugation is inversion. The two commuting operations generate the familiar four-element action. The equation \(g^2=1\) has four points over the full ring, by the two local solutions \(\pm1\). The other fixed-point equation \(g^2=-1\) is equivalent to a purely imaginary element \(g=w\tau\) with \(-d'w^2=1\). Indeed \(g^{-1}=\bar g=-g\) forces zero scalar part. Thus this fixed-point test requires quadratic residuosity of \(-d'\) and cannot be priced as an available modular root.

More precisely, writing \(l-\chi_l(d')=2v_l\), one has \(v_l\) odd exactly when \(\chi_l(-d')=-1\). Hence
\[
 |T_{d'}|/4\bmod 2
   =\mathbf1_{\{\chi_s(-d')=\chi_q(-d')=-1\}}.
\]
For Jacobi \(+1\) at \(-d'\), this parity is the complement of its quadratic residuosity. The formulas identify that missing bit in the divided orbit count. They do not determine the parity by counting just the publicly obvious roots of one.

The companion's complement-pair check makes the cancellation explicit. For \(P_b=|T_{du_b}|/4\bmod2\), represented by a bit, let \(\lambda\) flip both local word signs. Then the ordinary integer sum is
\[
 P_b+P_{b+\lambda}
   =\mathbf1_{\{(\frac{-du_b}{N})=+1\}}.
\]
The two summands correspond to both local signs of \(-du_b\) being negative or both being positive. Their sum is public, while choosing the summand when it is one asks the same residuosity question. Over all four words exactly one \(P_b\) is one, and its selected tag is \(-\chi_s(-d)\). Therefore
\[
                   \sum_bP_b=1,\qquad
                   \sum_b\sigma_bP_b=-\chi_s(-d).
\]
The signed formula would recover a character from supplied individual parities; the public complement sums do not supply them.

Even granting exact cardinalities of every \(2^j\)-torsion subgroup in every word gives only data of the form
\[
 |T_{u_b}[2^j]|=
 2^{\min(j,v_2(s-\chi_s(u_b)))+\min(j,v_2(q-\chi_q(u_b)))}.
\]
These depend on the valuations of \(l-1,l+1\), without their odd quotient digits. For example, ordered prime residue pairs \((5,5)\) and \((29,13)\) modulo 32 both give \(N=25\bmod32\) and have \(v_2(l-1)=2,v_2(l+1)=1\) at both primes. They give \(q^2=25\) and \(9\bmod32\), respectively. Balanced prime examples are \((101,197)\) and \((61,109)\). For matching local word signs all the displayed torsion data agree, while \(M(1)\bmod32\) differs. This example concerns the torsion and low-residue data as a restricted input, not algorithms that use the full integer \(N\) in other ways.

## Paid exact binary counting

Here is a finite count implementation that does not assume modular root extraction. Work with \(h=1\) and trial-divide through five, so both primes are at least seven. In the norm-one group for coefficient \(d'\), the affine chart
\[
 g(t)=\frac{1+d't^2+2t\tau}{1-d't^2}
\]
is defined when its denominator is a unit. Its image consists of points whose scalar part plus one is a unit, and \(t=w/(z+1)\) is the inverse. Take centers \(1,-1,g(t_0)\), choosing \(t_0\in\{1,\ldots,5\}\) with unit denominator. There are at most two exclusions at each prime, so at least one choice works. The centers are distinct at both primes, since the third one has nonzero imaginary coordinate. Use the three translates of the chart by those centers. At any prime, a target is omitted only by a center that is its negative at that prime. Thus every full-ring target is covered, with multiplicity \(c\in\{1,2,3\}\) determined by three gcd tests.

Enumerate all \(N\) possible parameters at each center, rejecting a nonunit denominator and adding \(6/c\) for each resulting point. A point contributes exactly six in total. Summing modulo \(6B\) and dividing the final divisible residue by six gives \(|T_{d'}|\bmod B\). Taking modulus \(24B\) before the chart sum per word also permits the subsequent signed division by four. Each parameter visit has cost polynomial in the binary lengths of \(N\) and \(B\). Failed denominators are charged, and the reference law treats their gcds only as tests. A proper gcd can instead be returned as a factor. This costs \(O(N\operatorname{poly}(\log N+\log B))\) bit work. Reducing the output precision does not reduce the number of visits in this construction.
