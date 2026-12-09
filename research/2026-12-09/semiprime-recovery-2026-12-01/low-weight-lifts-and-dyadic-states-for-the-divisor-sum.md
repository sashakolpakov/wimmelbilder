# Low-weight lifts and dyadic states for the divisor sum

A residue of \(\sigma_1(N)=\sum_{d\mid N}d\) modulo a growing prime power is an explicit combination of classical Eisenstein coefficients at weights linear in the precision exponent for fixed characteristic. This improves the weight required by a single classical monomial substitution. For a different proposal, complete finite prefixes of the divisor-sum sequence already require numerical dimension in an explicit binary Cartier state space at one bit of precision. The isolated bit in that state bound is available by a square test. [Fixed coefficient receiver](weighted-divisor-coefficients-and-singleton-primes.md)

## A prime-power lift with a linear weight bound

Let \(\ell\) be a prime and \(k\ge1\). Write \(N=\ell^e M\) with \(\ell\nmid M\), by repeated public division. If \(\ell\) is odd take \(h=\ell-1\) and \(J=k\). If \(\ell=2\) take \(h=2\) and \(J=\lceil k/3\rceil\). Every divisor \(d\mid M\) is an \(\ell\)-unit. For odd \(\ell\), Fermat gives \(\ell\mid d^h-1\). For \(\ell=2\), the two consecutive even integers \(d-1,d+1\) have product divisible by eight. In both cases \((d^h-1)^J\equiv0\pmod{\ell^k}\). Expanding this binomial and multiplying by \(d\) gives
\[
  \sigma_1(N)\equiv (1+\ell+\cdots+\ell^e)
       \sum_{j=1}^{J}(-1)^{j+1}\binom Jj\,\sigma_{1+hj}(M)
                         \pmod{\ell^k}.                 \tag{1}
\]
This also handles \(M=1\). The classical modular weights are the even integers \(w_j=2+hj\ge4\). For fixed odd \(\ell\) their maximum is \(2+(\ell-1)k\). In characteristic two it is \(2+2\lceil k/3\rceil\). The binomial factors have at most \(J+1\) bits. Given the \(J\) coefficient residues, computing the right side costs bit work polynomial in \(\ell,k,\log N\), with \(\ell\) charged numerically if it varies. In particular one may fix \(\ell\) and use \(k=O(\log N)\) with \(\ell^k>N^2\) to recover \(\sigma_1(N)\) exactly.

For comparison within the single-weight construction, a universal congruence \(\sigma_s(M)\equiv\sigma_1(M)\pmod{\ell^k}\) for all \(\ell\)-free \(M\) forces \(u^{s-1}=1\) for every unit \(u\bmod\ell^k\), by taking \(M\) prime in each reduced residue class. Conversely that condition gives the congruence term by term. The least possible positive difference \(s-1\) is therefore the unit group exponent. This is \((\ell-1)\ell^{k-1}\) for odd \(\ell\), and \(2^{k-2}\) for \(\ell=2\) and \(k\ge3\). Formula (1) avoids this numerical exponent by mixing weights. [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1)

Here is the precision invoice in the usual Eisenstein normalization. Write
\[
   E_w(q)=1+\frac{A_w}{B_w^{\rm den}}\sum_{m\ge1}\sigma_{w-1}(m)q^m,
   \qquad \frac{A_w}{B_w^{\rm den}}=-\frac{2w}{B_w},
\]
where \(B_w\) is the Bernoulli number and the fraction is reduced with positive denominator. For \(a=v_\ell(A_w)\), an integer coefficient of \(B_w^{\rm den}E_w\) supplied modulo \(\ell^{k+a}\) determines the required residue by division by \(\ell^a\) and multiplication by the inverse of \(A_w/\ell^a\) modulo \(\ell^k\). The Bernoulli recurrence computes these rationals in polynomial bit work in \(w\), since \((m+1)!B_m\) is integral by induction and the recurrence bounds \(\log(2+|B_m|)=O(m^2)\). In particular \(a\log\ell=O(w^2)\), and the exact integer coefficient at \(M\) has \(O(w^2+w\log(M+1))\) bits. The input of a level-one form through an initial segment of \(O(w)\) coefficients is also paid by direct divisor sums on this small range. [Eisenstein normalization](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=16)

This representation and its initial segment leave the isolated coefficients at \(M\) to be supplied. The modular coefficient theorem of Bruin still requires that target index in factored form, even with the form coefficients already given. Equation (1) supplies a precision and weight reduction with no such factorization assumption in its arithmetic, but it does not supply the isolated coefficient oracle. [Bruin, Theorem 1.1 and Remark 1.3](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=2)

## A finite-prefix rank bound at one dyadic bit

On odd \(m\), \(\sigma_1(m)\bmod2\) is the indicator of a square. Indeed \(\sigma_1(p^e)\equiv e+1\pmod2\) at every odd prime. To construct a large binary cut at indices at most \(X\), take \(B\) to be the largest power of two with \(16B^2\le X\), and take \(X\) large enough that \(B\ge8\). There are exactly \(B/8\) odd square residues modulo \(B\). The kernel of squaring on the \(B/2\) units has size four, since \(u^2\equiv1\bmod B\) for odd \(u\) holds exactly at \(u\equiv\pm1\bmod B/2\).

For each of these residues choose a corresponding odd square root \(x\bmod B\), then its representative with \(x\equiv0\bmod3\) in \([B,4B)\). This is possible by CRT and the interval length \(3B\). Write \(x^2=Bn_x+r_x\) with \(0\le r_x<B\). Its block \([Bn_x,Bn_x+B-1]\) contains no other square, since the two adjacent square gaps exceed \(B\). Every block stays below \(16B^2\) and the rows \(n_x\) are distinct. Keep one residue class of \(r_x\bmod9\) containing at least \(B/72\) columns, and label the retained words \(r_1,\ldots,r_m\) and their rows \(n_1,\ldots,n_m\). All \(Bn_i+r_j\) are odd multiples of nine greater than nine, because \(Bn_i+r_i\equiv0\bmod9\) and \(r_i\equiv r_j\bmod9\). The matrix of residues is
\[
            \bigl(\sigma_1(Bn_i+r_j)\bmod2\bigr)_{1\le i,j\le m}=I_m,
            \qquad m\ge B/72=\Omega(\sqrt X).             \tag{2}
\]

If an explicit linear binary digit representation of the sequence has state vectors \(v_{r_j}\) after the low digits and linear readouts \(\lambda_{n_i}\) for the high part, then (2) forces state dimension at least \(m\). The same proof applies to a representation constructed anew for each \(X\), with correctness required only on odd composite inputs up to \(X\). Its witness uses multiples of nine and therefore gives no promise-domain bound when these inputs are excluded.

For a rational diagonal \(U/V\) over \(\mathbb F_2\) with \(V(0)=1\), let \(H_i=\max(0,\deg_{z_i}U,\deg_{z_i}V)\). A common-digit Cartier section sends \(P/V\) to \(\Lambda_b(PV)/V\) by Frobenius. The numerator degrees remain within \(H_i\), so the natural linear state box has dimension \(\prod_i(H_i+1)\). Reading the residual high digits is a coefficient functional of the updated state. Thus any such box producing the residues in (2) needs dimension \(\Omega(\sqrt X)\). Reducing a growing dyadic-precision diagonal to its first bit gives the same bound when it represents \(\sigma_1\) directly. [Binary Cartier calculation](quadratic-address-masks-and-binary-state-size.md#a-degree-volume-bound-for-rational-diagonals)

There is also a constant guard-precision version for the unnormalized \(E_2\) or four-square theta series. At the odd indices in (2), their coefficients modulo sixteen give the matrix \(8I_m\), since the coefficients are respectively \(-24\sigma_1(n)\) and \(8\sigma_1(n)\). A linear cut of dimension \(D\) over \(\mathbb Z/16\mathbb Z\) has image inside the image of a map from \((\mathbb Z/16\mathbb Z)^D\). Such an image has at most \(2^D\) points killed by two, by the cyclic-factor decomposition of a finite abelian group with at most \(D\) generators. The column subgroup of \(8I_m\) has \(2^m\) such points, so \(D\ge m\).

For a raw rational diagonal modulo sixteen with \(V(0)\) odd, write \(G=V^8\) and start at numerator \(UV^7\). Lifting the modulo-two identity \(V(\mathbf z)^2\equiv V(\mathbf z^2)\) by three successive squarings gives \(G(\mathbf z)^2\equiv G(\mathbf z^2)\pmod{16}\). The section again sends \(P/G\) to \(\Lambda_b(PG)/G\), now with numerator degrees at most \(8H_i\). Thus \(\prod_i(8H_i+1)\ge m\). Since \(8H+1\le(H+1)^4\) for integral \(H\ge0\), the original degree volume \(\prod_i(H_i+1)\) is at least \(\Omega(X^{1/8})\). Any higher working precision for these raw series can first be reduced modulo sixteen. [Prime-power rational-diagonal sections](https://arxiv.org/pdf/1310.8635#page=7)

These bounds concern explicit linear states reproducing finite prefixes, including the full numerator degree box. Evaluating the isolated odd-index parity by integer square root takes polynomial bit time in the written index. The rank does not bound implicit or nonlinear state descriptions, or an algorithm that constructs its data for only one requested coefficient. A quarter-cost source for the isolated informative residues in (1) remains unresolved.
