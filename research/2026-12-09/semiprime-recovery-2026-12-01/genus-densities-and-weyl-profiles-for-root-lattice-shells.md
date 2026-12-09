# Genus densities and Weyl profiles for root-lattice shells

For \(A_{\ell-1}\), the weighted genus average agrees with the individual theta coefficient modulo \(\ell^2\) at every positive index for each prime \(\ell\ge5\). Its local-density product still contains the divisor sum needed for recovery. A separate construction exhibits composite shells with many Weyl multiplicity profiles contributing at the relevant precision. [Eta and root-lattice coefficient recovery](eta-logarithms-and-root-lattice-coefficient-recovery.md)

## Local densities of the genus

Put \(k=(\ell-1)/2\), \(Q(x)=x^{\mathsf T}(I+J)x/2\) on \(\mathbb Z^{2k}\), \(\chi(a)=(a/\ell)\), and \(\epsilon=\chi(-2)\). Let \(R_\ell(N)\) be the individual norm count and \(G_\ell(N)\) the genus average, with class weights proportional to \(1/|\operatorname{Aut}|\). For \(m=N/\ell^v\) and \(v=v_\ell(N)\), the exact formula is
\[
 G_\ell(N)=
 -\frac{2k}{B_{k,\chi}}
  \bigl(\epsilon\ell^{(v+1)(k-1)}+\chi(m)\bigr)
       \sum_{d\mid m}\chi(d)(m/d)^{k-1},                         \tag{1}
\]
where \(B_{k,\chi}=\ell^{k-1}\sum_{a=1}^{\ell-1}\chi(a)B_k(a/\ell)\).

Use local densities \(\alpha_p(N)=\lim_{b\to\infty}p^{-b(2k-1)}\#\{x\bmod p^b:Q(x)=N\bmod p^b\}\). Siegel's representation formula gives \(G_\ell(N)=\alpha_\infty(N)\prod_p\alpha_p(N)\), with \(\alpha_\infty(N)=(2\pi)^kN^{k-1}/((k-1)!\sqrt\ell)\) by differentiating the ellipsoid volume. The lattice is positive definite of rank \(2k\ge4\), has Gram determinant \(\ell\), and all representations enter the densities, including imprimitive ones. [Siegel's representation formula](https://doi.org/10.2307/1968644) · [Scalar density normalization, Theorem 8](https://eprint.iacr.org/2024/1468.pdf#page=24)

For \(p\ne\ell\), the Gram matrix is unimodular. There are \(p^{2k-1}-\chi(p)p^{k-1}\) solutions modulo \(p\) at nonzero norm and \(p^{2k-1}+(p-1)\chi(p)p^{k-1}\) at norm zero. For odd \(p\) these counts follow by additive character orthogonality and diagonal quadratic Gauss sums. The even-rank sign is \(((-1)^k\ell/p)=\chi(p)\) by reciprocity. At \(p=2\), the norm at a vector of Hamming weight \(t\) is \(t(t+1)/2\bmod2\). The signed count is \(\Re(1+i)^{2k}-\Im(1+i)^{2k}=2^k\chi(2)\), giving the same formulas.

Every nonzero vector modulo \(p\) has nonzero gradient \((I+J)x\), so its Hensel lifts give the same normalized density at higher precisions. Subtract the zero vector in the primitive zero-norm class. For \(p^e\Vert N\) and \(e\ge2\), imprimitive lifts contribute \(p^{2-2k}\alpha_p(N/p^2)\) by scaling \(x=py\). It follows that
\[
    \alpha_p(N)=(1-\chi(p)p^{-k})
                   \sum_{j=0}^{e}\chi(p)^j p^{j(1-k)} .          \tag{2}
\]
The primitive zero-norm density is \((1-\chi(p)p^{-k})(1+\chi(p)p^{1-k})\), and the imprimitive recurrence supplies the remaining powers.

At \(p=\ell\), split off the all-ones vector in the independent \(2k\) coordinates. Its Gram norm is \(\ell(\ell-1)\), and its dot-product orthogonal complement is a direct summand since \(\ell-1\) is a unit. Thus \(Q=Q_0(x)+\ell c z^2\) with \(c=(\ell-1)/2\), and the unimodular complement has Gram determinant square class \((\ell-1)^{-1}\bmod\ell\). The matrix for \(Q_0\) in odd rank \(2k-1\) has determinant square class \(-1/2\bmod\ell\). At unit norm \(m\), the odd-rank Gauss calculation gives \(\alpha_\ell(m)=1+\epsilon\chi(m)\ell^{1-k}\). The radical coordinate contributes a free factor modulo \(\ell\), and every counted vector has nonzero gradient in the complement.

At norm divisible by \(\ell\), the lifts with nonzero complement modulo \(\ell\) have density \(1-\ell^{2-2k}\). In the remaining lifts write \(x=\ell x'\). At \(v=1\), dividing the norm equation once by \(\ell\) gives the unit equation \(c z^2=m\bmod\ell\), whose \(1+\epsilon\chi(m)\) roots lift. Their contribution is \(\ell^{2-2k}(1+\epsilon\chi(m))\). At \(v\ge2\), the same equation forces \(z\equiv0\bmod\ell\), so the contribution is \(\ell^{2-2k}\alpha_\ell(N/\ell^2)\). Consequently
\[
               \alpha_\ell(N)=1+\epsilon\chi(m)\ell^{(v+1)(1-k)} .
                                                                    \tag{3}
\]

## Genus normalization and precision

The constant factors in (2) multiply to \(1/L(k,\chi)\), since \(k>1\) and \(\chi(\ell)=0\). Write \(a\in\{0,1\}\) for the parity of \(k\) and \(\tau(\chi)=i^a\sqrt\ell\) for the quadratic Gauss sum. The Bernoulli Fourier series gives
\[
 L(k,\chi)=-\frac{(2\pi i)^k}{2k!\ell^{k-1}\tau(\chi)}B_{k,\chi}.
\]
Indeed multiply the Fourier series for \(B_k(t/\ell)\) by \(\chi(t)\) and sum, using \(\chi(-1)=(-1)^k\) for the negative frequencies. The sign identity \(i^{a-k}=\epsilon\) follows from the four odd classes modulo eight. Substitution of the archimedean factor, (2), and (3) now gives (1). [Bernoulli Fourier series, DLMF (24.8.3)](https://dlmf.nist.gov/24.8.E3) · [Quadratic Gauss phase, Montgomery and Vaughan, Theorem 9.17](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/13.0_pp_282_325_Primitive_characters_and_Gauss_sums.pdf#page=19)

The Bernoulli recurrence gives \(\ell\)-integral \(B_j\) for \(0\le j\le k\) because each recurrence denominator \(j+1\) is less than \(\ell\). Expanding \(B_k(t/\ell)\) therefore gives
\[
  \ell B_{k,\chi}\equiv \sum_{t=1}^{\ell-1}\chi(t)t^k
        =-1\pmod\ell ,
\]
where the last equality is in \(\mathbb F_\ell\) by Euler's criterion and \(2k=\ell-1\). In particular \(G_\ell(N)\in\ell\mathbb Z_\ell\) by (1). For the divisor sum in (1), \(\chi(d)d^{1-k}\equiv d\pmod\ell\), and \(\chi(m)m^{k-1}\equiv m^{-1}\pmod\ell\). Thus
\[
          G_\ell(N)/\ell\equiv -\sigma(m)/m
                                  \equiv R_\ell(N)/\ell\pmod\ell .
                                                                    \tag{4}
\]
The second congruence uses the eta identity for the individual integer shell. The genus theta series is the Eisenstein part, so the cusp contribution to that coefficient belongs to \(\ell^2\mathbb Z_\ell\). [Siegel's genus average identity, Theorem 2.1.3](https://www.math.columbia.edu/~chaoli/ASWSurvey.pdf#page=5)

Equation (4) uses a rational genus coefficient reduced in \(\mathbb Z_\ell/\ell^2\mathbb Z_\ell\), with integer division of the residue by \(\ell\) before reading the next digit. All Bernoulli normalization data in (1) are computable in polynomial bit work in \(\ell\), by the recurrence and the length-\(\ell\) character sum. The other input to (1) is the isolated weighted divisor sum at \(m\). Its exact integer has \(O(k\log(m+1))\) bits, and its numerical index can remain comparable to \(N\). An evaluator for the genus residue would suffice for this digit by (4), with CRT as in the eta note. The displayed local product can be evaluated with supplied factors of \(m\). At the precision required here that product, after the public normalization, is exactly the same weighted divisor sum residue.

## Profiles on one exact shell

For large \(\ell\), let \(h=\lfloor\sqrt\ell/4\rfloor\). Use all subsets of the multiplicity sizes \(2,\ldots,h+1\), together with five singletons and a remainder part greater than \(\ell/2\) to make the parts sum to \(\ell\). For any such partition, assign distinct positive multiples of \(2\ell\), bounded by \(2\ell(h+1)\), to the nonsingleton parts. Let \(S\) be the sum of their coordinates with multiplicities. Give the singletons values \(1,-1,2,-2,-S\), so the coordinate sum is zero. The shell index is \(1+C\) with \(C=4\bmod 2\ell^2\) and \(C=O(\ell^5)\). Some common \(C\) thus realizes \(\exp(\Omega(\sqrt\ell))\) partitions by pigeonhole.

Replace \(1,-1\) by \(T,-T\) for \(T\in[2^\ell,2^{\ell+1})\) with \(T\equiv1\bmod 2\ell(1+C)\). The progression modulus is polynomial in \(\ell\). All the retained partitions persist on the exact norm shell \(N=T^2+C\), where \(\log N=\Theta(\ell)\). The index is odd and divisible by \(1+C\). For each retained partition, the exhibited multiset with multiplicities \(m_j\) has a permutation orbit of size \(\ell!/\prod_j m_j!\). This has \(\ell\)-adic valuation one since all parts are less than \(\ell\).

In the phase-zero sublattice the phase condition involves only the labels of \(T,-T,2,-2\). With labels \(a,b,c,d\), it is \(a-b+2(c-d)=0\bmod\ell\). For each ordered distinct pair \(c,d\), there are \(\ell-4\) choices of \(b\). The forbidden values \(c,d,c+2(c-d),d+2(c-d)\) are distinct, and \(a\) is then fixed. Thus there are \(\ell(\ell-1)(\ell-4)\) assignments of these labels. The remaining multinomial \((\ell-4)!/\prod_j m_j!\) has valuation zero, taking the product over the remaining multiplicities. The phase-zero part of each exhibited orbit likewise has valuation one. Literal enumeration of every realized multiplicity partition on these composite shells visits \(\exp(\Omega(\sqrt\ell))\) terms. Each exhibited multiset contributes a nonzero residue after division by \(\ell\), while an aggregate over several multisets may cancel. The construction concerns the indicated shells, which have the small divisor \(1+C\).
