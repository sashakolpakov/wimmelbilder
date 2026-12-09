# Counting positive-depth components in a quadratic generator bank

Use the setting and exact sampler of [two quadratic observations of independent generators on one critical line](two-quadratic-observations-of-independent-generators-on-one-critical-line.md): \(n=M^a\ge3\) is odd, \(M\) is squarefree with at most two prime bases, the common exponent is known, and \(c_1,c_2,c_1-c_2\) are units. One line is drawn with weight \(D=\gcd(v,n)\) relative to \(R(1,0)^t\), then two independent uniform primitive generators give \(Q_i=u_i^2+c_iv_i^2\). Define
\[
                 K=\#\{p\mid M:p\mid v\}.                    \tag{1}
\]
This does not depend on the generator. The joint tuple \((Q_1,Q_2,K)\) has an exact sampler in polynomial expected bit work, without a prime list. Only the number of positive-depth components is returned, not their prime labels or their depth sizes. The published two-output source is unchanged.

## Retaining one more local bit

At \(p^a\), retain the bit \(B_p=\mathbf1_{p\mid v}\). In the notation of the linked source put \(K_p=(a+1)(p-1)+2\), \(\gamma_p=p/K_p\), \(g=1/(a+1)\), \(\beta=1-g\). Refine its six categories into seven: a positive-depth category of mass \(1-\gamma_p\), with both outputs independently uniform square units; four depth-zero unit categories of masses \(\gamma_pN_{\sigma,\tau}/p\); and the same two depth-zero root categories. All the output distributions within those categories, including their higher digits, are as proved there. The associated reference law is
\[
 \nu_p=\beta\,\delta_{B_p=1,(\sigma,\tau)=(+,+)}
       +g\,\delta_{B_p=0}\operatorname{Unif}\{+,-\}^2.         \tag{2}
\]
The elliptic count gives \(|N_{\sigma,\tau}/p-1/4|\le3/\sqrt p\), and \(\gamma_p\ge g\). Every depth-zero unit category therefore contains at least \(1-12/\sqrt p\) times its reference mass. For the positive-depth category,
\[
 \frac{\gamma_p-g}{\beta}=\frac{a-1}{aK_p}\le\frac1{p-1}.
\]
Thus the same rational dyadic probability \(\eta_p\), between \(16/\sqrt p\) and \(32/\sqrt p\) after stripping the small primes, gives an exact positive residual decomposition of the **joint** local law of \((Q_1,Q_2,B_p)\). It has seven rational category probabilities, computed by the same exact elliptic trace. The independent correction flags and their complete prime-band searches retain the polynomial expected invoice of the two-output proof.

The global reference sampler already carries the sum of its planted bits. On a two-base block its all-square, all-uniform, and mixed branches have probabilities \(\beta^2,(1-\beta)^2,2\beta(1-\beta)\), and their bit sums are respectively \(2,0,1\). In the mixed branch it keeps a uniform unit \(U\) of Jacobi symbol \(-1\), chooses independent bits \(e_i\), and returns \(U^{e_i}V_i^2\). At a supplied prime the old planted bit is exactly one when \(\chi_p(U)=+1\), and zero when \(\chi_p(U)=-1\). This labels the old bit only at a prime that the paid correction routine has already exposed.

Generate the reference pair and its bit sum. At each selected prime replace its pair by the seven-category residual draw and update the sum by \(-B_p^{\mathrm{old}}+B_p^{\mathrm{new}}\). The correction flags are independent of the reference tapes. Consequently replacing a component, including its local bit, gives its exact actual law and preserves independence between primes. Handle a known one-prime block and the stripped small-prime components directly. Their bits are added to the final sum. This proves (1) jointly with the actual pair and incurs no further normalization or search.

## Conditioning on the count

On a two-base block all three named conditions \(K=0,1,2\) are paid by rejection from this joint sampler. Indeed \(\gamma_p\ge g\) and \(1-\gamma_p\ge\beta/2\), so their probabilities are at least \(g^2,g\beta,\beta^2/4\), respectively. The overhead is polynomial in \(a\le\log_2n\). For a one-base block only counts zero and one are possible, with probabilities at least \(g\) and \(\beta/2\). These are conditional output laws; no local prime label is supplied by the conditioning.

There is a stronger direct source at \(K=0\), on any of the promised moduli. This condition says that \(v\) is a unit globally. Every such line is uniquely \(R(s,1)^t\), has critical weight one, and is therefore uniform as \(s\) ranges modulo \(n\). Draw a uniform \(s\) and two independent uniform units \(U_1,U_2\), and return the actual generators
\[
                     z_i=U_i(s,1)^t.                         \tag{3}
\]
This samples the full physical conditional experiment, including the values and their actual relative scale \(\lambda=U_2/U_1\). Any supplied interval bit or phase coin of \(\lambda\) or \(\lambda^2\) can consequently be returned jointly by direct evaluation. The statement is about a returned bit; it does not assert inexpensive conditioning on an arbitrarily rare value of that bit. The contrast \(Q_2-\lambda^2Q_1=(c_2-c_1)v_2^2\) is a unit here and gives no proper gcd.

For a squarefree semiprime \(n=pq\), each local depth bit is exactly a fair coin: \(a=1\) gives \(\gamma_p=1/2\). Thus the probabilities of \(K=0,1,2\) are exactly \(1/4,1/2,1/4\). At \(K=2\) the line is the single reference line globally; its actual generators are independent uniform \((U_i,0)^t\). Full relative scales are paid in this sector as well. In the middle sector \(K=1\), however, adjoining the actual \(\lambda^2\) to the already acquired pair gives a proper factor in every sample:
\[
       1<\gcd(Q_2-\lambda^2Q_1,n)
          =\gcd(v_2^2,n)<n.                                 \tag{4}
\]
Exactly one prime divides \(v_2\). On a common power \((pq)^a\) the same gcd has exactly one prime base, and saturation recovers its entire power in the modulus. Given the factors, the full conditional experiment and its scale are immediate from the local depth table, so this missing addition is an exact factor-equivalent operation on the promised two-base inputs. The assertion that \(K=2\) is a single line is restricted to \(a=1\); higher powers retain intermediate depths.

## Why the previous Fourier argument does not fill the middle sector

At a squarefree prime, in the depth-zero chart and at unit values \(q_1,q_2\), set \(T=\lambda^2\). Away from the singular denominator the common slope must satisfy
\[
 s^2=\frac{Tq_1c_2-q_2c_1}{q_2-Tq_1},\qquad
 U_1^2=\frac{q_2-Tq_1}{T(c_2-c_1)}.                          \tag{5}
\]
Its conditional support involves products of quadratic characters of affine functions of \(T\). The positive-depth component at \(a=1\) instead forces the atom \(T=q_2/q_1\). Thus a middle-sector interval combines an unknown prime-supported atom with a character-restricted progression at the other prime.

Even two distinct affine character factors already have a non-Gaussian additive transform. For \(A\ne B\bmod p\), \(k\ne0\bmod p\), and \(e_p(x)=\exp(2\pi i x/p)\), direct hyperbola parametrization gives
\[
 \sum_{t\bmod p}\chi((t-A)(t-B))e_p(kt)
 =e_p(k(A+B)/2)\operatorname{Kl}_p\!\left(k/2,\ k(A-B)^2/8\right).
                                                                  \tag{6}
\]
To verify it, set \(m=(A+B)/2\), \(d=(A-B)/2\), count solutions of \(y^2=(t-m)^2-d^2\), and use \((t-m+y)(t-m-y)=d^2\). The zero-character correction has vanishing additive sum because \(k\ne0\). The remaining sum is over one nonzero hyperbola parameter and is exactly the displayed Kloosterman sum.

The elliptic point-count source prices the unmodulated cubic character count, not this additive twist. A square-root cancellation bound on (6) does not itself produce a polynomial-bit, uniformly square-root-bounded unbiased score: sampling a uniform summand directly has scale \(p\). Consequently the existing Gauss-score interval argument does not acquire the middle-sector relative-scale interval from (5). This identifies the unpaid transform in that proposed route; it is not an impossibility claim about other interval samplers or about arithmetic use of the acquired count.

The seven-category correction and its global count update were checked in discussion with ROOT and the independent reviewer of the two-output bank.

