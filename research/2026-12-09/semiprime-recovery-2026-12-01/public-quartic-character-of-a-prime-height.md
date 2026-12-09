# A public character that reads one bit of a prime height

Suppose that \(N=pq\) is a product of distinct primes at least five and
\[
        N=x^4+256x^2+4096,\qquad x>0,\qquad x\equiv9\pmod {12}.
\]
For every sufficiently large such input, the public form in the prime-height training distribution determines the \(4\)'s-place bit of its prime label. There is an exact algorithm for this bit with expected polynomial bit cost averaged over that distribution. It uses \(N\), the public helper and the public ideal. The function of \(x\) displayed above is strictly increasing on positive integers, so binary search tests the input condition and recovers \(x\) in polynomial bit time. This is a result for inputs satisfying the displayed promise. The frequency, or even infinitude, of semiprime values of this polynomial is not needed in the proof.

Write \(n=\lceil\log_2(24N)\rceil\), \(X=\lfloor\sqrt N\rfloor\), and
\[
 \mathcal P=\{r\text{ prime}: X/2<r\le X,\ r\equiv5\pmod {12},\ r\nmid N\},
 \qquad H=|\mathcal P|.
\]
The teacher draws \(r\) uniformly. It publishes the unique helper \(s=dN\), \(d\in\{2,6\}\), at which \(r\) splits, and the canonical ideal \(I\) of class \([P_r]^{-2}\) for a fair choice of prime ideal \(P_r\) above \(r\). Uniqueness of the helper follows from \((3/r)=-1\). Denote by \(H_s\) the number of primes assigned to helper \(s\). Its probability is \(H_s/H\), and the prime number theorem at fixed modulus gives \(H\asymp\sqrt N/n\). [Prime-height source and verification](learning-a-prime-height-from-a-public-squared-class.md)

## Two explicit cyclic quartic extensions

Let \(j_d^2=-d\), \(F_d=\mathbb Q(j_d)\), \(t^2=N\),
\(K_d=\mathbb Q(j_dt)\), and \(E_d=F_d(t)\). Define
\[
 \alpha_2=x^2+64+8xj_2,\qquad
 \alpha_6=x^2-64+8xj_6,\qquad
 w_d^2=\alpha_d,\qquad L_d=E_d(w_d).
\]
Expanding the two norms gives \(\alpha_d\bar\alpha_d=N\) in each field. Both radicands are \(1\bmod 8\mathcal O_{F_d}\), and \(N\equiv1\pmod {24}\). Since \(F_d\) is imaginary and \(N\) is a positive nonsquare, \(E_d\) has degree four over \(\mathbb Q\). If \(\alpha_d\) were a square in \(E_d\), squaring a general element \(a+bt\), \(a,b\in F_d\), would make either \(\alpha_d\) or \(\alpha_d/N\) a square in \(F_d\). Their rational norms are \(N\) and \(1/N\), both nonsquares. Thus \([L_d:K_d]=4\).

There is a \(K_d\)-automorphism \(\tau\) acting by
\[
      j_d\longmapsto-j_d,\qquad t\longmapsto-t,\qquad
      w_d\longmapsto t/w_d.
\]
Indeed \((t/w_d)^2=N/\alpha_d=\bar\alpha_d\), and \(j_dt\) is fixed. Its square fixes \(j_d,t\) and sends \(w_d\) to \(-w_d\). Consequently \(\Gamma_d=\operatorname{Gal}(L_d/K_d)=\langle\tau\rangle\) is cyclic of order four, with quadratic layer \(E_d/K_d\). This is the classical cyclic quartic construction from a quadratic norm equation. [Stevenhagen, Rédei reciprocity, §§4–5](https://doi.org/10.1017/S0305004121000335)

The extension \(L_d/K_d\) is everywhere unramified. The following local checks also determine the few special Frobenius values required for computation.

- At an odd rational prime \(\ell\nmid dN\), the equations for \(j_d\) and \(w_d\) successively adjoin square roots of units. Each gives an unramified extension or splits.
- At 2, the congruence \(N\equiv1\bmod 8\) makes \(t\) locally available over \(\mathbb Q_2\). Thus \(j_d=(j_dt)/t\) is available over the completion of \(K_d\). The congruence \(\alpha_d\equiv1\bmod 8\) gives its square root there by Hensel's lemma at 1, since \(v(8)>2v(2)\). The prime splits completely in \(L_d/K_d\).
- For \(d=6\) at 3, \(N\equiv1\bmod3\) makes \(t\) a 3-adic square root and the genus layer splits locally. The ramified prime of \(K_6\) has residue field \(\mathbb F_3\). As \(3\mid x\), the remaining radicand reduces to \(-64\equiv2\) at either choice of \(j_6\). The relative Frobenius is \(\tau^2\). For \(d=2\), the first bullet already includes 3.
- At \(\ell\mid N\), the equality \(\operatorname{Nm}_{F_d/\mathbb Q}\alpha_d=N\) and squarefreeness give a single degree-one prime above \(\ell\) dividing \(\alpha_d\) to exponent one. Since \(\ell\nmid 2d\), it splits in \(F_d\). Choose the other orientation of \(j_d\) locally, so that \(\alpha_d\) is a unit. The layer \(E_d/K_d\) then splits over the unique prime of \(K_d\) above \(\ell\). The remaining quadratic step is unramified. By Galois conjugacy this accounts for every prime above it. Its Frobenius is the identity or \(\tau^2\) according as this unit is square or nonsquare in \(\mathbb F_\ell\).

The base field \(K_d\) has no real places. By unramified Artin reciprocity the character of \(\Gamma_d\) sending \(\tau\) to \(i=\sqrt{-1}\) gives an order-four character \(\psi_d\) of the ordinary ideal class group \(G_s\). Its square is the genus character of \(E_d/K_d\). In particular, at either prime \(P_r\) of the teacher,
\[
     \psi_d([I])=\psi_d([P_r])^{-2}
       =\left(\frac{\operatorname{disc} F_d}{r}\right),
 \qquad \operatorname{disc} F_2=-8,\quad \operatorname{disc} F_6=-24 .
\]
Here \(P_r\) has residue field \(\mathbb F_r\) and its Frobenius on \(j_d\) is given by \((-d/r)\). Reversing the choice of generator of \(\Gamma_d\) leaves the value on a squared class unchanged. The order-four character assumes both signs on \(G_s^2\).

## Paying for evaluation on an unfactored public form

At fixed \(s\) the raw canonical ideal proposal assigns mass \(1/T_s\) to each class before rejection, where \(T_s\asymp n\sqrt{s}\). On acceptance it supplies its canonical ideal \(J\) and the prime ideal factors used to build it. One raw proposal costs expected polynomial bit work. Run one such proposal per attempt. On acceptance reduce \(IJ\) to its canonical ideal \(U\). Keep the attempt precisely when \(\operatorname{Nm}U\in\mathcal P\). The interval, primality, congruence and gcd checks are effective. [Canonical sampling procedure](uniform-ternary-shell-via-reduced-ideals.md)

The probability of keeping the attempt is exactly \(2H_s/T_s\) for every fixed \(I\) of that helper. For \(r\in\mathcal P\) splitting at \(s\), each of the two prime ideals has a centered form \([r,b,c]\) with \(-r<b<r\), since \(r\) is odd and \(b\) is even. Also \(c\ge s/r>r\). Both are therefore canonical. They give distinct proper classes by uniqueness of canonical reduction. Conversely every canonical ideal in the test of norm \(r\) must be one of those two prime ideals. Translation by \([I]\) permutes the ideal classes, proving the probability.

On a hit, \([I]=[U][J]^{-1}\), and both ideals on the right have known prime ideal factorizations. To compute their Artin symbols at \(\mathfrak l\mid\ell\), for odd \(\ell\nmid dN\) use its residue field \(k\), with its given image of \(\theta=j_dt\). Work in the rank-four étale algebra
\[
   k[j,w]/(j^2+d,\ w^2-\alpha_d(j)),\qquad t=\theta/j .
\]
In this expression \(\alpha_d(j)\) is the displayed linear polynomial evaluated at \(j\). Both \(j\) and \(w\) are units. Compare \(j^{|k|},w^{|k|}\) with the four images given by the powers of \(\tau\). There is a unique match. Indeed these local equations give the full unramified algebra there, as the discriminants of both successive bases are units. Arithmetic Frobenius acts as residue-field powering in each factor. The Frobenius elements at the primes over \(\mathfrak l\) coincide because \(\Gamma_d\) is abelian. The operations have polynomial bit cost by repeated squaring in fixed dimension. Multiply the resulting character values with the known prime ideal multiplicities.

At 2 and at the exceptional case \(d=6,\ell=3\), use the explicit values \(1\) and \(-1\) above. If a known prime divisor \(\ell\mid\operatorname{Nm}J\) divides \(N\), it is itself a proper factor. The bit algorithm can still proceed: extract the two roots of \(-d\bmod\ell\) over the known prime field, take the orientation on which \(\alpha_d\) is nonzero, and use its Legendre symbol as the value of \(\psi_d\). Thus it can continue through every raw attempt, even one that discloses a factor, and its bit law and the exact keep probability need no conditioning on the absence of such exits.

On any fixed teacher record \(H_s>0\), the mean number of raw attempts is \(T_s/(2H_s)\). Averaging using the actual helper probabilities gives
\[
         \sum_{s:H_s>0}\frac{H_s}{H}\frac{T_s}{2H_s}
             =\sum_{s:H_s>0}\frac{T_s}{2H}=O(n^2).
\]
This yields the asserted expected polynomial bit cost. For \(0<\varepsilon<1\), a cap of \(\lceil C n^2/\varepsilon\rceil\) raw attempts, with an absolute sufficiently large \(C\), gives timeout probability at most \(\varepsilon\) on the pooled teacher by Markov's inequality. The capped procedure can abstain on timeout. Its expected work per fixed input is then bounded by the cap times the expected polynomial work for one attempt. The uncapped cost estimate is averaged over the teacher and does not assert an \(O(n^2)\) trial bound conditional on an individual helper.

## Which height bit is read

Return \(\psi_2([I])\) at \(s=2N\) and \(-\psi_6([I])\) at \(s=6N\). Since \((3/r)=-1\) throughout \(\mathcal P\), the returned sign in both cases is
\[
       \left(\frac{-2}{r}\right)=(-1)^{\lfloor r/4\rfloor\bmod 2}.
\]
The two possible prime residues are \(5\) and \(17\bmod24\). They give opposite signs, and each has probability \(1/2+o(1)\) on the pooled teacher by the fixed-modulus prime number theorem. Thus the bit varies on the actual prime distribution, including when the label precedes the choice of its helper. This does not give a lower bound for both bit values within each individual helper's prime band.

The observation is one specified Walsh mask of the height bits. The predictor used for the quarter-exponent reduction requires advantage at a uniformly random mask. Obtaining that advantage and acquiring suitable character fields for general inputs remain open. [Walsh prediction criterion](learning-a-prime-height-from-a-public-squared-class.md)
