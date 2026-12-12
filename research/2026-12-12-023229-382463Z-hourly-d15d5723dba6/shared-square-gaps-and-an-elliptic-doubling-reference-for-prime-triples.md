# Shared square gaps and an elliptic doubling reference for prime triples

Let \(h=2s^2>0\). Take two triples of distinct primes \(a_i=b_i-h,\ b_i,\ \ell_i=b_i+h\), all \(3\bmod8\), with disjoint prime labels. Suppose \(b_i>h\) and all six primes are units modulo odd \(N\). Write \(D_i=a_i\ell_i=b_i^2-h^2\), \(K_i=\mathbb Q(\sqrt{D_i})\) and \(O_i=\mathbb Z[(1+\sqrt{D_i})/2]\). Given \(x_i^2=a_i/b_i\), \(y_i^2=\ell_i/b_i\) in \(R=\mathbb Z/N\mathbb Z\), evaluate \(\sqrt{D_i}\mapsto w_i=b_i x_i y_i\). The oriented ideals at the shared gap can be matched explicitly. At one additional congruence on the middle primes, elliptic doubling supplies public reference roots for the second triple. We compute its occurrence bound under independent sampling conditioned on the first gap, and exhibit a finite example in which a comparison splits the input. The ideal identities themselves require no density or regulator assumption.

**The actual small ideal and its shared orientation.** For \(\beta_i=(b_i+\sqrt{D_i})/2\), we have \(O_i=\mathbb Z[\beta_i]\), \(\operatorname{Tr}\beta_i=b_i\) and \(\operatorname{Nm}\beta_i=s^4\). For every prime \(p\mid s\) the minimal polynomial has the distinct roots \(0,b_i\bmod p\), since \(p\nmid b_i\). This includes \(p=2\). The ideals \((\beta_i)\) and \((\bar\beta_i)\) are coprime, because a common prime would divide both the trace and the norm. Consequently
\[
 J_i=(s,\beta_i),\quad I_i=(s^2,\beta_i)=J_i^2,\quad (\beta_i)=J_i^4=I_i^2 .
\]
The norms of \(J_i,I_i\) are \(s,s^2\). The quotient map \(\beta_i\mapsto0\bmod s^2\) gives \(O_i/I_i=\mathbb Z/s^2\mathbb Z\), including all prime-power orientations. Its conjugate sends \(\beta_i\mapsto b_i\bmod s^2\). These are computable with integer arithmetic, and factoring the small \(s\) supplies the listed prime ideals.

Matching these chosen quotient maps constructs the order \(P=O_1\times_{\mathbb Z/s^2}O_2\) of index \(s^2\) in \(O_1\oplus O_2\). On the branch where \((s,N)=1\), its inclusion induces an isomorphism
\[
 P/NP\simeq (O_1/NO_1)\times(O_2/NO_2).
\]
Indeed the additive cokernel is \(\mathbb Z/s^2\mathbb Z\), on which multiplication by \(N\) is invertible. The chosen small-modulus orientations impose no compatibility equation on the native components. A nontrivial proper \(\gcd(s,N)\) gives a factor directly.

**Squareclass of the principal generator.** For the ramified prime ideal \(A_i\) over \(a_i\), set \(k_i=(a_i+\sqrt{D_i})/(2a_i)\). Then \(\beta_i=a_i k_i^2\), so \(I_i=A_i(k_i)\) by taking square roots in the free group of fractional ideals. The same formula with \(\ell_i\) gives the other ramified presentation of this ideal. Under the given native evaluation,
\[
       k_i=\frac{x_i+y_i}{2x_i},\qquad
       \beta_i=\frac{b_i}{4}(x_i+y_i)^2 .
\]
When \((s,N)=1\), all displayed factors are units since \((y_i-x_i)(y_i+x_i)=4s^2/b_i\). Multiplication by the known unit \((x_1+y_1)/(x_2+y_2)\) identifies the full root fiber of \(b_1/b_2\) with that of \(\beta_1/\beta_2\), in both directions. It is possible that both fibers are empty. The conjugate generator \(\bar\beta_i=s^4/\beta_i\) changes the squareclass representative by the known square \((s^2/\beta_i)^2\).

The global field of all four marked ratio radicals is \(F=\mathbb Q(\sqrt{a_1b_1},\sqrt{b_1\ell_1},\sqrt{a_2b_2},\sqrt{b_2\ell_2})\). A rational number becomes a square in this multiquadratic field exactly when its rational squareclass is in the span of the four displayed radicands. This follows by identifying the index-two subgroups of its sign-change group with products of the four characters. Each basis vector has even support in both of the disjoint three-prime sets. Thus \(b_1b_2\) is not in that span. The equality \([\beta_i]=[a_i]=[b_i]\) in \(F^\times/F^{\times2}\) rules out a global square root of \(\beta_1/\beta_2\) in \(F\), even if elements of the two real fields are allowed as coefficients. A single global element of \(F\) squaring to an already realized ratio can only give its existing radical or its global negative. Native computations that select a different local sign at different prime bases are a separate possibility.

**A reference through the third real quadratic field.** In \(K_3=\mathbb Q(\sqrt{D_1D_2})\), let
\[
 \Gamma_\pm=(b_1b_2\pm h^2+\sqrt{D_1D_2})/2 .
\]
Their norms equal \(h^2(b_1\pm b_2)^2/4\). Using \(\sqrt{D_1D_2}\mapsto w_1w_2\), there are explicit roots of \(\Gamma_\pm/(b_1b_2)\):
\[
 R_+=(x_1x_2+y_1y_2)/2,\qquad R_-=(x_1y_2+y_1x_2)/2 .
\]
This gives genuinely computed compound marks at the new real-field elements. For \(m_+=a_1a_2\), \(m_-=a_1\ell_2\), put \(k_\pm=(m_\pm+\sqrt{D_1D_2})/(2m_\pm)\). Direct expansion gives \(\Gamma_\pm=m_\pm k_\pm^2\), while native evaluation gives the exact identities \(R_+=x_1x_2 k_+\), \(R_-=x_1y_2 k_-\). Wherever the quotients are units, comparison of these two expressions for the ratio recovers exactly \(x_2/y_2\). If a compound generator is a nonunit modulo a native prime, its known norm forces that prime to divide \(h(b_1\pm b_2)\). All these arithmetic operations are polynomial in the binary input sizes.

For a finite check at \(N=10007\cdot10009\), \(T=N\), \(s=6\), two eligible triples are \((50102147,50102219,50102291)\), \((50165539,50165611,50165683)\). Valid marks are respectively \((7973741,15525152)\), \((8710120,49057537)\). The middle primes have opposite Legendre profiles at both supports, so the cross root \(b_1/b_2\) does not exist. Nevertheless \(\Gamma_+,\Gamma_-\) evaluate to \(65414378,65409194\) and \(R_+,R_-\) to \(18603585,54626718\), verifying both compound identities. This example also shows why matching the factored gap alone cannot guarantee a cross edge.

## A public reference at a specified second address

For this construction set \(b=b_1,\ \delta=h/b\), and assume \(h,b,b-h,b+h\) are units modulo \(N\). The construction works for an arbitrary such gap. Parameterize the first norm-two circle by
\[
 X(t)=\frac{1-2t-t^2}{1+t^2},\qquad Y(t)=\frac{1+2t-t^2}{1+t^2},\qquad
 1-X(t)^2=\frac{4t(1-t^2)}{(1+t^2)^2}.
\]
Given the first marks the inverse parameter is \(t=(y_1-x_1)/(2+x_1+y_1)\). The denominator is a unit: if \(x_1+y_1=-2\bmod p\), the norm-two equation forces \(x_1=y_1=-1\bmod p\), contradicting \(\delta=1-x_1^2\) being a unit. The identity \(1+t^2=4/(2+x_1+y_1)\) also gives a unit. Since \(\delta\) is a unit, so are \(t,1-t,1+t\).

Use the smooth cubic \(E_\delta:v^2=\delta t(1-t^2)\), with identity at infinity. It contains \(P=(t,\delta(1+t^2)/2)\). To avoid confusing this auxiliary point with the disclosed point in the elliptic sampling record, only the latter is part of the public record. Tangency gives
\[
     2P=(t_2,v_2)=(-1/\delta,\ x_1y_1/\delta).
\]
Indeed the doubling abscissa is \((1+t^2)^2/[4t(t^2-1)]\). The slope is \((1-3t^2)/(1+t^2)\), and reflection of the third intersection gives \(\delta v_2=(1-6t^2+t^4)/(1+t^2)^2=X(t)Y(t)\). In particular \(t_2=-b/h\) is public and independent of the first signs. The sign on \(v_2\) is their product.

For any second center \(b'\) at gap \(h\) test the integer congruence
\[
  4b(b^2-h^2)b'\equiv(b^2+h^2)^2\pmod N.                         \tag{1}
\]
The coefficient of \(b'\) is a unit. If (1) holds for a legal second center, then \(b^2+h^2\) is also a unit. Substituting \(t_2\) into \(X,Y\) supplies the public roots
\[
 R_x=\frac{h^2+2bh-b^2}{b^2+h^2},\qquad
 R_y=\frac{h^2-2bh-b^2}{b^2+h^2}.
\]
In fact \(1-X(t_2)^2=4bh(b^2-h^2)/(b^2+h^2)^2=h/b'\), so \(R_x^2=(b'-h)/b'\) and \(R_y^2=(b'+h)/b'\). All costs to test (1) and read these roots are polynomial in the written bit lengths. A nonunit denominator with a proper gcd gives a verified factor directly. If the left-minus-right integer in (1) itself has a proper gcd with \(N\), that gcd is already a factor and the same two identities hold on the corresponding divisor. For a full match, compare both reference roots to the independent second elliptic marks. Their conditional signs give a split with probability \(1-(2/2^{\omega(N)})^2\) on moduli with at least two distinct prime bases. This probability conditions on the public labels and records.

### What halving the doubled point can change

The four global translations of \(P\) by rational two-torsion have parameter and reconstructed circle coordinates as follows. The translations by finite two-torsion with abscissa \(e\) use the chord formula \(t\mapsto e+(e-e')(e-e'')/(t-e)\) for the other two roots \(e',e''\) of the cubic.

| Translation | Parameter | Circle coordinates |
| --- | --- | --- |
| Identity | \(t\) | \((x_1,y_1)\) |
| \((0,0)\) | \(-1/t\) | \((-x_1,-y_1)\) |
| \((1,0)\) | \((t+1)/(t-1)\) | \((x_1,-y_1)\) |
| \((-1,0)\) | \((1-t)/(1+t)\) | \((-x_1,y_1)\) |

All four points double to the same \((t_2,v_2)\), so the two public reference roots at \(t_2\) agree for all four choices. Recovering the chosen first point by using the displayed plus sign in \(v=\delta(1+t^2)/2\) is a separate operation: applying that expression to the single-sign-flip rows in the table gives the negative of the translated point and hence \(-2P\). This also has the same abscissa. In either convention the doubled ordinate gives only the previous product sign, up to global sign.

At every odd native prime power the four local two-torsion points are exactly the identity and the three affine points of ordinate zero; reduction modulo the prime preserves them. This follows from the distinct roots \(0,1,-1\) and unique lifting of two-torsion under good reduction. Thus over the composite ring there are \(4^{\omega(N)}\) halves of \(2P\), allowing different translations at different primes. A further explicit half using a mixture of translations already supplies a factor. The parameters of the four table entries are distinct modulo each \(p\mid N\): their coordinate pairs have distinct signs because \(x_1,y_1\) are units. Compare the parameter of the further half to each entry by gcd. Equalities identify precisely the native supports using that entry and are exact at the full prime powers. All local halves are affine with unit parametrization denominators, by the table. There is no need to find the native factors in advance to perform the four tests. This distinguishes the four available global translations from sampling a new half with independent choices at different native primes.

## How often the second reference applies

Let \(B_h\) consist of all legal centers in the prescribed interval at gap \(h\), with \(D_h=|B_h|\), \(D=\sum D_h\) and \(J=\#\{h:D_h>0\}\). Under a first uniformly sampled triple, the law of the gap is \(D_h/D\). A fresh independently sampled triple conditioned to repeat that gap has center uniform in \(B_h\). The same model can be restricted to square gaps from the outset. At a fixed \(b,h\) with unit gap, (1) specifies one possible \(b'\bmod N\). Thus, for \(T\ge N\) and middle primes in \((T/2,T]\), the unconditioned probability of a full match with unit gap is at most
\[
           \frac{\lceil T/N\rceil J}{D}.
\]
For a match at a specified native prime \(p\) the analogous bound is \((1+T/p)J/D\). Both follow by cancellation of \(D_h\) under the actual first-gap law. For any first center there are at most five possibilities for a repeat whose three prime labels overlap the first triple, since \(b'-b\in\{0,\pm h,\pm2h\}\). Conditioning on disjoint labels can increase either bound by at most the reciprocal of \(1-5J/D\) when this is positive.

For a fixed bound on \(\omega(N)\), the full-interval sampler gives \(D\gg T/\log T\) for a suitable polylogarithmic gap cap. To require \(h=2s^2\), apply the polynomial progression theorem to offsets \(-2s^2,0,2s^2\) in a positive-density set of primes with the same native quadratic characters, all \(3\bmod8\). Its step parameter \(s\) is bounded by a fixed power of \(\log T\) depending on the density. Removing the vertices of each progression until half the original density remains gives \(\gg T/\log T\) vertex-disjoint triples. This uses the polynomial case, with its own exponent. With a sufficiently large fixed polylogarithmic cap \(H\) on \(h\), the existing full-interval tickets give equal mass to every candidate, and one may reject nonsquare steps by testing whether \(h/2\) is an integer square. For a unit-gap requirement one can first trial-divide the native input through \(H\), returning any proper factor and working with the cleaned residual. Here \(J\le H\); in this regime the per-pair full-match bound is \(O(H\log T/N)\). Computing a forced center residue from the first row gives no independent second mark at that specified residue. [Uniform interval tickets and repeated gaps](https://github.com/sashakolpakov/wimmelbilder/blob/330ea68854f129eb409c70ee87e6122fdb6be7b3/research/2026-12-12-020408-438539Z-hourly-962fca4af849/narrow-prime-progressions-with-independently-signed-elliptic-roots.md) · [Tao and Ziegler, Theorem 5](https://arxiv.org/pdf/1409.1327)

**A full numerical match.** With \(N=T=29749=71\cdot419\), \(h=72=2\cdot6^2\), take \(b=18451,\ b'=21139\). Both triples consist of distinct primes \(3\bmod8\), lie in \((T/2,T]\), and have disjoint labels. First marks \(9801,14350\) give \(t=16527,\ v=1244\), and \(2P=(2636,16682)\). The four halving parameters are \(16527,14879,21635,17001\), distinct at both primes. Congruence (1) holds at the full modulus. The public second roots are \((22582,1040)\); another legitimate second first-coordinate mark is \(10938\), giving \(\gcd(10938-22582,29749)=71\). The example verifies the conditional comparison; the preceding size-biased bound measures the cost of reaching such a pair by independent sampling.
