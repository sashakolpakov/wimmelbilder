# Rational changes of lattice and native content on quinary zeros

12 December 2026. How much can a rational isometry change the information in a primitive sample of a quadratic form after minimization? For the five-variable forms below, inspecting the matrix itself either finds a factor or a modular square root, or the transformed sample needs a native divisibility event to produce a useful head. The probability of that event can be bounded uniformly in the height of the matrix. At balanced semiprimes the order of the bound is attained by an explicit rational isometry.

## Forms and input law

Take odd \(N>1\), \(r,t\) units modulo \(N\), \(B(a,b)=ta^2-rb^2\), \(e=\pm1\), and a ternary integral form \(F\) nonsingular at every prime dividing \(N\). Assume \(r/t\) is a square modulo \(N\). The projective conic of \(F\bmod p\) is smooth for every such prime. A public ternary basis that is integral and invertible at the primes of \(N\), with \(F=2ij+\lambda l^2\) and \(\lambda\) a native unit, suffices for the exact sampling algorithm. [Primitive quinary zeros before and after minimization at the input](https://github.com/sashakolpakov/wimmelbilder/blob/a1222224a27027f1347350edf2958bb3d6afbee2/research/2026-12-12-002511-025600Z-hourly-7f689589768f/primitive-quinary-sampling-before-and-after-native-minimization.md). Write
\[
 Q=B+eNF,\quad Q'=NB+eF,\quad E=\operatorname{diag}(N,N,1,1,1).
\]
We also use \(Q,Q'\) for the symmetric Gram matrices. With \(k\ge2\), let \(V\bmod N^k\) be uniform over the primitive zeros of \(Q'\). Only its reduction modulo the primes of \(N\) enters the estimates.

For \(p^h\parallel N\), the probability \(\theta_p\) that the ternary tail vanishes modulo \(p\) is less than \(1/p\). Indeed, on dividing local counts by \(p^{4kh}\), the smooth mass is \(A=1-p^{-2}\). The singular mass satisfies \(S_1=2(1-1/p)/p^2,\ S_2=A/p,\ S_h=(A^2+S_{h-2})/p\). Hence \(\theta_p=S_h/(A+S_h)<1/p\). Conditional on a smooth tail, the binary head modulo \(p\) is freely uniform and independent of the tail. The tail direction is uniform on the \(p+1\) points of the conic. These assertions follow by counting first digits and their equal smooth lifts. In particular for any nonzero linear functional \(\ell\) on the five coordinates modulo \(p\),
\[
       \Pr(\ell(V)=0\bmod p)\le
       \theta_p+(1-\theta_p)\frac{2}{p+1}<\frac{3}{p}.
\]
If a head coefficient is nonzero the conditional probability is \(1/p\). Otherwise the functional cuts the conic by a projective line, meeting it in at most two points.

## Inspecting an arbitrary fixed rational isometry

Let \(G\in\mathrm{GL}_5(\mathbb Q)\) satisfy \(G^tQG=Q\). It can depend on the full public input and even on a supplied root \(X^2=r/t\bmod N\), provided the subsequent draw of \(V\) still has the stated uniform law conditional on \(G\) and that information. Form the primitive integral matrix \(T=cGE\) by clearing all denominators and dividing all entries by their common integer content, with \(c>0\) rational. This costs polynomial bit work in the actual input matrix and \(N\). It gives
\[
                            T^t Q T=c^2NQ'.
\]
The scalar \(c^2N\) is integral at every \(p^h\parallel N\) because at least one entry of the ternary Gram block of \(Q'\) is a unit at \(p\). Since \(2v_p(c)+h\ge0\), a reduced denominator of \(c\) divisible by any prime of \(N\) has gcd strictly between one and \(N\). Return that factor if present. On the other branch \(c\) is integral everywhere at \(N\), and reducing the matrix identity modulo \(N\) makes every binary head column \(B\)-isotropic and all the head columns mutually orthogonal.

Inspect the ten head entries by gcd with \(N\). If any entry has gcd strictly between one and \(N\), return this factor. If some entry is a unit, nonsingularity and the binary equation imply that both entries of that column are units. Write their ratio \(Y=a_i/b_i\). Then \(Y^2=r/t\bmod N\). Pairing this column with every other column shows \(a_j=Y b_j\bmod N\) for every \(j\), since \(tY\) is a unit and \(tY^2=r\). Thus the entire head matrix already encodes the same modular root. This gives a factoring comparison when \(Y\) is independent of a uniformly withheld root. When \(G\) used a supplied \(X\), a proper gcd from \(X\pm Y\) is a direct matrix output. If this comparison fails, \(Y=\pm X\) globally for odd \(N\).

Two cases describe what further information a vector can supply **through its transformed head and primitive normalization**.

* If there is a unit head entry, the second head row of \(T\) is nonzero modulo each \(p\mid N\). Outside the union of its local zero events, the transformed second coordinate is a native unit, the primitive normalization removes only native units, and the transformed ratio is exactly \(Y\).
* If all head entries vanish modulo \(N\), fix at each \(p\mid N\) any row of \(T\) nonzero modulo \(p\). Such a row exists because the full integer matrix has content one. Unless one of those rows vanishes on \(V\), the integer image of any lift of \(V\) has content coprime to \(N\). Removing the content leaves both head coordinates divisible by \(N\).

Consequently the probability of a new proper gcd from the head or common content, or a different useful root, after the matrix tests is at most
\[
                         \min\{1,\ 3\sum_{p\mid N}1/p\}.
\]
This statement applies to the head fractions of integer images of lifts, even when a lift is only a modular solution. It does not presume that primitive normalization preserves a fixed modular precision on the exceptional event. For rational vectors one may apply the statement to primitive integral representatives whose residues have the stipulated law. For a fixed bank of \(J\) matrices, even checked on a common sample, a union bound multiplies the probability bound by \(J\), apart from any root or factor already visible in those matrices. The same per-trial estimate holds for choices based on earlier draws when the next draw is fresh. Choosing a matrix from an unrestricted family after inspecting that very draw is a different operation. So are tests that evaluate genuinely different arithmetic functions of the tail.

Every rational linear similarity from \(Q'\) to \(Q\) is covered up to scalar: if \(T_0^t Q T_0=\mu Q'\) with \(T_0\) invertible rational, then \((\det T_0)^2=\mu^5/N\) by the determinants of the displayed forms. Thus \(\mu/N\) is a rational square, and a rational rescaling of \(T_0E^{-1}\) is an isometry of \(Q\). Scaling the input matrix by a nonzero rational changes its primitive integral version only by an overall sign.

## A matching divisibility event

In the public split coordinates take \(G\) to fix the two heads and \(l\), and to send \((i,j)\) to \((i/N,Nj)\). Conjugate back through the public ternary basis. At each \(p^h\parallel N\), the smallest valuation of the entries of \(GE\) is \(-h\), unchanged by multiplication on either side by local integral invertible matrices. Hence \(v_p(c)=h\). Locally the primitive matrix has head rows zero modulo \(N\), and \(TV=0\bmod p\) precisely when \(i=0\bmod p\), in the chosen coordinates on the input tail. On the smooth conic this condition cuts the single point \(i=l=0\) and has probability \(1/(p+1)\). A singular tail always satisfies it. Its exact marginal probability is therefore
\[
                        \pi_p=\theta_p+(1-\theta_p)/(p+1).
\]
These events are independent across primes. On \(N=pq\) with distinct growing primes, the gcd of \(N\) with the common content of the five output entries is proper with probability \(\pi_p+\pi_q-2\pi_p\pi_q=\Theta(1/p+1/q)\). This is an actual, computable factor test for this specific matrix and sampler. For balanced primes its probability is of order \(N^{-1/2}\). In particular a bank of \(L_N[1/4,O(1)]\) fixed rational changes alone has negligible probability of producing a new head readout or a proper content gcd on such inputs once direct matrix certificates have been checked.


## Tail transformations chosen after seeing the vector

On squarefree \(N\), there is also a deterministic statement for the subgroup fixing the two head coordinates. The rational isometry on the tail may now depend arbitrarily on \(V\). Suppose a lifted and primitively rescaled image has integral coordinates and has been verified to satisfy the original equation at least modulo \(N\). Its head pair is rationally proportional to the input head \((a,b)\). If \(b\) and \(B(a,b)\) are both units modulo \(N\), no prime of \(N\) can see a primitive head in the output. Indeed, at \(p\mid N\) the rational proportionality factor is \(p\)-integral since \(b\) is a unit and the output head is integral. A unit factor would leave the binary norm nonzero modulo \(p\), contradicting the output equation. Thus both output head coordinates vanish modulo every \(p\mid N\), hence modulo squarefree \(N\). This argument does not assume any independence of the chosen tail map. It bounds only the final head readout. An algorithm might already discover factors while choosing its map or inspecting its numerical content.

For the exact minimized sampler, on a smooth tail the head is uniform modulo \(p\). The union of \(b=0\) and \(B(a,b)=0\) is the union of three distinct lines, of probability \((3p-2)/p^2\). Adding the singular probability gives an exceptional probability below \(4/p\). Hence the prerequisite for a useful verified head on this adaptive class of transformations occurs with probability at most \(4\sum_{p\mid N}1/p\). If lifts are used, the test that \(b\) and \(B\) are units depends only on the sampled residues. For inputs with repeated primes the argument forces vanishing only modulo their radical and does not exclude a proper gcd at intermediate depth.

The unresolved question is whether a choice correlated with the sampled vector can produce a useful native stratum at the target cost, or whether another operation can supply an independent rank-two isotropic summand modulo \(N^2\). The linear-algebra test and the probability bound above do not decide either question.
