# Simultaneously short units in a near-square parameter interval

Fix \(0<\eta<1/3\). For integers \(A,H\) with \(A^{2/3+\eta}\le H\le A\), let \(m\) be uniform on \((A,A+H]\cap\mathbb Z\), and write \(a=2m\). The probability that both \(d_-=a^2-1\) and \(d_+=a^2+1\) are squarefree equals
\[
  \mathfrak S+o_\eta(1),\qquad
  \mathfrak S=\prod_{p>2}\left(1-\frac{3+\chi_4(p)}{p^2}\right)>0,
\tag{1}
\]
uniformly as \(A\to\infty\). Here \(\chi_4\) is the nonprincipal character modulo four. On this one joint event, the three maximal-order quadratic subfields of \(\mathbb Q(\sqrt{d_-},\sqrt{d_+})\) have the written fundamental units
\[
 a+\sqrt{d_-},\qquad a+\sqrt{d_+},\qquad a^2+\sqrt{a^4-1}.
\tag{2}
\]
Their norms are \(+1,-1,+1\) respectively for \(m\ge2\). The real biquadratic regulator is \(O((\log A)^3)\). Drawing the parameter and writing the field and units takes polynomial bit work. Equation (1) is a probability for that parameter law, including outcomes for which squarefreeness has not been tested.

## Squarefreeness in the same short interval

The three odd integers \(2m-1,2m+1,4m^2+1\) are pairwise coprime. Their product is \(P(m)=16m^4-1\). Thus simultaneous squarefreeness of \(d_-,d_+\) is squarefreeness of \(P(m)\). Modulo an odd prime \(p\), the first two factors have one root each and the last has \(1+\chi_4(p)\) roots. These roots are disjoint and simple, so the number \(\rho(p^2)\) of roots modulo \(p^2\) is \(3+\chi_4(p)\). There is no root modulo two. For squarefree \(d\), multiplicativity gives \(\rho(d^2)\le\tau_4(d)\), with \(\tau_4\) the ordered four-factor divisor function.

Put \(D=\lfloor A^{\eta/2}\rfloor\). Möbius inversion through \(D\) gives
\[
 \sum_{d\le D}\mu(d)\#\{A<m\le A+H:d^2\mid P(m)\}
  =\mathfrak S H+ O\bigl(D\log^3(2D)+H\log^3(2D)/D\bigr).
\]
Each residue contributes \(H/d^2+O(1)\). The divisor sum \(\sum_{d\le D}\tau_4(d)\ll D\log^3(2D)\) follows by bounding the number of possibilities for the fourth factor by \(D\) divided by the product of the first three. The tail of its reciprocal-square sum follows by dyadic summation. The product in (1) converges to a positive limit, since no local factor vanishes and \(\sum_p p^{-2}<\infty\).

For the omitted Möbius terms, every \(d>D\) with \(d^2\mid P(m)\) splits across the three coprime factors. At least one factor contains the square of an integer exceeding \(Z=D^{1/3}\). The number of contributing \(d\) per such \(m\) is at most \(\tau(P(m))\ll_\eta A^{\eta/12}\) by the fixed-exponent divisor bound, since \(P(m)=O(A^4)\). It remains to count parameters with such a large square divisor.

For either linear factor, summing over the odd divisors in \((Z,O(\sqrt A)]\), each with one residue class modulo its square, gives \(O(H/Z+\sqrt A)\). For the quadratic factor and divisors \(Z<d\le A^{2/3}\), each divisor has at most \(2^{\omega(d)}\le\tau(d)\) roots modulo its square. This also holds for composite nonsquarefree divisors by simple lifting at each odd prime power. The corresponding count is \(O(H\log(2Z)/Z+A^{2/3}\log(2A))\).

For a divisor \(d>A^{2/3}\) of the quadratic type, write \(k=(4m^2+1)/d^2\). There are \(O(A^{2/3})\) possible positive integers \(k\), none a square since \(4m^2+1\) is strictly between consecutive squares. Every such pair gives a positive element \(2m+d\sqrt k=2m+\sqrt{4m^2+1}=O(A)\) of norm \(-1\) in the written order \(\mathbb Z[\sqrt k]\). If two such elements for the same \(k\) are distinct and ordered, their ratio is an element \(u+v\sqrt k>1\) of that order with norm \(+1\). The coefficients are integers since the inverse of a norm-minus-one element stays in the order. From the ratio and its reciprocal we get \(u>1\), \(v>0\), hence a ratio greater than two. There are therefore only \(O(\log(2A))\) such elements per \(k\), including nonsquarefree \(k\). This bounds the remaining incidences by \(O(A^{2/3}\log(2A))\).

After multiplying by the divisor bound and dividing by \(H\), the omitted Möbius mass is \(O_\eta((A^{-\eta/12}+A^{-11\eta/12})\log(2A))\). The earlier truncation errors are also \(o_\eta(H)\). This proves (1) with no squarefree numerical test or Pell computation in the parameter draw.

## Units and distinct fields

The explicit units in (2) are the near-square units already used in the [quadratic-subfield calibration note](biquadratic-calibration-and-relative-unit-gate-2026-12-04/near-square-units.md). The new count places their three squarefree radicands in the same parameter interval with positive probability. On the squarefree event, \(d_0=d_-d_+=a^4-1\) is squarefree as well. The three radicands are distinct and greater than one. The fields for distinct qualifying \(m\) are distinct, since the smallest squarefree radicand of the three quadratic subfields equals \(a^2-1\).

Both \(d_-\) and \(d_0\) are congruent to three modulo four, so their maximal orders are \(\mathbb Z[\sqrt d]\). Norm \(-1\) is impossible modulo four there. A positive norm-one unit greater than one has positive integer second coefficient \(b\), and it grows strictly with \(b\) because its first coefficient is \(\sqrt{1+d b^2}\). In both cases (2) has \(b=1\), proving fundamentality.

For \(d_+\), the positive fundamental generator \(\lambda\) has norm \(-1\) because \(a+\sqrt{d_+}\) does. The latter is an odd positive power of \(\lambda\). Writing \(\lambda=(t+b\sqrt{d_+})/2\) in the maximal order gives \(\lambda+\lambda^{-1}=b\sqrt{d_+}\) with integer \(b\ge1\), so \(\lambda>\sqrt{d_+}/2\). For \(m\ge2\), \(d_+>16\), and \(\lambda^3>d_+^{3/2}/8>2\sqrt{d_+}>a+\sqrt{d_+}\). Thus the exponent is one. At \(m=1\) the displayed unit is still a short norm-minus-one unit but is the cube of the fundamental unit of \(\mathbb Q(\sqrt5)\).

In the biquadratic field, the absolute logarithms of each written unit form a vector proportional to the corresponding nontrivial quadratic character of the four real embeddings. The three vectors are independent. Removing any one embedding row, the character matrix has determinant of absolute value four. Hence the subgroup they generate has regulator \(4\prod_{j\in\{-,+,0\}}\log\epsilon_j\), where \(\epsilon_j\) are the units in (2). The full regulator is at most this value. This argument supplies a short independent set and an upper bound for its ambient regulator.

## Comparison with field counts and trace counts

The positive probability in (1) is with respect to \(m\). For example it gives \(\asymp\sqrt X\) distinct squarefree \(d_+\in(X,2X]\) with the other two written units simultaneously, by taking the corresponding parameter window of length comparable to its starting point. Fouvry and Klüners give a larger unweighted dyadic count \(\asymp\sqrt X(\log X)^2\) for distinct fundamental discriminants with logarithmic regulator, using their Proposition 6 for fixed positive \(\alpha_0,\beta_0\). Their count has no simultaneous near-square subfield requirement. Neither count implies a density \(\exp(-O(Q(X)))\) under uniform discriminants at scale \(X\), where \(Q(X)=(\log X)^{1/4}(\log\log X)^{3/4}\). [Fouvry–Klüners, §5.5](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Computeralgebra/Publications-klueners/pell6.pdf#page=24)

An unweighted trace-density theorem at trace cutoff \(e^T\) has a different obstacle. For a fundamental discriminant \(D\in(X,2X]\), let \(\lambda_D>1\) be the least totally positive unit. Its expression \(\lambda_D=(t+b\sqrt D)/2\), \(t^2-Db^2=4\), \(b\ge1\), gives \(\lambda_D>\sqrt D\). Each nonidentity totally positive trace at most \(e^T\) is \(\lambda_D^j+\lambda_D^{-j}\) with \(j\le2T/\log X\). Over all these \(D\) there are only \(O(XT/\log X)\) such traces, even counting pairs of discriminant and trace. When \(T=e^{Q(X)}\), this set has size \(X^{1+o(1)}\), which is smaller than the allowed exceptional count \(e^{(1-\vartheta)T}\) in a power-saving trace-density estimate, for any fixed \(0<\vartheta<1\). The estimate alone permits all of the prescribed discriminant-window traces to be exceptional. Bourgain–Kontorovich's small-regulator construction instead uses squarefree \(D=t^2-4\), restricting \(t\) to scale \(\sqrt X\) for this discriminant window. [Bourgain–Kontorovich, Theorem 1.8 and §7.2](https://ems.press/content/serial-article-files/32202) · [Kontorovich–Zhang, Theorem 1.13](https://arxiv.org/pdf/2201.10955#page=6)

The simultaneous density proved here supplies short units for an explicit auxiliary parameter law. It supplies no multiplicative comparison between that law and the original factoring records, and no retained-root or matching probability. The full \(L_N[1/4]\) goal remains open.
