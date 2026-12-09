# Fixed-menu admission for quadratic unit remainders

The [target-first quadratic-unit construction](https://github.com/sashakolpakov/wimmelbilder/blob/c23c456c2378be63fa9110a7d727543f26d93b6c/notes/adaptive-quadratic-remainder-source.md) prescribes remainders \(-Y^{2e_i}\) modulo \(Y^2+C_iY-1\), where \(C_i\) lifts an independently sampled square modulo the input integer. Its supplied-parameter completion is exact integer linear algebra, as in the [growing-degree interpolation construction](https://github.com/sashakolpakov/wimmelbilder/blob/c23c456c2378be63fa9110a7d727543f26d93b6c/notes/growing-degree-unit-interpolation.md#4-supplied-parameter-completion-is-integer-linear-algebra). Selection of a tuple passing the modular-value and field conditions remains a separate operation.

For this family, every fixed exponent tuple imposes a nonzero polynomial condition on the public squares. The polynomial is primitive over \(\mathbb Z\), so there is no exceptional prime at which it becomes the zero polynomial. Consequently, a fixed universe of \(\exp(O(Q))\) tuples of degree \(\exp(O(Q))\) has admission probability at most \(N^{-1/2}\exp(O(Q))\) on independent uniform square targets for \(N=pq\), where
\[
 Q=(\log N)^{1/4}(\log\log N)^{3/4}.
\]
Tuple selection within that universe and the integer lifts may depend on all public targets. A bound only on the number of tuples visited in one adaptive run does not give this conclusion. The calculation arose in the shared quadratic-completion discussion.

## The cleared scalar condition

Let \(s\ge1\), let \(C_1,\ldots,C_s\) be independent indeterminates, and set
\[
 k_i(Y)=Y^2+C_iY-1,\qquad H(Y)=\prod_{i=1}^s k_i(Y),
 \qquad
 \Delta_i=\prod_{j\ne i}(C_j-C_i),\qquad
 V=\prod_{i<j}(C_j-C_i).
\]
Empty products are one. Fix integers \(0\le e_i\le E\). Over \(\mathbb Q(C_1,\ldots,C_s)\), let \(A(Y)\) be the unique polynomial of degree below \(2s\) with
\[
                    A(Y)\equiv-Y^{2e_i}\pmod{k_i(Y)}.
\]
We impose neither monicity nor a field-component condition here; those requirements can only restrict admission further.

For every integer \(j\), let \(L_j(C)\) be the value at \(Y=1\) of the degree-below-two remainder of \(Y^j\) modulo \(Y^2+CY-1\). Negative powers are integral because \(Y^{-1}=Y+C\) in this quotient. Since
\[
              H/k_i\equiv\Delta_iY^{s-1}\pmod{k_i},
\]
the rational Chinese remainder formula gives
\[
 A(1)=-\sum_{i=1}^s
        \frac{\prod_{j\ne i}C_j}{\Delta_i}
                       L_{2e_i+1-s}(C_i).
 \tag{1}
\]
Indeed the inverse of \(H/k_i\) modulo \(k_i\) is \(\Delta_i^{-1}Y^{1-s}\), and \((H/k_i)(1)=\prod_{j\ne i}C_j\).

Define
\[
                 P_{\boldsymbol e}(C)
                    =V\left(A(1)-\prod_i C_i\right).
 \tag{2}
\]
Every \(\Delta_i\) divides \(V\) up to sign, so (1) shows that \(P_{\boldsymbol e}\in\mathbb Z[C_1,\ldots,C_s]\).

For \(j\ge1\), the remainder of \(Y^j\) is \(B_{j-1}+B_jY\), where
\[
 B_0=0,\quad B_1=1,\quad B_{j+1}=B_{j-1}-CB_j.
\]
Thus \(L_j\) has degree \(j-1\) and leading coefficient \((-1)^{j-1}\). For \(j=-k\le0\), conjugation \(Y\mapsto-C-Y=-Y^{-1}\) gives degree \(k\) and leading coefficient one; this includes \(L_0=1\). Also \(L_1=1\). Distinct indices of the same parity therefore have distinct degrees. For indices of opposite signs, equality of the degrees would require their sum to be one, which is impossible for equal parity.

Writing \(v=\binom{s}{2}\), formula (1) yields
\[
              \deg P_{\boldsymbol e}
                       \le v+\max(s,2E-s).
 \tag{3}
\]
The remainder degrees are at most \(\max(s-1,2E-s)\). Each cleared CRT term has the same degree contribution \(v\) before that remainder, while the subtracted term \(V\prod_iC_i\) has degree \(v+s\). The bound includes \(s=1\) and \(E=0\).

## Primitivity, including every small prime

First suppose \(e_i\ne e_j\). In (2) specialize \(C_i=C_j=C\), after clearing the denominators. Let \(V_{\mathrm{other}}\) be the Vandermonde product in the remaining variables. Combining the \(i\)- and \(j\)-terms of (1) gives, up to one overall sign,
\[
 \left.P_{\boldsymbol e}\right|_{C_i=C_j=C}
 =
 C\!\left(\prod_{k\ne i,j}C_k\right)
   \left(\prod_{k\ne i,j}(C_k-C)\right)V_{\mathrm{other}}
 \left[L_{2e_i+1-s}(C)-L_{2e_j+1-s}(C)\right].
 \tag{4}
\]
Every other CRT term retains the factor \(C_j-C_i\) from \(V\), and vanishes under this substitution. The subtracted product term does too.

The two indices in brackets have the same parity and differ. Their degrees are distinct, so their difference has leading coefficient \(1\) or \(-1\). All the displayed factors are primitive integer polynomials. Gauss's lemma makes their product primitive and nonzero. Since the content of an integer polynomial divides the content of every integral specialization, \(P_{\boldsymbol e}\) itself is primitive and nonzero. This establishes an uncancelled scalar collision pole in \(A(1)\); poles in the full polynomial \(A(Y)\) alone would not suffice.

If instead all \(e_i=e\), monic division gives
\[
                  -Y^{2e}=Q(Y)H(Y)+A(Y)
        \quad\text{in }\mathbb Z[C_1,\ldots,C_s][Y].
\]
Evaluating at one yields
\[
             A(1)-\prod_iC_i
                 =-1-(Q(1)+1)\prod_iC_i.
 \tag{5}
\]
Its constant coefficient as a polynomial in the \(C_i\) is \(-1\), so it is primitive and nonzero. Multiplication by the primitive polynomial \(V\) preserves that conclusion. This also covers every exponent when \(s=1\). For \(E=0\), explicitly \(A=-1\) and \(P_{\boldsymbol e}=-V(1+\prod_iC_i)\).

We have therefore proved, for every exponent tuple, that \(P_{\boldsymbol e}\) is nonzero modulo **every** prime. There is no coefficient-content exceptional set. Over a small finite field a nonzero polynomial may still vanish at every point of the sampled set; the capped probability bound below allows this.

## Admission on independently sampled square targets

Let \(N=pq\) for distinct odd primes. Draw independent uniform units \(x_i\bmod N\), and expose \(R_i=x_i^2\bmod N\). Choose pairwise distinct positive integer lifts \(C_i\equiv R_i\pmod N\). These lifts may depend on all the public residues.

Suppose an integral polynomial of degree below \(2s\) satisfies the displayed remainders and the required modular value
\[
                         A(1)\equiv\prod_i C_i\pmod N.
\]
Uniqueness identifies it with the rational CRT completion. Multiplying this congruence by the integer \(V(C)\) and using (2) proves
\[
                   P_{\boldsymbol e}(R_1,\ldots,R_s)=0
                             \pmod\ell
             \quad\text{for every prime }\ell\mid N.
 \tag{6}
\]
This necessary condition remains valid when \(V(R)=0\bmod\ell\). No CRT denominator is inverted modulo \(\ell\): the cleared identity is an integer polynomial identity evaluated first at distinct integer lifts.

For a fixed \(\ell\mid N\), the residues \(R_i\bmod\ell\) are independent uniform elements of the \((\ell-1)/2\) nonzero squares. The elementary polynomial zero bound on a Cartesian product, applied to the nonzero reduction of \(P_{\boldsymbol e}\), gives
\[
 \Pr(\text{admission for }\boldsymbol e)
       \le
       \min\!\left(1,\frac{2\deg P_{\boldsymbol e}}{\ell-1}\right).
 \tag{7}
\]
Thus for any fixed possible tuple universe \(\mathcal M\), the probability that any of its tuples is admitted is at most the sum of (7) over \(\boldsymbol e\in\mathcal M\). The chosen tuple may depend arbitrarily on the observed targets. Adaptive choices of the integer lifts do not alter (6).

The universe in this statement must contain **all possible** exponent tuples that the selection rule can choose. Testing at most \(T\) tuples on one run, selected from a larger universe after observing the residues, does not justify a \(T\)-fold union bound. Choices of target subsets or permutations must likewise be included in the fixed universe when they enlarge the possible equations.

One of the two prime factors \(\ell\) is at least \(\sqrt N\). If \(|\mathcal M|=\exp(O(Q))\) and the degrees in (3) are uniformly \(\exp(O(Q))\), the resulting bound is
\[
                         N^{-1/2}\exp(O(Q)).
\]
The large-prime assertion is used here only for semiprimes. This is an admission bound for this completion family. It does not bound separate factor-producing gcd exits, adaptive selection from a larger tuple universe, changed target distributions, or different completion geometries. It supplies no all-input \(L_N[1/4,O(1)]\) factoring algorithm.
