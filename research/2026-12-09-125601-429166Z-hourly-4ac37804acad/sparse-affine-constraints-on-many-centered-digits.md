# Sparse affine constraints on many centered digits

Let \(G=\mathbb Z/n\mathbb Z\) for odd \(n>1\), and supply \(r=\omega(n)\le4\). Fix lows \(u_1,\dots,u_d\in G\). Independently draw \(U_i=u_i+n j_i\bmod n^2\) from the squared sign-sum law proportional to \(\left|\sum_{z^2=1\bmod n^2}e_{n^2}(U_i z)\right|^2\), conditional on the indicated lows. Here \(u_i,j_i\) use canonical representatives and \(e_m(v)=\exp(2\pi i v/m)\). Write \(j=(j_1,\dots,j_d)\).

Let the supplied matrix \(A\) give an injection \(G^k\to G^d\). Each row must occur in at least one column. Each column \(v\) has a support \(S_v\) of at most \(\Delta\) rows. Impose the following checkable condition on that column. For all distinct assignments \(\sigma,\tau\in\{0,2,-2\}^{S_v}\), the difference of their sums
\[
              \lambda_v(\sigma)=\sum_{i\in S_v} A_{iv}\sigma_i,\qquad
              \lambda_v(\tau)=\sum_{i\in S_v} A_{iv}\tau_i
\]
is a unit modulo \(n\). The supports are taken after reducing the matrix modulo \(n\).

For every supplied \(b\in G^d\), the probability of \(j\in b+A G^k\) is exactly \(n^{k-d}\). Conditional on this event, the entire transcript of \(h\) adaptive affine interval tests of the coordinates can be sampled exactly. For fixed \(h,\Delta\) the expected bit cost is polynomial in the written input, including \(d,k,\log n\). The conditioning can impose an unbounded number of simultaneous equations. The algorithm charges the construction of the tests, which can depend on the preceding decisions, public inputs and independent public randomness. One may test affine forms of the observed quadratic high digits since each is \([\lfloor u_i^2/n\rfloor+2u_i j_i]_n\). This theorem arose in joint discussion with ROOT and extends the two-digit lag construction. [Slope-three lag](lag-conditioned-affine-tests-of-two-centered-digits.md)

## The conditional density and its coefficients

At every whole prime power \(P=p^e\parallel n\) choose one local sign-difference label \(0,2,-2\). Denote by \(z\in G\) the CRT combination and by \(\widetilde z\bmod n^2\) the combination with the same labels modulo \(P^2\). Write \(a(z)\) for the number of nonzero local labels. Relative to uniform, the density of \(j_i\) is the sum of \(2^{-a(z)}e_{n^2}(u_i\widetilde z)e_n(j_i z)\) over these choices. This is the local expansion of the squared sign sum. [Independent digits at written lows](affine-interval-tests-of-independent-centered-digits.md)

On substituting \(j=b+Ax\), a tuple \(\boldsymbol z\) contributes at \(\xi=A^\mathsf T\boldsymbol z\) with coefficient
\[
 c(\xi)=2^{-\sum_i a(z_i)}
          e_{n^2}\!\left(\sum_i u_i\widetilde z_i+n\sum_i b_i z_i\right).
 \tag{1}
\]
At a given prime every column sum uniquely determines the local labels of its incident rows by unit separation. Every row occurs, so there is at most one tuple at a frequency, and at zero it is the all-zero tuple. The mean of the substituted density on uniform \(x\) is therefore \(c(0)=1\). Injectivity and the uniform probability \(n^{k-d}\) of the affine image give the asserted event probability. The substituted density is already normalized for the conditional \(x\).

To evaluate (1) at a supplied \(\xi\), form \(\gcd(n,\xi_v-\lambda_v(\sigma))\) for all assignments in each column. The gcds within a column are pairwise coprime. If their product equals \(n\), every whole prime power of \(n\) is in exactly one block with a specified row assignment. Decode each row from any one incident column by CRT on these blocks, using their squares for \(\widetilde z_i\). Verify \(A^\mathsf T\boldsymbol z=\xi\) across all columns. Unit separation ensures that this verifies their consistency. Return coefficient zero if the product test or the consistency test fails.

For each \(i\), \(E_i=n/\gcd(n,z_i)\) and its coprime complement have prime counts adding to \(r\). Recognize one and prime powers using primality and exact integer-root tests. If neither side is one or a prime power, both have two distinct primes. This gives \(a(z_i)=\omega(E_i)\). The work per addressed coefficient is polynomial for fixed \(\Delta\), since the dyadic weight in (1) has a denominator of at most \(dr+1\) bits. No enumeration of full tuples is involved. [Arithmetic of the active prime count](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

## The group measured by one leaf

Fix one possible leaf. After substitution its tests have the form \([(Bx)_j+c_j]_n\in I_j\) for \(j=1,\ldots,h\), allowing the complementary cyclic interval for a negative decision. A shorter leaf may be padded with always-true tests. The case \(h=0\) is immediate. Compute a unimodular \(R\) and positive integers \(s_i\) by Smith reduction of \([B\mid nI_h]\), so that
\[
 R(B\mathbb Z^k+n\mathbb Z^h)=\operatorname{diag}(s_i)\mathbb Z^h .
\]
Each \(s_i\mid n\) since the lattice contains \(n\mathbb Z^h\). Set \(m_i=n/s_i\) and \(Y=\prod_{i=1}^h\mathbb Z/m_i\). The coordinates \(y_i=(RBx)_i/s_i\bmod m_i\) give a surjection \(G^k\to Y\) and carry uniform measure to uniform measure. Under positive-sign expansions, the pushforward conditional density has coefficient \(c(B^\mathsf T R^\mathsf T\ell)\) at \(\prod_i e_{m_i}(\ell_i y_i)\). This follows by pulling back the character and applying orthogonality. The dual map is injective by surjectivity, and changing \(\ell_i\) by \(m_i\) does not change its image since \(s_i\) divides row \(i\) of \(RB\). Factors with \(m_i=1\) have one site. The leaf tests now use \([R^{-1}\operatorname{diag}(s_i)y+c]_n\) componentwise. All matrix operations, including the unimodular multipliers, have polynomial bit cost. [Kannan and Bachem, integer normal forms](https://epubs.siam.org/doi/10.1137/0208040)

**There are at most \(3^{\Delta h r}\) nonzero coefficients on \(Y\).** Fix \(p^e\parallel n\). The local image \(W\) of the dual map in \((\mathbb Z/p^e)^k\) is generated by at most \(h\) elements. Its subgroup \(W[p]\) annihilated by \(p\) has dimension at most \(h\) over \(\mathbb F_p\), by the cyclic decomposition of a finite abelian \(p\)-group. It lies in \((p^{e-1}\mathbb Z/p^e)^k\). At most \(h\) coordinate projections together are injective on this vector space restricted to \(W[p]\), by choosing pivot coordinates. They are injective on \(W\) itself, since a nonzero kernel there would contain an element of order \(p\). Each selected coordinate comes from a column of \(A\) and has at most \(3^\Delta\) possible local values in the support of (1). Thus at most \(3^{\Delta h}\) local elements of \(W\) are possible on that support. Multiplying this bound over the primes and using injectivity on the dual of \(Y\) proves the claim. The algorithm uses this bound without computing the primes or pivot coordinates.

## Exact transcript sampling

For the leaf indicator \(H(y)\), its probability equals the sum over \(\ell\in Y\) of the pushforward coefficient times \(\mathbb E_{y\ {\rm uniform}} H(y)\prod_i e_{m_i}(\ell_i y_i)\). To locate significant leaf character sums, set \(v(0)=1\) and \(v(t)=2^{-\lfloor\log_2\|t\|_n\rfloor}\) for \(t\ne0\), with \(\|\cdot\|_n\) least absolute residue. This bounds the absolute normalized Fourier coefficient of any single interval modulo \(n\) by geometric summation. For a box \(D\) of frequencies \(\ell\) in \(Y\), sum the weights \(\prod_{j=1}^h v(t_j)\) over \(t\in G^h\) subject to
\[
 \left[-\sum_j(R^{-1})_{ji}t_j\right]_{m_i}\in D_i
                 \quad (1\le i\le h).
\]
Fourier expansion of the interval indicators proves that the resulting mass at a singleton dominates its absolute leaf character sum. The minus sign comes from averaging a positive-sign character against that expansion. The total mass is at most \(A_h=(1+2L)^h\) for \(L=\lceil\log_2(2n)\rceil\).

Compute each box mass exactly by dyadic subdivision of the \(t_j\) and fixed-dimensional integer-point counts with one quotient for each reduction modulo \(m_i\). There are polynomially many boxes for fixed \(h\). Bisect the coordinate intervals in \(Y\), pruning boxes of mass at most \(\varepsilon\). Each level has at most \(A_h/\varepsilon\) unpruned boxes and the depth is \(O(hL)\). Apply (1) to the listed frequencies. The omitted terms contribute at most \(3^{\Delta h r}\varepsilon\) in absolute value by the support bound and \(|c|\le1\).

At each nonzero retained coefficient, compute the normalized character sum to the required absolute precision using the physical tests on the \(h\) coordinates of \(y\). Introduce quotients for those tests and for \([\sum_i s_i\ell_i y_i]_n\). Taylor approximation of its normalized exponential on \([0,1]\) reduces the sum to fixed-dimensional polynomially weighted lattice counting, dividing by \(|Y|\). Bit length and Taylor degree are polynomial in the written input and precision. This is the same character evaluation as for affine interval tests on equal cyclic moduli, with the \(i\)-th variable now bounded by \(0\le y_i<m_i\). [Fixed-dimensional envelope and character computation](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

At level \(v\ge1\) use \(\varepsilon=2^{-v}/(16\,2^h3^{\Delta h r})\) and evaluate each retained nonzero weighted term with absolute error at most \(\varepsilon\). The error at each cumulative boundary of the at most \(2^h\) ordered leaves is at most \(2^{-v}/8\). Use a single independent uniform fraction throughout, reading \(v+3\) bits and stopping once separated from all boundaries. Ambiguity occurs with probability \(O_h(2^{-v})\). Through \(v=hL\) the cost per level is \(O_{h,\Delta}(2^v\operatorname{poly}(\text{input bits}+v))\), so the expected cost of these levels is polynomial. On the event of ambiguity at \(hL\), scan all \(|Y|\le n^h\) frequencies once per leaf and cache the nonzero coefficients. Its probability \(O_h(n^{-h})\) pays the scan. Afterward the cached sums and the same geometric ambiguity bound pay for all finer numerical evaluations. This proves exact sampling of the path.

## Simultaneous lag constraints and an anchor

Take the first \(k\) rows to be the identity. For additional rows prescribe
\[
        j_{k+v}-\sum_{i\in B_v}w_{vi}j_i=b_v\pmod n
\]
on nonempty blocks \(B_v\) of free indices. The quotient map sends \(j\) to this list of left-hand sides. For disjoint blocks take all \(w_{vi}=3\). Each column meeting an additional row then has weights \(1,3\), and its nine signed sums are the even integers from \(-8\) through \(8\). Differences have no odd prime divisor above seven, so coprimality of \(n\) with \(3\cdot5\cdot7\) suffices. Blocks can each contain many variables.

For overlapping blocks allow each free variable in at most two blocks. On two incidences use weights \(3,9\) in either order. On a single incidence use weight \(3\). The complete three-entry column has weights \(1,3,9\), with 27 distinct even sums from \(-26\) to \(26\) by balanced ternary. Their nonzero differences are twice integers of magnitude at most 26. In particular all primes of \(n\) exceeding 27 suffice, a condition checkable by small trial division. Every prescribed quotient vector has raw probability \(n^{-(d-k)}\) in these examples.

More generally write \(\pi\) for the quotient by \(A G^k\). An independent anchor \(V\) in the quotient, with a supplied exact prior sampler, preserves its entire prior conditional on \(\pi(j)+V=t\) for any specified \(t\), since \(\Pr(\pi(j)=t-v)=n^{k-d}\) for each \(v\). Draw the full anchor once, obtain a representative \(b\) of \(t-V\), and apply the conditional path sampler. In the block examples \(b\) has zero free block and the prescribed lag vector in its remaining coordinates. For general \(A\) the Smith multipliers of \(A\) provide quotient coordinates and representatives. Injectivity gives \(k\) nonzero invariant factors, all units modulo \(n\), so its image becomes the first \(k\) coordinate directions. The anchor prior can depend on the written \(t\). Charge its draw and the test descriptions at their actual costs. The uniform quotient and the returned anchor do not require recovering the hidden prime labels. The polynomial bound concerns a fixed number of decisions on the remaining hidden coordinates.
