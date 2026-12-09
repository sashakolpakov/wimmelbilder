# Counting factor pairs with moments of the integer product error

On a rectangle of positive integers let \(r=XY-N\). A legal word is one physical pair of binary operands in the rectangle, satisfying the supplied individual bit pins and \(b\) binary affine equations on the combined word. Put \(L\) equal to a bit-length bound on the operands and \(N\), and use proper factor ranges when seeking a divisor. This domain admits exact joint power moments of arbitrarily specified finite order. They give an arithmetic version of the [prefix error budget](../morerumor/PHYSICAL_TENSOR_ERROR_WINDOWS.md). The price depends on the measured error of a polynomial. We also give true factor rows on which the required degree or error is large.

## Acquiring the moments

Write the affine equations as \(A x+B y=c\) on the bit vectors. Redundant rows may first be removed, with inconsistencies checked. For a binary character \(\lambda\in\mathbf F_2^b\), compute the vectors
\[
 U_i(\lambda)=\sum_{x\ {\rm allowed}}(-1)^{\lambda\cdot A x}X^i,\qquad
 V_i(\lambda)=\sum_{y\ {\rm allowed}}(-1)^{\lambda\cdot B y}Y^i.
\]
Here each individual operand has just its own interval and literal pins. For an interval, process the binary digits from the high end, retaining the comparisons to the two endpoints and the signed sums of powers of its prefix value. On appending the bit \(e\), replace each power of a prefix value \(z\) by the binomial expansion of \((2z+e)^i\), multiply by the character sign for that digit, and sum the allowed transitions. The zeroth power counts the signed words, including the initially empty prefix. The product moment of order \(j\) is
\[
 M_j=2^{-b}\sum_\lambda(-1)^{\lambda\cdot c}
      \sum_{i=0}^j {j\choose i}(-N)^{j-i}U_i(\lambda)V_i(\lambda).
\]
This identity follows by character orthogonality on the actual joint equations. All integer summands and partial sums for \(j\le D\) have \(O((D+1)(L+1)+b)\) bits up to constant factors. Exact division by \(2^b\) gives the integer answer. Through order \(D\) the bit cost is \(2^b\operatorname{poly}(D+1,L,b)\). Extra physical prefix pins leave the same algorithm and price. A constraint \(XY\equiv N\bmod H\) on the starting rectangle would require separate acquisition.

## An optimized error budget

Choose a real polynomial \(q\) of degree at most \(d\), with \(q(0)=1\), to minimize
\[
             \Delta=\sum_{\rm legal\ words} r^2 q(r)^2.
\]
The moments through \(2d+2\) give every entry of this rational least-squares problem. The coefficients are found by the normal equations. Consistency also holds for a singular matrix since a vector in its nullspace represents a direction zero on all weighted sample rows. Gaussian elimination supplies a rational minimizer of polynomial bit length in the sizes of the moment matrix entries and \(d+1\), by bounds on minors. All sums used below remain rational and charge this bit length.

On any prefix \(C\) of the combined physical word, keep the **same** root polynomial. Compute its two moment sums
\[
      \sum_C (1-r^2)q(r)^2 \ \le\ \#\{(X,Y)\in C:XY=N\}\
             \le\ \sum_C q(r)^2 .
\]
At zero both terms equal one. At any other integer \(r\), the lower summand is nonpositive and the upper one nonnegative. The difference of endpoints is exactly the nonnegative \(\Delta_C=\sum_C r^2q(r)^2\). If \(\Delta_C<1\), the closed interval contains precisely one integer. Otherwise subdivide, testing completed physical pairs by multiplication. All prefix moments are reacquired by the digit procedure. Since budgets sum over children, at most \(\lfloor\Delta\rfloor\) nodes per depth have budget at least one. For a tree of depth at most \(2L\), an exact root count takes at most \(1+4L\lfloor\Delta\rfloor\) prefix evaluations. Counting along a successful prefix descent adds at most a polynomial factor in \(L\). Exact multiplication verifies the final witness.

The total cost is bounded by \(2^b\operatorname{poly}(d+1,L,b)(1+\Delta)\). The degree and bit widths, together with the actual root budget, are paid. Capped trials can reject a large measured budget immediately. With proper factor ranges take \(L=\operatorname{bitlen}N\). Then this method has the quarter-exponent price if \(b+\log(d+1)+\log(1+\Delta)=O(Q_N)\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), and the input constraints and search for a good, nonempty rectangle fit the same budget.

## A degree bound on a genuine row

Suppose the legal pairs at a fixed \(X=x_0>0\) include \(n\ge2\) consecutive members of an arithmetic progression of cofactor choices of positive step \(s\), and one of these \(n\) legal choices equals the true cofactor \(N/x_0\). If \(\Delta\le(sx_0)^2/16\), then \(|q(r)|\le1/4\) at each other site, because \(|r|\ge sx_0\) there. At the true site \(q=1\). Rescale the progression to \(0,\ldots,n-1\), let \(M\) denote the maximum absolute value on the full real interval of the resulting polynomial, and put \(u=d^2/(n-1)\). Its derivative has supremum at most \(2uM\) by Markov's inequality. Except for the true site all grid values have absolute value at most \(1/4\), and that site has an adjacent grid neighbor. Thus the supremum of the derivative is at least \(3/4\). Every real point is within \(1/2\) of an integer site, so \(M\le1+uM\). For \(u<1\) this yields \(3/4\le2u/(1-u)\); for \(u\ge1\) the bound below holds immediately. [Markov's inequality, equation (1.1)](https://www.damtp.cam.ac.uk/user/na/people/Alexei/papers/markov.pdf#page=1)
\[
                         d^2\ge 3(n-1)/11 .
\]
For example, the two raw exact-length odd operand intervals for a balanced semiprime of large bit length give a true row with \(x_0=N^{\Omega(1)}\), \(s=2\) and \(n=N^{\Omega(1)}\). In that representation a degree and budget both bounded by \(\exp(O(Q_N))\) violate this inequality for large \(N\). Additional restrictions can break the long progression. The estimate concerns the root budget of this polynomial certificate. Aggregate cancellation, another basis, a sparse set of badly estimated prefixes, and search stopping on its first verified witness have separate costs.

## Exact counting when there are few residual values

For the positive counting measure on the legal words write \(D_0\) for the number of distinct residuals with positive mass. \(M_0=0\) settles an empty domain. Otherwise the Hankel matrix \((M_{i+j})_{0\le i,j\le t}\) has rank \(\min(t+1,D_0)\) by its Vandermonde factorization with positive weights. Singularity therefore certifies \(D_0\le t\). The least-degree monic kernel polynomial \(p\) vanishes on all the residuals by \(\sum p(r)^2=0\) and equals their product of monic linear factors. If \(p(0)\ne0\), the zero count is zero. Otherwise the polynomial \(p(z)/(z p'(0))\) evaluates to the zero indicator on the support, so its moment sum returns the exact count. This test is fully priced by the same moment and rational arithmetic bounds, and \(D_0\) cannot grow on a prefix.

On the stated raw interface, a small \(D_0\) also has a direct enumeration algorithm. The shared checks partition the feasible pairs into at most \(2^b\) products of two syndrome classes. In each nonempty product, fixing either positive operand gives distinct residuals as the other varies. Hence both classes there have at most \(D_0\) members. A digit count by syndrome finds the inhabited matched classes, and prefix counts list one operand per distinct word to test its exact cofactor. The small-support result explains what a measured moment rank certifies without assuming that the admissible product values can be supplied in advance. Neither proposition bounds that rank on arbitrary inputs.
