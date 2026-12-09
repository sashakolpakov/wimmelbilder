# A certified doubling disagreement with four generators on one elliptic curve

For each product \(N=pq\) of distinct odd primes the following sampler takes expected polynomial bit cost and returns either a proper factor or a smooth elliptic curve with a named point \(P\) which is twice a rational point at exactly one prime of \(N\). It supplies all four rational points of order dividing two and three distinct points on one horizontal line. Two of the points on this line and two named torsion points together generate a subgroup containing the entire 2-primary subgroup of \(E(\mathbb F_p)\times E(\mathbb F_q)\) with probability
\[
 \frac{3}{16}+O(p^{-1/2}+q^{-1/2})
\]
per accepted curve as both primes grow. The cost to produce the curve is independent of recognizing the subgroup event. The discrepancy in doubling is certified on **every** accepted curve, including those outside this subgroup event.

This source changes the family in the [two-horizontal-line count](two-horizontal-lines-local-two-characters.md). The [one-line Jacobi construction](one-horizontal-line-public-jacobi-mark.md) certified membership in the image of a two-isogeny. Here the curve has all its points of order two over the base and the complete condition for doubling is explicit.

## Construction and exact local certificate

First check the finitely many small primes needed below by trial division. Sample \(t\bmod N\) uniformly and set
\[
 a=\frac{-2(t+5)}{(t-3)(t+3)},\qquad
 E:\ y^2=(x+a)(x+4a)(x+1).
\]
Use unit checks on all displayed denominators and on \(a(1-a)(1-4a)(t-5)(t+1)(t+9)(5t+17)\). A proper gcd gives a factor. A zero gate at both primes restarts the draw. Require \((a/N)=-1\), which is computable by the Jacobi algorithm. Set
\[
 P=(0,2a),\qquad Q=((t-5)a/2,2a),\qquad
 T_1=(-a,0),\quad T_2=(-4a,0).
\]
The third abscissa at height \(2a\) is \(2(5t+17)/(t^2-9)\). Indeed after removing the root zero the horizontal equation is \(x^2+(5a+1)x+4a^2+5a=0\), with discriminant \((9a-1)(a-1)=(1+ta)^2\). The unit checks ensure that the cubic is smooth and that the three abscissas are distinct.

For a field of odd characteristic and a split separable cubic with roots \(e_1,e_2,e_3\), the three squareclasses of \(x-e_i\) identify the quotient by doubling. They multiply to one. At \(T_i=(e_i,0)\) the \(i\)th class is \((e_i-e_j)(e_i-e_k)\). If all three radicands are squares then suitable roots with product \(-y\) give a half by the usual halving formula. Applied locally to \(P\), the radicands are \(a,4a,1\). Hence \(P\) has four rational halves where \(a\) is a square and none at the other prime. This proves the claimed discrepancy with only the public Jacobi test. [Bekker and Zarhin, halving with full rational two-torsion](https://arxiv.org/abs/1702.02255)

## Why the four generators can cover both local groups modulo doubling

Use the first two Kummer coordinates at each prime. Replacing \(Q\) in the generator list by \(S=P+Q+T_1\) is an invertible change of columns. Put
\[
 d=\tfrac32 a(t+3)=-3(t+5)/(t-3),\qquad h_1=1-a,\quad h_2=1-4a.
\]
Then \(P\) and \(S\) both have equal first and second squareclasses, with common values \(a\) and \(d\), respectively. To verify this for \(S\), the coordinates of \(Q\) are \((a(t-3)/2,a(t+3)/2)\) and those of \(T_1\) are \((3a(1-a),3a)\). Their componentwise product with \((a,a)\) has both classes equal to \(d\), since \((t-3)(1-a)/(t+3)=((t+1)/(t+3))^2\).

Let \(W\subset\mathbb F_2^4\) be the subspace with equal first and second coordinates at each prime. It has dimension two. The images of \(T_1,T_2\) in the quotient by \(W\) are given by the local quadratic characters of \(h_1,h_2\): multiplication of the two coordinates gives \(1-a\) on \(T_1\) and \(1-4a\) on \(T_2\). Thus full rank is equivalent to both of the following two-by-two matrices having rank two. Rows index \(p,q\) and entries are the local sign bits of their column labels:
\[
                [a,d],\qquad [h_1,h_2].
\]
When rank is four, the quotient of the product group by the generated subgroup has odd order, proving the full 2-primary containment. Conversely that containment implies full rank.

The four functions \(a,d,h_1,h_2\) give independent geometric squareclasses. Over an algebraically closed field of sufficiently large characteristic they generate precisely the squareclasses of
\[
                 t+5,\quad t-3,\quad t+3,\quad t^2+8t+31.
\]
Indeed \(a/d\) gives \(t+3\) up to squares and constants, \(h_1\) gives \((t-3)(t+3)\), \(d\) gives \((t+5)/(t-3)\), and \(h_1h_2\) gives the last quadratic. These polynomials have disjoint simple roots for primes greater than five. By expanding sign indicators and applying the quadratic-character Weil bound to each nonempty product, all sixteen local patterns have mass \(1/16+O(\ell^{-1/2})\), uniformly, including the stated finite exclusions. CRT makes the two raw local draws independent. In particular the probability of an accepted curve per draw is \(1/2+O(p^{-1/2}+q^{-1/2})\). An absolute fixed small-prime cutoff covers the range where the error estimate would give insufficient acceptance.

Condition on the opposite local signs of \(a\). The column of \(a\) then has a single one. The column of \(d\) has probability \(1/2\) of being independent of it. The two columns of the second block are independent of those bits up to the displayed error. A uniform binary two-by-two matrix is invertible in six of sixteen cases. The product \( (1/2)(6/16)=3/16\) gives the claimed conditional probability.

## What can be read modulo the composite

For either two-column block, its Jacobi row is the sum of its two local rows. A zero Jacobi row rules out rank two. Given a nonzero Jacobi row, take its unique nonzero kernel vector \(c\in\mathbb F_2^2\). The product of the corresponding column labels is a unit of positive Jacobi symbol. The block has rank two precisely when that unit is nonsquare at both primes. Indeed the two local rows then agree with value one on \(c\), and their nonzero difference is the Jacobi row. If their common value on \(c\) is zero the rows are dependent.

Consequently one can cheaply reject a singular block when its Jacobi row is zero and construct the two exact quadratic-residuosity tests on the other branch. A negative Jacobi certificate for \(a\) already settles the original local doubling discrepancy. Obtaining a proper divisor from the surviving cases at \(L_N[1/4]\) cost remains open. In particular, the three nonzero globally named torsion points reduce to the same respective labels at both primes.
