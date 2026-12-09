# Short primitive directions for a semiprime involution

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with a supplied rational \(R\ge1\). A matrix constructed from \(n\) has a nonempty set of \(O_R(1)\) projective directions whose heights and image heights are both \(O_R(n^{1/4})\). Every direction in the set gives a factor. We give a deterministic search for all pairs in this set whose primitive representatives have determinant at most \(K\) in absolute value. It costs \(O((1+\sqrt R K)\operatorname{poly}(L))\) bit operations, where \(L\) is the total input bit length. A census quantifies which balanced semiprimes this restriction can reach, including a variant with an integer shear. The involution, Farey test and census were developed in joint discussion of the short relation for reflected binomial failures. [The centered-square relation](a-centered-square-containing-a-reflected-binomial-failure.md)

## Contents and heights

Put \(B=n^{1/4}\), \(Y=\lceil B\rceil\), \(X=\lceil\sqrt{Rn}/Y\rceil\), \(H=32(X+Y+1)\), and \(M=4\lceil\sqrt n/4\rceil\). Integer comparisons give these integers. We assume \(B\ge10^4(1+\sqrt R)\); below this threshold trial division through \(\sqrt n\) costs \(O((1+R)\operatorname{poly}(L))\). A primitive integer column \(v=(x,y)^{\mathsf T}\) has height \(\|v\|_\infty\). Identify \(v\) and \(-v\) when counting directions. Set
\[
     T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},\qquad
     c(v)=\gcd((Tv)_1,(Tv)_2)>0,\qquad F(v)=Tv/c(v).
\]
Then \(T^2=nI\) and \(\det T=-n\). The entries of \(Tv\) generate the same integer ideal as \(x+My,ny\), since \((Tv)_1+M(Tv)_2=ny\). As \(\gcd(x+My,y)=1\), \(c(v)=\gcd(x+My,n)\). The vector \(F(v)\) is primitive, \(c(F(v))=n/c(v)\), and \(F(F(v))=v\).

The matrix row-sum norm satisfies \(\|T\|_\infty\le12B^2\), using \(B^2\le M<B^2+4\). Thus \(\|Tv\|_\infty\ge B^2\|v\|_\infty/12\) by \(T^2=nI\). The threshold ensures \(H<B^2/12\). If both \(v,F(v)\) have height at most \(H\), \(c(v)=1\) is impossible. Applying the same argument to \(F(v)\) rules out \(c(v)=n\). Computing \(c(v)\) therefore splits \(n\).

Such a direction exists. The larger prime \(q\) is coprime to \(M\), since \(M<2q\) and \(M\) is even. The \(Y+1\) distinct residues \(0,M,\ldots,YM\bmod q\) have a positive cyclic gap of length at most \(q/(Y+1)\). Choosing the order and the sign gives \(qk=My+x\), \(1\le y\le Y\), \(0<|x|\le X\). Here \(1\le k\le2Y+1<p\), using \(M>X\), \(M<2q\), the gap less than \(q\), and \(p\ge B^2/\sqrt R\). Dividing by \(\gcd(k,y)\), which also divides \(x\), preserves the bounds. Now \(\gcd(x,y)=\gcd(qk,y)=1\) since \(y<q\), and
\[
              T(x,y)^{\mathsf T}=q(py-Mk,k)^{\mathsf T}.
\]
After division by \(q\) the vector is primitive because \(\gcd(k,y)=1\) and \(k<p\). Its first coordinate is \((n/M-M)k-(p/M)x\), of absolute value at most \(8k+X\) since \(M-n/M<8\). Both heights are within \(H\).

## Size of the full list

For \(r=p,q\), directions with \(r\mid c(v)\) lie in the index-\(r\) lattice \(\Lambda_r=\{(x,y):x+My=0\bmod r\}\). Two distinct primitive projective directions in this lattice have nonzero determinant of absolute value at least \(r\). Inside the height box their Euclidean lengths are at most \(\sqrt2 H\), so their projective angles are separated by at least \(r/(2H^2)\) whenever there are two or more directions. The projective circle has length \(\pi\). The full list has \(O(1+H^2/p+H^2/q)=O_R(1)\) directions.

Given the factors, Gauss-reduce a basis of each \(\Lambda_r\), with first vector of shortest Euclidean length \(\lambda\le2\sqrt r\). Lines obtained by fixing the second basis coefficient are spaced \(r/\lambda\) apart. On the central line only the two signed first basis vectors could be primitive. There are \(O(H\lambda/r)\) noncentral lines meeting the box and \(O(1+H/\lambda)\) lattice sites per line. Linear inequalities on the basis coefficients determine the enumeration ranges. Thus only \(O(1+H^2/r+H/\sqrt r)\) sites need checking. Test primitivity and both heights and remove duplicates. On an unfactored input, outputting even one direction from the full list already splits \(n\).

## Enumeration with a determinant bound

For a direction on the list write \(w=F(v)\) and \(h=\det(v,w)\). The case \(y=0\) has \(c(v)=1\); orient the other directions so \(y>0\). We have
\[
          c(v)h=(x+My)^2-ny^2 .
\]
In particular \(h\ne0\), since \(n\) is not a square. If \(|h|\le K\) for a nonnegative integer \(K\), the separation \(2\sqrt n\) of \(\alpha_\pm=-M\pm\sqrt n\) gives
\[
   \min_{\pm}|x/y-\alpha_\pm|
       \le\frac{|(x/y-\alpha_+)(x/y-\alpha_-)|}{\sqrt n}
       \le\frac{\sqrt R K}{y^2}.
\]
Here \(c(v)\le q\le\sqrt{Rn}\). For each dyadic block \(D\le y<2D\) up to \(H\), enclose each \(\alpha_\pm\) in a rational interval of width at most \(1/D^2\) using a scaled integer square root. Enlarge each side by \(\lceil\sqrt R K\rceil/D^2\). Reduced fractions with positive denominator at most \(2D\) are separated by at least \(1/(4D^2)\), so each interval contains \(O(1+\sqrt R K)\) of them.

Compute a fraction of smallest denominator in the closed rational interval by the Euclidean continued-fraction algorithm on its endpoints. If that denominator exceeds \(2D\), the interval is empty at this order. Otherwise traverse in both directions from this fraction, stopping on leaving the interval. For a reduced \(a/b\) the right neighbor \(e/f\) of order \(2D\) has \(be-af=1\) with \(2D-b<f\le2D\); one modular inverse finds \(f\), taking \(f=2D\) for \(b=1\). The left neighbor follows with sign reversed. Integer translation handles negative intervals. Each operation takes polynomial bit time. [Continued-fraction interval search and Farey neighbors](https://flintlib.org/doc/algorithms/number-theory/continued-fractions.html#the-simplest-fraction-in-an-interval)

For every candidate check the dyadic denominator range, both heights, and \(|\det(v,F(v))|\le K\) exactly. Deduplication gives the restricted list and its count; every member gives a verified factor. The \(O(\log H)\) blocks give the stated cost. No prime components need be supplied.

## Coverage on balanced prime pairs

Let \(p,q\in[U,2U]\) be distinct primes and allow a height bound \(H\le C\sqrt U\) with fixed \(C\). This includes the displayed construction for \(R=2\) and a fixed \(C\). Count inputs with at least one direction of proper content satisfying both height bounds and \(|h|\le K\), for \(1\le K<U/4\). Interchange the prime labels if needed so \(c(v)=q\). For large \(U\), \(0<y\le H<q\). With \(x+My=qk\) one has \(\gcd(k,y)=1\) and
\[
                    h=qk^2-py^2.
\]
Thus \(k\ne0\), \(|k|\le2y\). For fixed \(y,k,h\), \(q\equiv h k^{-2}\bmod y^2\) gives one residue class (unrestricted for \(y=1\)); \(q\) then fixes \(p\). Counting even the nonprime choices gives
\[
         O\!\left(K\sum_{y\le C\sqrt U}y(1+U/y^2)\right)
             =O_C(KU\log U)
\]
ordered pairs, including the constant for interchanging labels. By the prime number theorem there are \(\asymp U^2/(\log U)^2\) distinct balanced prime pairs. The covered fraction is \(O_C(K(\log U)^3/U)\). This includes directions and cutoffs up to \(K\) chosen with knowledge of the full input. For \(K=U^{o(1)}\) this fraction vanishes, although the unrestricted short-height list for the stated construction is always nonempty.

## Integer shears

Keep both original height bounds. For a supplied signed integer \(a\) replace the determinant test by \(|h_a|\le K\), with \(h_a=\det(v,U_a w)\) and \(U_a=\left(\begin{smallmatrix}1&a\\0&1\end{smallmatrix}\right)\). Then
\[
   c(v)h_a=(x+My)^2-a y(x+My)-ny^2 .
\]
The two real roots in the slope \(x/y\) are \(-M+(a\pm\sqrt{a^2+4n})/2\), separated by at least \(2\sqrt n\). The same Farey algorithm therefore gives the same operation bound, including the bit length of \(a\) in \(L\).

For coverage, even allow \(a\) to be any integer selected for the desired direction. As before \(x+My=qk\); thus \(k=(M/q)y+O_C(1/\sqrt U)\) is positive and comparable to \(y\) uniformly for large \(U\). Since \(|h|=|xk-yw_1|\le H(k+y)\) and \(h_a=h-a k y\), an eligible shear satisfies
\[
           |a|=O_C(\sqrt U/y+K/y^2).
\]
For \(t=h_a\) with \(|t|\le K\), including zero, \(q\equiv(t+a k y)k^{-2}\bmod y^2\). Summing all allowed \(a,k,t\) bounds the number of covered ordered pairs by
\[
 O_C\!\left((1+K)\sum_{y\le C\sqrt U}
       y(1+\sqrt U/y+K/y^2)(1+U/y^2)\right)
     =O_C\!\left((1+K)\bigl(U^{3/2}+(1+K)U\bigr)\right).
\]
Consequently for \(K=U^{o(1)}\) the covered fraction is at most \(U^{-1/2+o(1)}\) even with that freedom of choice. This calculation concerns the stated shears and determinant test. The unrestricted projective search still needs an algorithm to locate one of its boundedly many directions.
