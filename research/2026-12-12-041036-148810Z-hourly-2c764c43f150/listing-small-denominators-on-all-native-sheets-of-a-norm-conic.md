# Listing small denominators on all native sheets of a norm conic

Let \(N>1\) be an odd nonsquare and \(C\ge1\) an odd positive squarefree integer coprime to \(N\). Let \(\kappa=1\) or \(-1\). Given \(D\ge1\), consider the primitive projective solutions of
\[
                    a^2-\kappa N b^2=C d^2,\qquad 1\le d\le D.                 \tag{1}
\]
We orient a primitive triple by \(d>0\), so both signs of \((a,b)\) are allowed. For \(\kappa=1\) also supply a bit-height bound \(|a|,|b|\le 2^B\), charging work polynomial in \(B\). For \(\kappa=-1\) equation (1) bounds the coordinates by itself.

**Listing theorem.** Given one auxiliary root \(v^2=\kappa N\pmod C\), every solution satisfying \(a=vb\pmod C\) can be listed in
\[
                   (1+D^2/\sqrt N)\;\operatorname{poly}(S)
\]
bit operations, where \(S\) includes the binary lengths of \(N,C,D,v\) and, in the real case, the numerical bit-height allowance \(B+1\). For \(C=1\) use the entire integer lattice. If the prime factorization of \(C\) is given, all auxiliary roots can be processed with at most \(2^{\omega(C)}\) times this cost and expected polynomial bit cost for the prime-field square roots. No square root of \(C\) modulo \(N\) is needed for the search.

In particular, at \(D=N^{1/4}\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log(3N))^{3/4}\), a written bank of size \(\exp(O(Q_N))\) still fits the requested budget provided its total auxiliary-root count and every charged input size fit that budget. Every solution with invertible \(d\) yields the root \(a/d\) of \(C\) modulo \(N\). Given one reference root \(h\), the two gcds with \(h\pm a/d\) test all such solutions for a factor. A nonunit \(d\) is checked directly. For squarefree \(N\), a prime dividing both \(d\) and \(N\) would divide \(a\) and then \(b\), contrary to primitivity. The listing is independent of whether any returned root lies outside the two reference signs.

## The two-dimensional count

For a primitive triple satisfying (1), \(\gcd(a,b)=1\). Indeed, if a prime divides both coordinates, its square divides \(Cd^2\); squarefreeness of \(C\) forces it to divide \(d\). Reduction at the primes of \(C\) then shows \(\gcd(b,C)=1\). Thus each solution belongs to the lattice
\[
                 \Lambda_v=\{(a,b)\in\mathbb Z^2:a\equiv vb\pmod C\}
\]
at exactly one auxiliary root. This lattice has index \(C\). For every coprime candidate pair, test whether \((a^2-\kappa N b^2)/C\) is a positive integer square and whether its integer root meets the bound. These are exact bit operations.

We use the following planar observation. Given a lattice and a positive definite rational metric, Gauss reduce a basis \(u,w\). In that metric put \(l=\|u\|\) and let \(h\) be the distance between the lines \(jw+\mathbb R u\) for consecutive integers \(j\). Then \(h\ge \sqrt3\,l/2\) and \(hl\) is the metric covolume. A centered disk of radius \(R\) meets at most \(2R/h\) noncentral lines. On each such line an interval of length at most \(2R\) allows at most \(1+2R/l\) tests. When any noncentral line occurs, \(R\ge h\ge\sqrt3\,l/2\). On the central line only \(u,-u\) can be ambient primitive. Thus all ambient-primitive vectors in the disk can be found with \(O(1+R^2/(hl))\) candidate tests. Integer bounds on the line coefficients follow by rounding the endpoints of quadratic inequalities. The basis reduction and rounding take polynomial bit cost in the rational descriptions.

For \(\kappa=-1\) use the disk \(a^2+Nb^2\le CD^2\). Its lattice covolume in this metric is \(C\sqrt N\), proving the stated count. It is essential to skip multiples on the central line. The same bound need not hold for the number of all lattice points.

For \(\kappa=1\) the product of the two real embeddings is \(Cd^2>0\). Choose either sign of \(b\) in the definitions of the embeddings so that \(u=a\pm\sqrt N b\) is the one of greater absolute value; retain the original pair in \(\Lambda_v\). Write \(w=a\mp\sqrt N b\). Then \(1\le |u|\le2^B(1+\sqrt N)\). For \(2^j\le |u|\le2^{j+1}\) enclose all candidates in
\[
                   |u|\le2^{j+1},\qquad |w|\le CD^2 2^{-j}.
\]
There are \(O(B+\log(2N))\) levels, counting both choices of embedding. To use rational metrics, set \(J=B+\lceil\log_2(2N)\rceil+2\). Choose a positive rational \(s\) with \(|s-\sqrt N|\le2^{-B-J-4}\). Integer square rooting gives such an approximation. On the admitted inputs this substitution displaces either embedding by at most \(2^{-J-4}\). Double each width of the rectangle and use \(s\) in place of \(\sqrt N\); the result covers the level. Divide each new coordinate by its respective width and enclose the square in the centered disk of radius \(\sqrt 2\). The linear change of variables before rescaling has absolute determinant \(2s\); the product of the doubled widths is \(8CD^2\). The scaled lattice therefore has covolume comparable to \(\sqrt N/D^2\), uniformly in the level. Apply the planar count, check (1) and the exact height bound in the original coordinates, and suppress duplicate pairs. This finishes the proof without a regulator calculation. For unbounded real Pell orbits the stated finite listing does not apply.

## What this tests on a prime rectangle

For each vertical pair of helper primes \(L,U\), set \(C=LU\). For the crossed conic take the product of the four outer primes. These helpers are squarefree. In each case the two coefficients of the ordinary conic are congruent modulo \(N\), so one of them supplies a reference square root of their product. The signed norm-conic search just proved uses only the auxiliary roots in its lattice. A representation from any other native root within the denominator and height bounds is sought on equal terms. The construction of the actual helper bank and the source of its rational points are described separately. [Prime-rectangle construction](https://github.com/sashakolpakov/wimmelbilder/blob/fd2b5e513e5f3889dc8b00caa2e9347f904f834a/research/2026-12-12-034144-513875Z-hourly-1820f8783c43/prime-rectangles-with-two-square-gaps-for-an-unfactored-modulus.md)

The bound quantifies the remaining arithmetic question. A proof that such a bank contains a native square root outside the two reference signs with denominator at most \(N^{1/4}\exp(O(Q_N))\), within the stated real height when required and with sufficient probability across inputs, would give a factoring step at the same cost. A bound of order \(\sqrt N\) for producing a point on a prescribed native root does not supply that conclusion.

## A finite count of the eligible imaginary ideal classes

For \(\kappa=-1\), take the maximal order of \(K=\mathbb Q(\sqrt{-N})\), set \(\theta=\sqrt{-N}\), and let \(I_v=(C,v+\theta)\) in that order. It has norm \(C\): each prime of the odd squarefree \(C\) is prime to \(2N\), splits, and the designated root chooses exactly one of its two primes. For a listed solution, \(a+b\theta\in I_v\). The integral ideal \(J=(a+b\theta)I_v^{-1}\) then has norm \(d^2\) and class \([I_v]^{-1}\). Quadratic ideal factorization gives at most \(\tau(d^2)\) ideals of norm \(d^2\), including at ramified primes. Thus the number of possible classes \([I_v]\) over *all* such auxiliary inputs admitting a solution in this range is at most
\[
         \sum_{d\le D}\tau(d^2)\le \sum_{d\le D}\tau_3(d)
                    \le D(1+\log D)^2.
\]
The first inequality follows from \(2k+1\le(k+1)(k+2)/2\) on prime powers, and the second by counting triples of positive integers of product at most \(D\). For any distribution on a class subset of size \(H\) with point mass at most \(A/H\), this gives the upper bound \(AD(1+\log D)^2/H\) on the chance of even one representation. Applying it to the actual rectangle bank would require a distribution bound for those specific classes.

## A checked denominator-eight split

We reused the first rectangle in the archived supplementary panel at \(N=4087\) whose three ordinary points have all coordinates invertible. This secondary check was selected to compare with the inherited-certificate calculation on precisely the same rectangle. Its lower middle prime is 269484779 and the upper middle prime is 274781531. We tested the three vertical norm products and the crossed product, first with \(D=\lfloor N^{1/4}\rfloor=7\), then with \(D=14\). The color is \(\kappa=-1\), so no additional coordinate cutoff is needed. [Source census](https://github.com/sashakolpakov/wimmelbilder/tree/494925d6c4a674fb2208e5ecd6433a2a48f85a2f/research/2026-12-12-034420-885038Z-hourly-33b9f171fe9f)

| Channel | All points at 7 | Points exposing a factor at 7 | All points at 14 | Points exposing a factor at 14 |
|---|---:|---:|---:|---:|
| Left | 0 | 0 | 4 | 0 |
| Center | 0 | 0 | 8 | 4 |
| Right | 0 | 0 | 0 | 0 |
| Crossed | 12 | 0 | 24 | 8 |

Each row counts primitive triples with \(d>0\). On the crossed channel,
\[
 (a,b,d)=(-580149680893719943,-1874376258202509,8),\qquad a/d=1904\pmod{4087}.
\]
The reference root is 1111. The two gcds are 61 and 67. On the center channel a denominator of eight gives root 1265 against the reference 260 and the same two factors. The Gauss implementation used the auxiliary prime roots and computed the native factors from the outputs. A separate check solved each positive definite binary representation equation independently with PARI/GP and reproduced the complete coordinate lists byte for byte. This one selected rectangle measures no frequency over inputs or over independently generated rectangles.
