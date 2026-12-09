# One quaternary shell with thirty-six trivial points

For any odd \(n\ge3\), put \(c=(n+1)/2\) and \(H=c^2+n\). Consider the signed, ordered integer points
\[
   \mathcal S_n=\{(z,x_1,x_2,x_3)\in\mathbb Z^4:
                    z^2+n(x_1^2+x_2^2+x_3^2)=H\}.
\]
The Gram matrix is \(\operatorname{diag}(1,n,n,n)\). The primitive point \((c,1,0,0)\) is given explicitly. If \(n\) has at least two distinct prime divisors, then the shell has at least 84 points, at most 36 of which fail to give a proper factor by \(\gcd(2z-1,n)\). Any list of 37 distinct points gives a deterministic split. One uniform draw from either the whole shell or its primitive points gives a split with probability at least \(4/7\). All query and output coordinates have \(O(\log n)\) bits.

## The trivial branches

Since \((c+1)^2=H+2\), every shell point satisfies \(|z|\le c\). Also \(z^2\equiv c^2\bmod n\), so \(2z\) is a square root of one modulo \(n\). At each odd prime power dividing \(n\), it equals either \(+1\) or \(-1\), as \(\gcd(2z-1,2z+1)\mid2\). A proper gcd occurs exactly when these local signs differ. The two constant sign patterns together give \(z\equiv\pm c\bmod n\). Their only lifts in the physical interval are \(z=\pm c,\pm(c-1)\), since \(n=2c-1\).

The pair \(z=\pm c\) has residual squared norm \(1\) in the last three coordinates, with six ordered signed representations per \(z\). The pair \(z=\pm(c-1)\) has residual \(2\), with twelve representations per \(z\). Thus exactly \(2(6+12)=36\) points have a trivial gcd. Every one is primitive. For an odd prime power these are the entire shell.

## The single height works for every mixed root

If \(n\) has at least two distinct prime divisors, CRT gives at least one mixed root of one. Choose the central representative of the corresponding class \(z\bmod n\), with \(|z|\le c-1\). Its negative gives a second, distinct mixed representative. For either one put
\[
            m=(c^2-z^2)/n,\qquad s=(H-z^2)/n=m+1 .
\]
Here \(m\) is an integer. The cases \(m=0,1\) force \(z^2=c^2,(c-1)^2\), respectively, so at a mixed representative \(s>2\). Moreover \(m\) is always \(0\) or \(1\bmod4\). If \(n\equiv1\bmod4\), then \(c\) is odd and \(m\equiv1-z^2\bmod4\). If \(n\equiv3\bmod4\), then \(c\) is even and \(m\equiv z^2\bmod4\). Thus \(s\equiv1,2\bmod4\) in every case. This congruence is the reason for the shift by exactly \(n\).

Legendre's three-square theorem gives a representation of each such \(s\). The signed permutations of any nonzero representation give at least six points. Hence the two mixed representatives already give at least twelve good points and the whole-shell factor probability is at least \(12/(36+12)=1/4\) using only ordinary representability.

The primitive three-square theorem gives a representation with \(\gcd(x_1,x_2,x_3)=1\) whenever \(s\not\equiv0,4,7\bmod8\), which holds here. Its signed-permutation orbit has at least 24 elements. Indeed, a primitive triple supported on one coordinate has norm 1. A primitive triple with just two nonzero coordinates of equal absolute value has norm 2. If all three coordinates have the same nonzero absolute value its primitive norm is 3, excluded by \(s\equiv1,2\bmod4\). Two distinct nonzero absolute values with the third coordinate zero give \(6\cdot4=24\) choices. With all three coordinates nonzero and at least two distinct absolute values there are at least \(3\cdot8=24\). These are primitive points of the quaternary shell as well. At least 48 good primitive points and exactly 36 trivial points therefore give the bound \(48/(48+36)=4/7\) for either law. [Wieser, *Simultaneous equidistribution problems of Linnik type*, Theorem 1.1.2](https://www.research-collection.ethz.ch/server/api/core/bitstreams/5dc8ceab-e1bb-48f5-9019-03cdf8617107/content#page=11)

The bound is attained for \(n=15\): the height is 79, its mixed coordinates are \(z=\pm2\), and their residual is 5. The ternary representations of 5 are precisely the 24 signed permutations of \((2,1,0)\). All 84 shell points are primitive.

## Factorization and the remaining sampling operation

The list guarantee follows from the exact count 36, with each point checkable by substitution and each proper gcd checkable by division. A sampler within total variation distance \(\eta<4/7\) of either uniform law still succeeds with probability at least \(4/7-\eta\). To factor a general integer, remove the power of two, test primality and perfect powers, and query only remaining odd composites. Each has at least two distinct primes. Recurse on verified proper factors and restore all multiplicities. Exact uniform draws take at most \(7/4\) expected independent calls per split. Polynomial overhead and the constant-factor expansion in input bit length preserve a supplied \(L_n[1/4,O(1)]\) time bound.

The related five-square shell uses four completing coordinates and the height \(2n^2+1\). Its reverse reduction with supplied factors uses the four-square divisor formula to sample the weighted root classes. Here the exact whole-shell weight of a physical lift \(z\) is \(r_3((H-z^2)/n)\), the number of signed ordered ternary completions. For the primitive law one must further impose \(\gcd(z,x_1,x_2,x_3)=1\). The existence and orbit bounds above give the forward reductions. An exact reverse sampler would also need to realize the corresponding lift weights and conditional completion laws, or an equivalent joint operation. [Factorization from one scaled five-square shell](semiprime-recovery-2026-12-01/factorization-from-one-scaled-five-square-shell.md)
