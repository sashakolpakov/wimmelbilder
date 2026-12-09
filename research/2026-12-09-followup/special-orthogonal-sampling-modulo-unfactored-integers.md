# Uniform special orthogonal matrices modulo an unfactored odd integer

Let \(R=\mathbb Z/d\mathbb Z\), where \(d>1\) is odd. Given a symmetric \(r\times r\) matrix \(G\) over \(R\) with unit determinant, one can sample exactly uniformly from
\[
            {\rm SO}(G,R)=\{T:T^tGT=G,\ \det T=1\text{ in }R\}
\]
in expected bit work polynomial in \(r\) and \(\log d\). The output is a matrix in the supplied basis. The construction uses fresh uniform integer tickets to discover a small random subset of the primes of \(d\) at each step. It requires neither a factorization of \(d\) nor a supplied isotropic vector. The same cost bound holds for the pointwise stabilizer of any specified vector of unit norm.

Write \(B(x,y)=x^tGy\) and \(Q(x)=B(x,x)\). One first finds an orthogonal basis with unit diagonal entries. A uniform random vector has unit norm with probability at least
\[
      \prod_{p\mid d}(1-2/p)\ \ge\ \prod_{i=1}^{\omega(d)}
            \frac{2i-1}{2i+1}=\frac1{2\omega(d)+1}.
\]
Indeed, over each odd residue field a nonzero quadratic polynomial in \(s\ge1\) variables has at most \(2p^{s-1}\) zeros, reduction is uniform independently at the different primes, and the \(i\)-th distinct odd prime of \(d\) is at least \(2i+1\). Check the unit condition by gcd.

For a successful \(u\) put \(a=Q(u)\) and \(W=u^\perp\). The decomposition \(R^s=Ru\perp W\) is effective. Lift the coordinate row \(B(u,\cdot)\) to integers and use unimodular column operations to put it in the form \((h,0,\ldots,0)\). Its integer content \(h\) is a unit modulo \(d\), since the row takes \(u\) to \(a\). The last \(s-1\) transformed columns form a free basis of \(W\), and adjoining \(u\) gives a basis of \(R^s\) since its first transformed coordinate is \(a/h\). Reduce entries modulo \(d\) after each change of basis. Iteration gives the diagonal basis, along with its inverse coordinate change. The direct summands and their bases descend under extension of scalars from \(R\) to every \(\mathbb Z/p^j\mathbb Z\) for \(p^j\mid d\), and to every CRT factor used below. Integer normal forms and modular basis arithmetic have polynomial bit cost.

## The unit sphere and its chart

At a stage of rank \(s\ge2\), sample the sphere \(Q(x)=a\), where \(u\) is the first diagonal basis vector of this stage. For any of the rings in use the formula
\[
        x=\frac{a-Q(z)}{a+Q(z)}u+\frac{2a}{a+Q(z)}z,\qquad z\in W       \tag{1}
\]
is a bijection from \(z\) with \(a+Q(z)\) a unit to the sphere points with \(a+B(u,x)\) a unit. Indeed, writing \(x=b u+y,\ y\in W\), one has \(b=B(u,x)/a\) and the inverse is \(z=y/(1+b)\). The probability a uniform \(z\) is accepted on any divisor of \(d\) is at least \(1/(2\omega(d)+1)\) by the same quadratic zero bound, now applied to \(a+Q(z)\). This polynomial is nonzero even at \(z=0\).

To determine which local components need a different chart, use the finite-field counts. At an odd \(p\), let \(F\) be a nondegenerate quadratic form in \(n\ge1\) variables, \(Z(F)=\#\{v:F(v)=0\}\) and \(S(F,b)=\#\{v:F(v)=b\}\) for \(b\ne0\). Write \(\chi\) for the Legendre symbol, with the determinant taken from a Gram matrix of \(F\). The counts are
\[
\begin{array}{c|cc}
 & Z(F)&S(F,b)\\ \hline
n=2m &p^{n-1}+(p-1)\epsilon p^{m-1}&p^{n-1}-\epsilon p^{m-1}\\
n=2m+1&p^{n-1}&p^{n-1}+\epsilon\chi(b)p^m
\end{array}
\qquad \epsilon=\chi((-1)^m\det F).
\]
For instance, diagonalize \(F\) and insert additive character orthogonality for its value. For each nonzero frequency \(z\) the product of the one-variable quadratic sums is \(\chi(z)^n\chi(\det F)\mathcal G^n\), where \(\mathcal G^2=\chi(-1)p\). Summing the remaining frequency yields the two rows. [Lidl and Niederreiter, finite-field quadratic form counts, summarized in Theorem 2.3.2](https://www.cs.engr.uky.edu/~klapper/algebranotes.pdf#page=63)

Over \(\mathbb F_p\), points outside (1) are exactly \(-u+w\) with \(w\in W,\ Q(w)=0\). Their probability in the uniform sphere is \(q_p=Z(W)/S(G,a)\), using the current stage's Gram matrix. Smooth lifting to \(p^j\) gives every mod-\(p\) point exactly \(p^{(j-1)(s-1)}\) lifts, so this is also the probability that the denominator condition for the inverse chart fails at \(p^j\). For the lifting assertion, a coordinate of \(Gx\) is nonzero modulo \(p\) since \(Q(x)=a\) is a unit. At each further digit choose \(s-1\) free uniform digits and solve the single linear equation for the remaining digit, whose coefficient is twice that nonzero coordinate.

There is a convenient uniform majorant
\[
                         q_p\le 1-(1-1/p)^2.                              \tag{2}
\]
For even \(s\), the counts give \(q_p\le1/(p-1)\), which is at most \((2p-1)/p^2\) for \(p\ge3\). For odd \(s\ge3\), put \(X=p^{(s-1)/2}\) and \(\epsilon=\chi((-1)^{(s-1)/2}\det W)\). The sign in the nonzero-value count for \(G,a\) is also \(\epsilon\), since \(G=\langle a\rangle\perp W\). Division gives
\[
                 q_p=\frac{X+\epsilon(p-1)}{p(X+\epsilon)} .
\]
For the minus sign this is at most \(1/p\). For the plus sign it is largest at \(X=p\), where it is \((2p-1)/(p(p+1))\). Both satisfy (2).

## Discovering the exceptional components

Independently generate two uniform integers in \([1,d]\) with their prime factorizations using Kalai's algorithm, and keep just their prime divisors that divide \(d\). For each \(p\mid d\) this proposes \(p\) with probability \(\pi_p=1-(1-1/p)^2\). The proposal indicators are independent across the distinct primes of \(d\), because each ticket is uniform modulo \(d\) and CRT gives independent local residues. For every proposed prime calculate \(q_p\) from the table and retain it with independent probability \(q_p/\pi_p\). This is a rational coin of polynomial bit length, valid by (2). The final local indicators are independent with exactly their desired probabilities. Two tickets suffice even for \(p=3\). [Kalai, *Generating Random Factored Numbers, Easily*](https://link.springer.com/content/pdf/10.1007/s00145-003-0051-5.pdf)

The same two proposals can use ordinary uniform residues. Draw \(U_1,U_2\) independently modulo \(d\), sieve primes through \(\max(16,L^2)\) for \(L=\operatorname{bitlen}(d)\), and test divisibility of each ticket at the small primes dividing \(d\). Remove all their powers from \(d\) to obtain \(d_{\rm rough}\). For each ticket, factor \(g_i=\gcd(U_i,d_{\rm rough})\) by trial division and include its prime divisors. CRT gives the same independent proposal indicators as before. For each \(p^a\parallel d_{\rm rough}\) the probability \(p^j\mid g_i\) is \(p^{-j}\) for \(1\le j\le a\). Independence and summation by tails give \(\mathbb E\sqrt{g_i}\le\prod_{p\mid d_{\rm rough}}(1+1/(\sqrt p-1))\le\exp(2\omega(d)/L)\le e^2\). Each trial division loop therefore has expected polynomial bit cost, including the contribution of a zero ticket. [Uniform-residue tickets and the rough-gcd bound for cyclic neighbors](unfactored-cyclic-lattice-neighbors.md)

For a retained prime, obtain \(p^j\parallel d\) by division and sample a uniform sphere point whose reduction lies outside the chart. One simple procedure at \(p\) uses the diagonal basis. Draw \(s-1\) coordinates uniformly, solve the single square equation for the last, and accept with probability equal to half the number of roots. Upon acceptance choose one of the roots uniformly. Each sphere point has the same preacceptance weight. The success probability is \(S(G,a)/(2p^{s-1})\ge(p-1)/(2p)\) by the table. The unit square test and roots over the known prime have expected polynomial bit cost by prime-field square root algorithms. Repeat this uniform sphere draw until its residue is outside (1), then lift by the uniform-digit rule above. At this prime the conditional expected cost is at most \(\operatorname{poly}(s,\log d)/q_p\). It is incurred with probability exactly \(q_p\), so its unconditional contribution is polynomial. There are at most \(\log_2 d\) distinct primes to charge. No assumption of independence between the rare branch and its cost is needed.

Remove all retained prime powers from \(d\), leaving \(d_0\). On \(d_0>1\) draw a uniform \(z\) in the free complement basis by independent uniform coordinates and reject until \(\gcd(a+Q(z),d_0)=1\). Formula (1) gives a uniform chart point modulo \(d_0\). This one operation samples the simultaneous good components even without their prime labels. CRT this point with the independently acquired bad components. Conditional on the indicator pattern the components now have independent uniform conditional laws. Mixing over that pattern gives exactly the uniform sphere at modulus \(d\).

## Transport and the special orthogonal group

For a vector \(v\) of unit norm denote its reflection by \(R_v(y)=y-2B(y,v)v/Q(v)\). It has determinant \(-1\) by the unit-line splitting. Given the sampled \(x\), we construct a determinant-one matrix \(T_x\) carrying \(u\) to \(x\). Split the modulus into the two coprime factors according to whether \(Q(u+x)\) is a unit locally. This can be done by gcd: take \(g=\gcd(Q(u+x),d)\), \(L=\operatorname{bitlen}(d)\), and \(d_b=\gcd(d,g^L\bmod d)\). The full prime powers at the nonunits occur in \(d_b\), and \(d/d_b\) contains the others. Factors equal to one require no arithmetic.

On the unit part use \(T_x=R_xR_{u+x}\), since \(R_{u+x}(u)=-x\). On \(d_b\) the norm \(Q(u-x)=4a-Q(u+x)\) is a unit. Choose the next unit diagonal basis vector \(v\in W\) and use \(T_x=R_{u-x}R_v\). Here \(R_v\) fixes \(u\) and \(R_{u-x}(u)=x\). Combine the two matrices by CRT. This proves transitivity for \(s\ge2\).

The pointwise stabilizer of \(u\) is \(1\perp{\rm SO}(W,R)\), by the orthogonal decomposition. After drawing the uniform \(x\), sample the latter group independently in rank \(s-1\) and multiply on the left by \(T_x\). All fibers over the orbit have the same cardinality, so the resulting matrix is exactly uniform in rank \(s\). Rank one has \({\rm SO}_1=\{1\}\) and the recursion ends. Conditional on the initially chosen diagonal basis the construction is uniform, hence randomizing that basis preserves the law. There are at most \(r-1\) sphere stages, and all global rejection bounds, local expected costs, modular multiplications and exact coins above are polynomial in the written input. If the input specifies a unit-norm vector to fix pointwise, start directly with its complement basis and the subgroup \(1\perp{\rm SO}(W,R)\).

The setwise stabilizer of a unit line has a stronger sampling consequence. In rank at least two its action on \(Ru\) surjects onto \(\mu_2(R)=\{\lambda:\lambda^2=1\}\). Namely, for any such \(\lambda\) multiply \(u\) and a unit complementary basis vector by \(\lambda\), fixing the rest. The determinant is one. A uniform element of the setwise stabilizer thus produces a uniform \(\lambda=B(u,Tu)/a\). At odd prime powers its signs are independent and fair. If \(d\) has at least two distinct primes, \(\gcd(\lambda-1,d)\) is proper with probability \(1-2^{1-\omega(d)}\). A uniform setwise-stabilizer supplier valid on every input would therefore factor arbitrary odd integers by recursion, primality and perfect-power handling. The construction above acquires the whole special orthogonal group and the pointwise stabilizer.

## A rough-modulus Cayley estimate

There is also a direct approximation when the prime divisors of \(d\) are large compared with \(r\). Choose a uniform \(G\)-skew-adjoint matrix \(A\) by taking \(GA\) uniformly alternating in the supplied basis, and condition on \(I+A\) invertible. The Cayley map \((I-A)(I+A)^{-1}\) is a bijection onto group elements with \(I+T\) invertible. Orthogonality follows from skew-adjointness, and \(\det(I-A)=\det(I+A)\) by transposition and conjugation. The inverse uses \(A=(I-T)(I+T)^{-1}\) and oddness of \(d\).

At a prime \(p\), write \(m=r(r-1)/2\). Of the \(p^m\) skew-adjoint matrices, at least \(p^m(1-r/p)\) pass the denominator test by the polynomial zero bound, since the determinant is one at \(A=0\). The sphere-stabilizer counts above also give \(|{\rm SO}(G,\mathbb F_p)|\le p^m(1+1/p)\). To see this, divide each successive sphere count in rank \(s\) by \(p^{s-1}\). An odd stage \(s=2k+1\) has factor \(1+\epsilon/p^k\) and its even-rank complement has factor \(1-\epsilon/p^k\), by the same determinant sign comparison used in (2). Each such pair has product \(1-p^{-2k}\). An initial even stage contributes at most \(1+p^{-r/2}\); rank one terminates. Consequently the Haar mass missed at \(p\) is at most \(2r/p\) (use the trivial bound if \(r\ge p\)). Smooth sphere lifts and recursion give the same number \(p^{(j-1)m}\) of lifts of every group element from \(p\) to \(p^j\): equivalently lift a chosen matrix digit by digit, where the orthogonality equation prescribes the symmetric part of its next digit and leaves \(m\) skew entries free, and the determinant stays one at odd \(p\). Thus the same missed fraction applies at \(p^j\).

The chart law modulo \(d\) is uniform on its image, with total-variation distance from Haar at most \(\min(1,2r\sum_{p\mid d}1/p)\) by CRT and a union bound. Its own rejection sampler has expected at most two trials when \(r\sum_{p\mid d}1/p\le1/2\). The exact sampler of the preceding sections has polynomial expected cost for every odd \(d\), including those for which this approximation bound is large.

## Regular ordered frames

Let \(1\le k\le r\), and supply a reference frame \(F\in R^{r\times k}\) with unit Gram determinant, writing \(A=F^tGF\). When \(k<r\), draw a uniform \(T\in{\rm SO}(G,R)\) and return the columns of \(TF\) in their given order. This gives the uniform law on all \(Y\in R^{r\times k}\) satisfying \(Y^tGY=A\), in expected polynomial bit work.

For transitivity, diagonalize \(A\) by the unit-norm basis procedure above, obtaining \(P\in{\rm GL}_k(R)\) with \(P^tAP\) diagonal and all diagonal entries units. The corresponding ordered columns of \(FP\) and \(YP\) are orthogonal and have the same unit norms. Once the first \(j\) columns match, work in the free nondegenerate orthogonal complement of those columns, found by the basis procedure above. Both next columns belong to it and its rank \(r-j\) is at least two since \(j<k<r\). The two-reflection transporter in that complement sends the current column to its target and extends by the identity on the previously matched ones. Multiplying these transporters carries \(FP\) to \(YP\), hence \(F\) to \(Y\). Equal orbit-fiber sizes give the asserted law. The pointwise stabilizer of the ordered frame is the identity on its span times the special orthogonal group of its complement.

When \(k=r\), both \(F\) and \(Y\) are invertible, and \(YF^{-1}\) is the unique orthogonal map between them. The relative determinant \(\det(YF^{-1})\in\mu_2(R)\) labels the special orthogonal orbit of \(Y\). Every label occurs by multiplying one unit diagonal basis vector by that label and fixing the others. Thus there are \(2^{\omega(d)}\) full-frame orbits, and the draw \(TF\) is uniform on the one with relative determinant one. All these distributions concern columns over \(R\). An integral lift with prescribed integer Gram matrix requires a separate representation algorithm.

## Recovering a normalized generator from a line projector

Fix \(r\ge2\), a supplied \(u\) and its unit norm \(a\). Draw \(x=Tu\) for uniform \(T\) and retain the self-adjoint idempotent \(P=xx^tG/a\), which projects onto \(Rx\) along \(x^\perp\). Each line so obtained has exactly \(|\mu_2(R)|\) generators of norm \(a\), since they are precisely the vectors \(\lambda x\) with \(\lambda^2=1\). Hence \(P\) is uniform over the projectors onto lines with such a generator. A basis of its image without a norm constraint can be extracted by ordinary Smith form over \(R\), since \(P\) has local rank one at every prime power.

Suppose a procedure receives only \(P\) and the public inputs, and returns any \(y\in\operatorname{im}P\) with \(Q(y)=a\). Keep \(x\) private and use independent randomness for the procedure. Conditional on \(P\) and its returned \(y\), the private \(x\) is uniform on \(\mu_2(R)y\). Thus \(B(x,y)/a\) is a uniform square root of one, even if the procedure always returns the same generator for each projector. The gcd with \(d\) of this scalar minus one gives a proper factor with probability \(1-2^{1-\omega(d)}\). The same probability holds conditional on a verified successful return when the procedure can fail. This reduction needs a single normalized generator of the unmarked line. Sampling the projector itself already has the expected polynomial cost established above.
