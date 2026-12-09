# Factoring a balanced semiprime from subtractively dithered latent high digits

Fix \(B\ge1\) and \(0<\delta<1/2\). Let \(n=pq\) for distinct odd primes \(p<q\le Bp\), \(L=\lceil\log_2(2n)\rceil\), and \(H=\lceil n^\delta\rceil\). Equivalently one may supply an integer width \(H\asymp n^\delta\) with fixed comparison constants. Each independent record has a uniform unit low representative \(u\bmod n\) and a dithered bin of the **latent** modal digit \(j_*(u)\), where \(U_*(u)=u+nj_*(u)\bmod n^2\) is the stationary modal lift. A constant expected number of fixed-size batches recovers a verified factor with \(\operatorname{poly}_{B,\delta}(L)\) additional expected bit work. The actual cost of providing the records is separate. The proof arose in joint discussion of noisy passive modal lifts.

The same argument covers a sampled common latent digit at multiplicity \(m=n^3L\) after the low is drawn uniformly. At a specified unit low its probability of differing from the mode is at most \((n-1)e^{-\pi^2 L}\). The error model below acts on \(j\). Errors in the high digit of \([U^2]_{n^2}\) enter a different modular linear relation. [Doubled-low mode identities](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md) [Coarse observations of the squared word](coarse-observable-digits-of-independent-modal-lifts.md)

## The dither and the integer data

Use least nonnegative representatives \(u,j\in[0,n)\). Independently for each record choose \(v\) uniformly in \(\{0,\ldots,H-1\}\), independent of the word. Report \(v\) and the ordinary integer bin \(K=\lfloor(j+v)/H\rfloor\), without reducing \(j+v\) modulo \(n\). Decode
\[
 \widehat j=HK-v+\lfloor(H-1)/2\rfloor=j+e,\qquad
 e=\lfloor(H-1)/2\rfloor-[j+v]_H .
\]
For every \(j\), the error is uniform on the same consecutive interval of \(H\) integers with \(|e|\le H\). Thus the errors across the batch are independent of one another and of the undithered words. This statement averages over the fresh dithers. The receiver uses \(v\) for the indicated subtraction and then works with the decoded data.

Let \(M\) denote the fixed batch size, chosen below. Write \(r,s\in\mathbb Z^M\) for the coordinatewise least signed representatives of \(2q^{-2}u\bmod p,\ 2p^{-2}u\bmod q\), and \(e\) for the error vector. Under unrestricted uniform lows the entries of the three rows are independent, with lengths \(p,q,H\) of their respective uniform integer intervals. The modal congruences give \(2U_*(u)\equiv q^2 r+p^2 s\bmod n^2\) coordinatewise. From the decoded latent digit form the public signed representative \(h\) of \(2(u+n\widehat j)\bmod n^2\). Then on modal records,
\[
                  h=q^2r+p^2s+c n e,\qquad c=2.                         \tag{1}
\]
This equality is over the integers for sufficiently large \(n\), since every coordinate on the right has absolute value at most \(n(p+q)/2+2nH<n^2/2\). The original bin may straddle the edge of the canonical word interval without affecting the conclusion. We prove the arithmetic argument for \(c=1,2\), so it also handles a source directly adding \(ne\) to the undithered signed data modulo \(n^2\). [Unperturbed integer identity and passive record law](factoring-a-semiprime-from-independent-modal-lifts.md)

## A subspace containing all three row relations

Choose a fixed rational \(\alpha>0\) with \(4\alpha<\delta\) and \(2\alpha+\delta<1/2\), set \(T=\lfloor n^\alpha\rfloor\), and take a fixed integer \(M\ge12\) with \(4(1+\delta)/M<\alpha\). All constants below may depend on these parameters and \(B\). Put \(K_0=\{z\in\mathbb Z^M:r\cdot z=s\cdot z=e\cdot z=0\}\). With probability bounded away from zero as \(n\) grows, all of the following hold.

1. The row matrix scaled by \(1/p,1/q,1/H\), respectively, has smallest singular value at least a fixed \(\kappa>0\).
2. The lattice \(\mathbb Zr+\mathbb Zs+\mathbb Ze\) is primitive, meaning it equals its rational span intersected with \(\mathbb Z^M\).
3. \(K_0\) has \(M-3\) independent vectors of length \(o(T)\), with a bound uniform in \(n\).

For the first condition put the first three normalized columns within \(1/64\) entrywise of \((1/4)I_3\), giving \(\kappa=1/8\). This has positive probability \(\sigma\) uniformly for large \(n\). The resulting minor \(\Delta_0\ne0\) satisfies \(|\Delta_0|=O(nH)\). Conditional on the first three columns, write \(D=\min(p,q,H)=H\) for large \(n\). For each prime \(\ell\), a fixed hyperplane in \(\mathbb F_\ell^3\) has probability at most \(1/\ell+1/D\) for each fresh column, by solving for one coordinate. For \(\ell\le\sqrt D\), sum over at most \(2\ell^2\) hyperplanes and \(M-3\) independent fresh columns. The probability of any rank drop from these primes is bounded by \(2(1+D^{-1/2})^{M-3}\sum_{a\ge2} a^{-(M-5)}<1/4\) for sufficiently large \(n\).

Among the other primes only the \(O(L)\) divisors of \(\Delta_0\) matter. At each, a column lies in any given proper subspace with probability at most \(2/\sqrt D\). If the fresh columns alone fail to reach dimension three, at least \(M-5\) of their steps failed to increase rank while in a proper subspace. A union bound over step subsets gives at most \(2^M(2/\sqrt D)^{M-5}\) per prime. Summation gives \(o(1)\). By Smith normal form, full rank at every prime proves primitivity.

For the last condition, for any nonzero fixed \(z\) at most one value of a chosen coordinate with nonzero coefficient works in each of the three rows when its other coordinates are fixed. Hence \(\Pr(z\in K_0)\le1/(nH)\). The probability of a nonzero vector of length at most \(t=\varepsilon(nH)^{1/M}\) in \(K_0\) is at most \((2\lfloor t\rfloor+1)^M/(nH)\). Choose \(\varepsilon>0\) small enough to make this less than \(\sigma/8\) for large \(n\). On the independent-row event, \(K_0\) has covolume at most \(\|r\wedge s\wedge e\|=O(nH)\), by equality of the covolumes of a primitive lattice and its integral orthogonal complement. Minkowski's second theorem bounds its last successive minimum by \(O(nH/t^{M-4})=O((nH)^{4/M})=o(T)\). This proves the simultaneous probability claim. [Orthogonal lattices and the row-primitivity test](passive-modal-lifts-with-bounded-prime-support.md)

If \(h=0\), discard the batch. Otherwise compute an integral basis of \(h^\perp\cap\mathbb Z^M\), LLL-reduce it at parameter \(3/4\), and let \(j_0\) be the last index whose Gram–Schmidt length is at most \(T\), using zero if none qualifies. Let \(E\) be the rational span of the basis prefix through \(j_0\). It contains every lattice vector of norm at most \(T\), since any vector with last nonzero basis coefficient after that prefix has perpendicular projection of length greater than \(T\). Every prefix basis vector has norm \(O_M(T)\) by the LLL consecutive Gram–Schmidt inequalities and size reduction. On the three good conditions \(E\) contains the rational span of \(K_0\). Compute \(W=E^\perp\cap\mathbb Z^M\).

For any of these prefix vectors \(z\), (1) implies
\[
 r\cdot z=p a,\qquad s\cdot z=-q b,\qquad q a-p b=-c\,e\cdot z ,
 \qquad |a|,|b|=O_M(T),\quad |q a-p b|=O_M(HT).
 \tag{2}
\]
Indeed reduction modulo \(p\) and \(q\) gives the first two divisibilities. Any two such images satisfy \(q|a b'-a'b|=O_M(HT^2)=o(q)\), by eliminating \(p\) between the two approximation inequalities. The integer determinant vanishes. Thus on \(E\) the image of \(z\mapsto(r\cdot z/p,-s\cdot z/q)\) has dimension zero or one. Its kernel there is precisely the span of \(K_0\), by (1). The possible ranks of \(W\) are three and two.

## Rank three

In this case \(W=\mathbb Zr+\mathbb Zs+\mathbb Ze\) by primitivity. Its only shortest vectors are \(e\) and \(-e\). Indeed \(\|e\|=O_M(H)=o(p)\), while a combination with a nonzero integer coefficient of \(r\) or \(s\) has norm at least \(\kappa p\) by the singular-value bound. Recover a shortest vector \(e'\).

Project \(W\) orthogonally off \(e'\) and keep track of lifts. The projected lattice has rank two. The same lower bound \(\kappa p\) holds there for every nonzero vector, because minimizing over a *real* coefficient of \(e\) still gives that bound. The image of \(r\) has length at most \(\sqrt M p/2\). Enumerate all projected vectors within \(\sqrt M/(2\kappa)\) times the projected shortest length and lift each to \(w\in W\). The list includes \(r+t e\) for some integer \(t\). Write \(\operatorname{cont}\) for the nonnegative gcd of all coordinates of an exterior product in the standard integral basis. For this lift
\[
               \operatorname{cont}(h\wedge w\wedge e')=p^2,
\]
by (1) and \(\operatorname{cont}(r\wedge s\wedge e)=1\). Take gcds with \(n\) and accept only a proper factor.

## Rank two

Choose a nonzero image in (2) in the proof, divide by the gcd of its two entries, and change both signs if needed. This gives coprime positive \(a,b=O_M(T)\). Positivity holds since \(HT=o(p)\), which precludes opposite signs or a single zero in any nonzero pair. Put \(d=qa-pb\), so \(|d|=O_M(HT)=o(\sqrt n)\). All prefix images are rational multiples of \((a,b)\). In the basis \(r,s,e\) of the primitive three-row lattice, \(W\) is exactly the integer plane orthogonal to
\[
                (cpa,-cqb,-d).
\]
Indeed membership already forces a row combination, and (2) shows that this one further equation suffices. Since \(a,b<p\) for large \(n\), \(\gcd(pa,qb)=1\). The content of the plane normal is \(g=\gcd(c,d)\).

The plane in coefficient coordinates has covolume \(\|(cpa,-cqb,-d)\|/g\ge p\). The embedding into physical coordinates first scales axes by \(p,q,H\), then applies the transpose of the normalized row matrix. It multiplies every two-dimensional area by at least \(pH\kappa^2\), by the two smallest singular values. Hence the physical covolume of \(W\) is at least \(\kappa^2p^2H\gg_B nH\).

The primitive vector
\[
                       w=b^2 r+a^2 s-cab e
\]
lies in \(W\), since \(pab^2- qba^2+abd=0\), and its first two coefficients are coprime. It has \(\|w\|^2=O_{M,B}(nT^4)=o(nH)\). Any vector independent of \(w\) gives with it an area at least the covolume, so is strictly longer than \(w\). Thus a shortest-vector computation returns \(w\) up to sign without finding \(a,b\).

Let \(J=qa+pb>0\). In coefficient coordinates the minors of \(h,w\) are \(dJ,-cq bJ,-cp aJ\), up to the order of coordinates. Primitivity of the three-row lattice preserves their content in the ambient coordinates, since its basis extends to an integral basis of \(\mathbb Z^M\). Therefore \(\operatorname{cont}(h\wedge w)=gJ\). Try division by each positive divisor of \(c\), keeping integral results \(J'\). For the correct result,
\[
               [J'^2]_{4n}=d^2,\qquad J\pm |d|\in\{2qa,2pb\}.
\]
Here \(J^2-d^2=4nab\), and \(d^2<4n\). When the residue is a square, test the gcds of \(J'\pm\sqrt{[J'^2]_{4n}}\) with \(n\). At the correct \(J'\) both are proper because \(a,b<p<q\) and \(n\) is odd. Trying both possible contents when \(c=2\) handles the parity of the doubled latent digit.

## Work and record laws

In other ranks discard the batch. All basis computations take polynomial bit work for fixed \(M\), including on malformed data. For a shortest vector in rank at most three, enumerate through the length of the first LLL vector. Each Gram–Schmidt length is at least a fixed rank-dependent multiple of the true shortest length, and the first vector is at most a fixed multiple of it. Backward coefficient enumeration therefore takes boundedly many nodes, also in a fixed enlargement of that ball. In rank three the shortest vector found is primitive in \(W\) even on an unsuccessful batch. Complete it to a basis by integer normal forms and project the other two basis elements. Multiplication by \(\|e'\|^2\) clears all projection denominators and tracking basis operations gives the lifts. These procedures bound the work in both branches for every record tuple. Integer coordinates and transformation matrices have polynomial bit lengths.

The proof under unrestricted uniform lows gives a constant success probability for sufficiently large balanced inputs. Replacing those lows by uniform units costs at most \(M(1/p+1/q)=o(1)\) in total variation. For a sampled common latent digit, subtract the further \(M(n-1)e^{-\pi^2L}\) probability of a nonmodal record. Each verified split is correct on every path. Independent restarts give the stated expected bound, with bounded small inputs handled by trial division. The conclusion uses genuinely independent interval-uniform errors, obtained here by subtractive dithering of the latent bins. A deterministic coarse rounding error at the same width does not meet that hypothesis.
