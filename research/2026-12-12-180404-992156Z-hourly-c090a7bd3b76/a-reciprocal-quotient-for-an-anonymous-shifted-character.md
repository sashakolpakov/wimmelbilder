# A reciprocal quotient for an anonymous shifted quadratic character

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) be a composite integer with a fixed hidden decomposition into two positive factors greater than one. Either factor may be composite. At an odd prime \(\ell\nmid n\), write \(\chi\) for the Legendre symbol, including \(\chi(0)=0\). The proposed observable at a shift \(a\) is the sign of \((a+p)(a+q)\). There is an exact factor-free sampler when the shift is identified only by its reciprocal pair, the product of the hidden factors is a nonsquare in the field, and zeros of the character receive an independent fair sign. One more bit distinguishes the two members of the pair. Returning that bit on the same draw recovers the hidden decomposition.

## Sampling at a prescribed or random reciprocal pair

The construction also handles a public sign \(\epsilon\in\{1,-1\}\). Put \(d=\epsilon n\bmod\ell\), \(s=p+\epsilon q\bmod\ell\), and require \(\chi(d)=-1\). For a prime \(\ell\equiv3\bmod4\), the public choice \(\epsilon=-\chi(n)\) always works. The ordinary sum \(s=p+q\) is used whenever \(\chi(n)=-1\). Suppose \(a\) is uniform on the nonzero elements of the field and write
\[
 c=a+d/a,\qquad F(a)=(a+p)(a+\epsilon q)=a(c+s).
\]
Define \(Y=\chi(F(a))\) at a nonzero value and use a new independent fair sign if \(F(a)=0\). The division in the definition of \(c\) is public field arithmetic.

Every attainable \(c\) has exactly two preimages, \(a,d/a\). In fact \(c^2-4d\) cannot vanish and the equation \(X^2-cX+d=0\) has a root exactly when \(\chi(c^2-4d)=1\). Both preimages have the same conditional probability and their Legendre symbols have opposite signs. Consequently \(Y\) is fair conditional on **every** attainable \(c\). This includes the fiber where the independent sign fill is used.

To sample at a prescribed \(c\), test the discriminant and return either an empty-fiber indication or a fair sign. To sample \((c,Y)\) without prescribing \(c\), generate a uniform nonzero field element, form its reciprocal-pair coordinate, and attach an independent fair sign. The auxiliary field element is private to this procedure. The work is polynomial in the written bit lengths, including when \(c\) has small probability. These statements also apply to fresh records at adaptively chosen primes or attainable coordinates. Separately, \(\chi(a)\) by itself is fair given the same \(c\). The two fair marginals have a specific dependence.

## The native zero

Without a fill, \(\chi(F(a))=0\) precisely at \(c=-s\). That coordinate is attainable with its two distinct shifts \(-p,-\epsilon q\). At every other coordinate the raw sign is exactly fair. Thus adding a fair sign also to the exceptional coordinate gives joint total variation error exactly \(2/(\ell-1)\) for uniform \(a\), if the intended law has the three labels \(-1,0,1\). At a prescribed exceptional coordinate the error is one. The zero flag without its coordinate is simply Bernoulli of parameter \(2/(\ell-1)\), so it has an exact public sampler.

In contrast, fresh draws with both the true zero flag and \(c\) reveal \(s\) on the first positive flag, in \((\ell-1)/2\) expected draws at that arm. If a claimed flag has no false positives and retains each true zero with probability at least \(\rho>0\) on independent records, the expected count is at most \((\ell-1)/(2\rho)\). Ordinary total variation error at the full zero mass already permits erasing every zero. These are different hypotheses on a supplier.

## An exact ternary label at a prescribed large-prime coordinate

There is an actual unfilled sampler at every prescribed coordinate when \(n=pq\) has two primes \(p\le q\le2p\). Here \(p\) denotes the smaller prime, which fixes the sign convention when \(\epsilon=-1\). For a supplied prime \(\ell\equiv3\bmod4\) coprime to \(n\), its bit cost is
\[
                 O(1+n^{1/4}/\ell)\,\operatorname{poly}(\log n,\log\ell).
\]
First reject an empty fiber. Find the two roots \(u\) of \(X^2+cX+d\) modulo \(\ell\) using the discriminant and its \((\ell+1)/4\)-th power. The exceptional condition is equivalent to \(p\equiv u\bmod\ell\) for one of these roots: substituting \(p\) gives \(p(p+c+\epsilon q)\). For each representative \(0\le u<\ell\) search
\[
   2\le u+\ell x\le\lfloor\sqrt n\rfloor
\]
for a multiple of a native prime. The integer interval for \(x\) has length \(O(1+\sqrt n/\ell)\). Set \(L=\lceil\log_2 n\rceil\), \(\beta=1/2-1/L\), and \(f(X)=X+u\ell^{-1}\pmod n\). The gcd of \(f(x)\) with \(n\) equals that of \(u+\ell x\) with \(n\). We have \(p\ge n^\beta\) and \(n^{\beta^2}\ge n^{1/4}/2\). Cover the interval with translated integer blocks of radius \(\lfloor n^{1/4}/8\rfloor\); handle bounded inputs directly. For each translated monic linear polynomial the small-root theorem lists every root in that radius whose evaluation has gcd at least \(n^\beta\). Clip and verify every candidate. A proper gcd supplies the primes and permits direct resolution. In this balanced range the only positive multiple of a native prime between two and \(\sqrt n\) is \(p\). On a complete miss the raw sign is fair. This also samples \((c,\chi(F(a)))\) at a random coordinate via a fresh public draw of \(c\) before applying the prescribed algorithm. [Cohn–Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2) and [certified balanced linear-window search](https://github.com/sashakolpakov/wimmelbilder/blob/6328000a29a317d2fa1b17361faaa9e90523a3d7/research/2026-12-12-173832-112973Z-hourly-84b749e4f8cf/harmonic-measurements-of-a-triangular-offset-in-a-prescribed-residue-class.md).

Thus primes of size at least \(n^{1/4}\exp(-O(Q))\), \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), allow exact prescribed ternary data at quarter-exponent cost for binary parameters of polynomial bit length. At a random coordinate the mean wait for a zero is still \((\ell-1)/2\). The proved work bound times that wait scales as \(O(\ell+n^{1/4})\) up to bit-polynomial factors. The small-prime receiver below uses a different range.

## What one orientation bit measures

Give a recipient the filled sign and \(b=\chi(a)\) on the same record. Since the members of the reciprocal pair have opposite signs, \(b\) distinguishes them. Conditional on \(c\) the new product has mean
\[
                         \mathbb E[bY\mid c]=\chi(c+s).
\]
Off the exceptional fiber the product equals that character deterministically. At the exception it is fair. This permits recognition of \(s\) using ordinary nonzero observations as well as the exceptional case.

In detail, for a candidate \(t\in\mathbb F_\ell\) score one record by \(bY\,\chi(c+t)\). Under a random coordinate the true candidate has mean \(1-2/(\ell-1)\). For \(t\ne s\) its expectation is
\[
 \frac{1}{\ell-1}\sum_{c\in\mathbb F_\ell}
       (1+\chi(c^2-4d))\chi((c+s)(c+t)).
\]
The first sum in the numerator is \(-1\): on removing \(c=-t\), send \(c\) to \((c+s)/(c+t)\), which visits every value except one. The other term is a quartic character sum with four distinct roots over the algebraic closure. The quadratic factor is irreducible, and the two linear roots are distinct. The multiplicative Weil bound gives an absolute score mean at most \((1+3\sqrt\ell)/(\ell-1)\). [Laigle-Chapuy, Theorem 2.4, citing Lidl and Niederreiter, Theorem 5.41](https://www.sciencedirect.com/science/article/pii/S1071579705000705/pdf#page=3).

In particular for \(\ell\ge263\) the wrong absolute means are below \(1/4\) and the correct mean is above \(0.99\). Even independent draws from a per-arm law within \(1/8\) total variation change each mean by at most \(1/4\), leaving a constant gap. Bounded-variable concentration and a union bound therefore identify the correct candidate at every one of \(K\) such arms using \(O(\log(2K\max\ell/\delta))\) fresh marked records per arm, with failure probability at most \(\delta\). A direct implementation evaluates every candidate.

The varying public sign requires no guessing across primes. Both receivers give
\[
              s^2-2\epsilon n\equiv p^2+q^2\pmod\ell .
\]
Use successive primes congruent to three modulo four starting above 256, first checking for a proper gcd with \(n\). Stop when their product exceeds \(n^2\). The prime number theorem in a fixed progression gives largest prime \(O(1+\log n)\), with an absolute constant covering the finite start. Sieving and all the CRT work are polynomial in the input length. Recover \(H=p^2+q^2<n^2\) as the least nonnegative CRT representative. Taking integer square roots of \(H+2n=(p+q)^2\) and \(H-2n=(p-q)^2\) and checking divisibility verifies the recovered factors. The zero-only and orientation receivers assume their stronger records. The public quotient algorithm supplies the coordinate and the filled marginal. [Prime number theorem for fixed progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2).

The public inverse graph also permits drawing an independent uniform \(u\ne0\) and substituting \(u,d/u\) for the two native residues at a named nonzero shift \(a\). Its mean there equals
\[
  \frac{\chi(a)}{\ell-1}\sum_x\chi\bigl(x(x+a)(x+d/a)\bigr).
\]
Its absolute value is at most \(2\sqrt{\ell}/(\ell-1)\) by the cubic character bound, since \(a^2\ne d\). This computation integrates over all field factorizations of \(d\). The two-orientation identity above concerns the actual hidden factors and retains the numerical coordinate \(c\). An earlier local-totient study uses the same inverse graph for an ensemble conditional on the public product. [Local observations of the product and its possible factor pairs](https://github.com/sashakolpakov/wimmelbilder/blob/c7ad4d6b37a09cf106ba655deb74645a4f4d7b24/research/2026-12-12-114836-487340Z-hourly-0f081af3b38a/agreement-of-local-totient-rules-on-balanced-prime-pairs.md).

## A whole-law improvement at small prime indices

There is a second receiver for the unfilled sign, permitting false flags as well as missed flags. Pick \(K\) primes \(3\bmod4\) in \([X,2X]\), with \(X\ge263\); use all such primes and check native gcds. In a clean record the arm is uniform and \(c\) is random. The fair-filled public sampler has exact distance \(w=K^{-1}\sum_\ell 2/(\ell-1)\) from the joint ternary law. Suppose instead that independent records are available from a single law at distance at most \((1-\eta)w\) from the clean law, for \(0<\eta<1\). The reported prime, coordinate and sign may all be corrupted. A polynomial choice of \(X\) in \(\log n,1/\eta\) then suffices to factor.

To see this, estimate the complete finite distribution to TV error at most \(\eta w/4\) with high constant probability. The alphabet has \(O(KX)\) cells, allowing one extra cell for malformed records. Polynomially many samples suffice by the expected empirical TV bound \(\tfrac12\sqrt{\#\mathrm{cells}/\#\mathrm{samples}}\). Write \(\mu_\ell=2/(K(\ell-1))\). There is one true zero cell per arm, of mass \(\mu_\ell\). Clip each empirical zero-cell mass at that arm's \(\mu_\ell\). Clipping leaves its deficit from the true law unchanged. The retained mass on the true zero cells is at least \(3\eta w/4\), and all claimed zero cells have total mass at most \(2w\). List each \(c\) with retained zero mass at least \(\eta\mu_\ell/4\). Unlisted true cells together have mass below \(\eta w/4\). As \(1/(KX)\le\mu_\ell\le3/(KX)\), at least \(\eta K/6\) arms contain the true coordinate, while the sum of the list lengths is at most \(24K/\eta\).

Replace each listed \(c\) by \(c^2-2\epsilon n\bmod\ell\) to target \(H=p^2+q^2\). Write \(P=\prod\ell\). The product of agreeing primes is at least \(P^{\eta/12}\). For degree \(D=\lceil2304/\eta^2\rceil\) impose \(G(t)=0\bmod\ell\) at all listed entries. The integer coefficient lattice has index at most \(P^{48/\eta}\), by the total list-length bound and \(\log(2X)\le2\log X\). Scale coefficient \(i\) by \((n^2)^i\). The first LLL vector gives a nonzero polynomial whose magnitude throughout the integer interval \([0,n^2]\) is at most
\[
                  (D+1)2^D n^D P^{48/(\eta(D+1))}.
\]
Double \(X\) until this is strictly below \(P^{\eta/12}\), using safe binary bounds for the public test. The coefficient of \(\log P\) on the left is below \(\eta/24\), and \(\log P\asymp X\) for the fixed progression, so the final \(X\) is polynomial in the stated parameters. Since the agreeing product divides \(G(H)\), the latter vanishes over the integers. List the integer roots and verify the factorization by the two square tests above. This imports the existing CRT list method; the signal scale \(w\) and the bound on the combined false and true lists arise from the labelled zeros. The large-prime acquisition does not give this small-prime supply. [Integer-polynomial CRT decoding from corrupted prime-index records](https://github.com/sashakolpakov/wimmelbilder/blob/33db80740ba0158ec7fb7cfae139bacbd8c3171a/research/2026-12-12-174710-016369Z-hourly-7b966769e083/one-passive-bit-for-factoring-with-a-corrupted-prime-index.md).

## Finite checks

A registered exact census enumerated 10,052 shift and fill atoms on 85 arms across six native decompositions, including repeated prime bases. Its 2,513 nonempty and 2,598 empty prescribed coordinates all agreed with the public sampler. It checked the quartic score bound at 5,026 wrong traces. On a 239-bit input the bare-input sampler made 106 random or prescribed calls at 53 primes. With the two stronger interfaces generated separately using known factors, the zero receiver used 14,017 records and the orientation receiver used 16,960. Both reconstructed the same proper divisor from a 484-bit CRT product. The base sampler and these controls use only the Python standard library.

A separately registered Python–FLINT control used the first prime congruent to three modulo four above the 72nd power of two on the same 239-bit input. At the public coordinate given by the shift one, each of the two progression searches covered more than 172 trillion index values; two certified eight-dimensional LLL blocks in total returned a complete miss. An empty fiber required no lattice. A separately planted exceptional coordinate revealed the genuine prime and the exact zero label in two eight-dimensional blocks. No run used direct scalar scans. The known primes served to plant that last coordinate and grade the checks. The finite controls do not simulate contamination for the whole-law reduction.
