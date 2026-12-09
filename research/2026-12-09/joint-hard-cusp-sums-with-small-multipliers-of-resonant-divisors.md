# Joint hard cusp sums with small multipliers of resonant divisors

Let \(M=N-jq/2\). A denominator \(c=dv\) with \(v\mid M\) inherits a periodic character of modulus \(d\). Keeping that character allows a sum over all represented divisors \(v\) at once. This extends the pure-divisor calculation to a numerical range of multipliers \(d\), including those sharing primes with \(v\). [Pure-divisor hard cusp sums](joint-hard-cusp-sums-over-divisors-of-a-resonant-integer.md)

## The sum and its cost

Take integers \(m\ge12,\ q=2^m,\ 0<N\le q/(64m)\), let \(X=\sqrt{q/m}\), \(V=2\pi m/\log 2,\ \lambda=2\pi V/q,\ Q_0=q/2\). Write \(e(z)=\exp(2\pi i z)\), \(e_d(z)=e(z/d)\), and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). Choose a nonzero signed integer \(j\), a factored positive odd \(S\mid |M|\), and an odd \(d\ge1\). The candidate denominators are \(c=dv>1,\ v\mid S\). Optionally impose \((d,M/v)=1\), giving \(v=(c,|M|)\), or impose \((d,S/v)=1\), giving \(v=(c,S)\). Either condition can be decided inside the sum. To require \((c,N)=1\), test \(d\) and disallow positive exponents of \(v\) at primes dividing \(N\).

Let \(H=\operatorname{bitlen}(dS)\), \(b_p=\operatorname{bitlen}(p^{8H})-1\), and \(s(c)=\sum_{p^a\parallel c}a b_p\). Select \(c\) by a specified set of scores in \([0,8H^2]\), optionally with permitted exponents of \(v\) at individual primes. As in the pure-divisor source, \(2^{s(c)/(8H)}\le c\le 2^{s(c)/(8H)+1/8}\) certifies size bounds by integer-power comparisons. One may also use a common larger \(H\), charging its numerical size.

Put \(T=8|j|\). For each reduced \(0\le h<c\), let \(u=\{Q_0h/c\}\). At integer translate \(t\) and panel \(0\le l<T\) keep \(l/T<u\le(l+1)/T\), using the odd integer \(a\) for which \(z=a-qh/c=2t+1-2u\). The normalized summand is \((2e^{\lambda N}/q)e(-Na/q)A((a+iV)/q)\). Its elementary part replaces \(A\) by
\[
 B_c(z)=\tfrac1{24}\left(1-\frac{6iq}{\pi(z+iV)}-\frac{q^2}{c^2(z+iV)^2}\right).
\]
For each integer \(b\ge0\), the elementary sum is computable to absolute error \(2^{-b}\) in deterministic bit work polynomial in \(m,H,b,d,T\) and the written inputs. For \(t=0\), this also prices the **full** sum whenever
\[
 c^2\le X^2/[340(b+m+4)]
 \quad\text{for every selected denominator}.                       \tag{1}
\]
The extension to multiple panels and \(|t|\le Cm\) is given below. [Exact modular expansion](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md)

## The character that survives at the multiplier

Set \(y=[Q_0 h]_c\in\{1,\ldots,c-1\}\), so \(u=y/c\). As \(h\) ranges over units, so does \(y\). The exact decomposition is
\[
 e(-Na/q)=e(-Nz/q)e(-ju)\,
               e_d\!\left(-(M/S)(S/v)\,\overline{Q_0}\,y\right).   \tag{2}
\]
Indeed \(N=jQ_0+M,\ Mh/c=(M/v)h/d\), and \(h\equiv\overline{Q_0}y\bmod d\) since \(d\mid c\). The bar denotes inversion modulo \(d\). At \(d=1\) the character is one. No inverse of \(v\) or \(S\) modulo \(d\) is used.

Write \(x=Tu-l\), \(z=2t+1-2(x+l)/T\). After removing the last character in (2), the elementary summand becomes \(F_0(x)+c^{-2}F_2(x)\), where
\[
 P(x)=\frac{2e^{\lambda N}}{24q}e(-j(x+l)/T)e(-Nz/q),\quad
 F_0=P(x)\left(1-\frac{6iq}{\pi(z+iV)}\right),\qquad
 F_2=-P(x)\frac{q^2}{(z+iV)^2}.
\]
On the complex disk \(|x|\le2\), \(|j|/T=1/8,\ |\operatorname{Im}z|\le4/T\), and \(V\ge8m\) give \(|F_g|\ll q^2\) for both functions. There are at most \((dS)^2\) sites on one panel and translate. Taylor truncation at zero to degree \(n=O(m+H+b+1)\) with a sufficiently large absolute constant controls the total remainder on \(0<x\le1\). Power series arithmetic on the affine exponent and the reciprocal linear factors gives the coefficients at polynomial bit cost, including the elementary constants. [Analytic weight calculation](joint-hard-cusp-sums-over-divisors-of-a-resonant-integer.md#two-common-analytic-weights)

For \(0\le k\le n\) and \(g=0,-2\), compute the exact rational moment of \(c^g x^k\) at each residue of the last phase in (2). Insert \({\bf1}_{(y,c)=1}=\sum_{f\mid(y,c)}\mu(f)\). For squarefree \(f\mid c\), let \(w=c/f\), write \(y=fn'\), and split \(n'=r+d h'\), with \(0\le r<d\). The phase residue is
\[
      -(M/S)(S/v)\,\overline{Q_0}\,f r\pmod d .                  \tag{3}
\]
The index and marked variable range over
\[
 \left\lfloor\frac{lw-Tr}{Td}\right\rfloor<h'\le
 \left\lfloor\frac{(l+1)w-Tr}{Td}\right\rfloor,\qquad
 x=T(r+d h')/w-l .                                               \tag{4}
\]
The zero numerator is excluded by the strict left endpoint. On the last panel \(y=c\) may enter temporarily. Its phase is zero modulo \(d\) for every \(f\mid c\), and its total coefficient is \(\sum_{f\mid c}\mu(f)=0\) since \(c>1\).

At fixed \(r\) and \(w\bmod Td\), the sum of \(x^k\) in (4) is a Laurent polynomial in \(w\) with powers from \(-k\) to \(1\). Expand \(x^k\) and sum each power of \(h'\) by the usual power-sum polynomial at the two affine arguments \((a w-Tr-[a w-Tr]_{Td})/(Td)\), \(a=l,l+1\). The power-sum polynomial can be computed by forward differences at integers of size \(O(k+1)\). Its difference equals the summand at every integer, so a lower endpoint of \(-1\) counts the \(h'=0\) term correctly, including for a constant monomial. Binomial coefficients, factorial denominators, and powers of \(r,l,T,d\) in these calculations have bit lengths polynomial in \(n,\log(Td+1)\).

## Summation on prime powers

For each \(p\mid dS\), write \(\beta_p=\nu_p(d)\), \(E_p=\nu_p(S)\). Choose local indices \(0\le a_p\le E_p\) and \(\delta_p\in\{0,1\}\) with \(\delta_p\le\beta_p+a_p\). The exponents in \(v,c,f,w,S/v\) are respectively \(a_p,\ \beta_p+a_p,\ \delta_p,\ \beta_p+a_p-\delta_p,\ E_p-a_p\). These choices include all shared-prime cases.

For \(-n\le i\le1\), maintain the sum of signed rational weights \(\mu(f)c^g w^i\) indexed by
\[
 s(c),\qquad w\bmod(Td),\qquad f\bmod d,\qquad S/v\bmod d .        \tag{5}
\]
Initialize at score zero and three identity residues with weight one. Add the score \((\beta_p+a_p)b_p\), multiply the residues by the respective prime powers just given, and multiply the old weight by
\[
      (-1)^{\delta_p}p^{(\beta_p+a_p)g+(\beta_p+a_p-\delta_p)i}.
\]
Add entries with identical indices after each prime. At the output discard score zero, disallowed scores and, for the chosen ownership test, the terminal residues for which \((d,(M/S)(S/v))>1\) or \((d,S/v)>1\), respectively. Each test depends only on the stored residue \(S/v\bmod d\). Carry the sign of \(M/S\) in (3).

For each final table entry and \(r=0,\ldots,d-1\), multiply the stored statistic by the Laurent coefficient for power \(i\) from (4) at \(w\bmod Td\). Add this to the moment at phase (3) and sum over \(i\). Every \((c,f)\) enters with the right multiplicity and Möbius sign by unique factorization. For fixed \((c,y)\), every divisor in its coprimality test enters the same phase bucket because \(fr\equiv y\bmod d\). The final moments therefore agree bucket by bucket with the actual unit-numerator sums.

Each table has \(O((H+1)^2 T d^3)\) states. The number of primes and choices per prime are \(O(H+1)\). Every intermediate denominator of a table entry divides \((dS)^{n+2}\), since \(c,w\mid dS\). There are at most \((dS)^2\) pairs and the positive power in each weight is at most \(dS\). Thus exact table arithmetic and the subsequent polynomially many Laurent operations have polynomial bit cost. Each final phase moment is nonnegative, and for fixed \(g,k\) their sum is at most \((dS)^2\) since \(c^g x^k\le1\). Multiply the exact moments by the Taylor coefficients and the corresponding \(d\)-th roots of unity at this stage. Absolute precision \(b+O(m+H+\log(n+2)+\log(d+1))\) in these factors suffices, by the analytic coefficient bound and the total moment bound.

## Full values, ownership and the range of multipliers

For \(t=0\) the exact transformed height is \(Y=qV/[c^2(z^2+V^2)]\ge X^2/(17c^2)\). Under (1), \(Y\ge20(b+m+4)\). The full transformed Fourier tail before normalization is at most \(2q^2 e^{-2\pi Y}\) per site, using \(\sigma_1(n)\le n^2\). There are at most \(q\) sites since \(c\le X\) and \(\sum_{c\le X}c\le q\). The normalization \(2e^{\lambda N}/q=O(1/q)\) yields total error less than \(2^{-b-2}\). Reserving two guard bits in the elementary calculation proves the full-sum claim.

For \(|t|\le Cm\), take \(\gamma_C=8/((2C+1)^2+256)\). Then \(|z|\le(2C+1)m\) gives \(Y\ge\gamma_C X^2/c^2\). The same full calculation applies if \(\gamma_C X^2/c^2\ge20(b+m+4)\) on the selection. Under this condition distinct reduced centers are spaced modulo \(q\) by at least \(q/(cc')>2(2Cm+1)\). At a fixed center the different translates use different odd addresses within a range shorter than \(q\), and the panels are disjoint. Thus an actual disjoint union from these selections also has at most \(q\) addresses. The \(t=0\) condition (1) gives the same disjointness at that translate.

For \(0<|j|\le J\) and odd \(d\le R\), process each desired \((j,d)\) once. To give each denominator a unique representation at fixed \(j\), one may take a common \(S=S_j\) and use \(v=(c,S)\), or use \(v=(c,|M|)\) whenever that divisor is represented. When all odd \(d\le R\) are included, the former choice retains every \(c\) admitting some representation \(c=dv\) with \(v\mid S\) and \(d\le R\), before further score or panel filters. Replacing \(v\) by \((c,S)\) can only decrease \(d\). The latter choice selects exactly those eligible canonical divisors that belong to \(S\), even when \(M/S\) contains additional factors. Selectors following either convention are applied to the assigned representation.

Across two distinct \(j,j'\), a common \(c\) would give
\[
       c/\operatorname{lcm}(d,d')=(c/d,c/d')\mid(j-j')Q_0 .
\]
The left side is odd and at least \(c/R^2\). Hence \(c>2JR^2\) ensures ownership by at most one \((j,d)\). A lower size bound of this sort may be certified on whole score classes. Together with the appropriate height bound this gives a disjoint subset of native addresses. With multiple representations the algorithm also sums occurrences with their multiplicities. For \(P\) panel and translate calls, allocate \(O(\log(P+1))\) guard bits to each elementary approximation. If addresses repeat, the same guard can be included in the height condition before bounding the total full tail. On a fixed selection the dropped Fourier modes have the accuracy certified by its height.

Extracting the odd primes through a numerical \(B\) from \(|M|\) by trial division provides one input-dependent \(S_j\) in polynomial work in \(B\) and the bit length of \(M\). The procedure also accepts any other supplied factored divisor. All \(d\le R\) can be factored by a sieve through \(R\). There are at most \(2JR\) pairs, at most \(8J\) panels per translate and \(O_C(m+1)\) translates in the specified range. With \(H=\operatorname{bitlen}(dS)=O(m+\log(2RJ))\), total deterministic bit work is polynomial in the numerical \(B,J,R,b,m\) and the written selectors. Access to balanced divisors of \(|M|\) containing further unknown primes, and the signed contribution from the remaining native addresses, require additional arithmetic information. [Balanced divisors forced by a large hard-row list](large-hard-cusp-menus-and-balanced-splits-of-neighboring-integers.md)
