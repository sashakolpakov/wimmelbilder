# Two shifted copies on the idempotent shell

Alexander Kolpakov — Thanksgiving 2026

Two shifted gcd amplitudes, multiplied at the same residue modulo \(n\), put substantial probability on idempotents that reveal a proper divisor. We give exact samplers for the individual amplitudes, for the prime-power components where the two-copy law departs from the idempotents, and for numerical functions of their shared residue. On \(n=pq\), shifted Ramanujan columns also admit exact sampling of the local endpoint labels. A trimmed single-column mean of absolute accuracy \(1/40\) or appropriate normalized parity measurements recover a factor. Unrestricted shifted Jacobi signs on the two-copy law lead to the quadratic-residuosity decision problem.

Centering the input marks on disjoint supports makes **every** surviving physical residue reveal a proper gcd. For two pairs of endpoints on a semiprime there are exactly eight such residues. Their normalization, the endpoint-tag distribution, and selected symmetric observations can be computed from public data. The results distinguish measurements available from an unfactored input from those whose acquisition would complete a factorization algorithm.

## Gcd amplitudes and idempotents

For \(x\in\mathbb Z/n\mathbb Z\) take \(g_a(x)=\gcd(x-a,n)\), using \(g_a(a)=n\). The intensity on restricting the tensor of the two translates to its diagonal is
\[
 W(x)=g_0(x)^2g_1(x)^2=\gcd(x(x-1),n)^2.
\]
Consecutive integers are coprime. Each of the \(2^{\omega(n)}\) idempotents chooses 0 or 1 on every full prime-power component and has weight \(n^2\). A mixed choice gives a factor by gcd. With at least two prime bases, the mixed roots alone weigh at least \(2n^2\). The unsuccessful sites weigh at most \(2n^2+n-2\), since off the anchors failure requires both gcds to be one. The normalized split probability exceeds \(2n^2/(4n^2+n)\), or \(1-1/(2n+1)\) after deleting the anchors. Primality and perfect-power tests cover the other inputs.

There is also a nonnegative product supported entirely on useful sites. For shifts \(a,b\) with \(\gcd(a-b,n)=1\), put \(H_a(x)=\gcd(x-a,n)-1\). The product \(H_a(x)H_b(x)\) is positive precisely when both gcds exceed one, and then both are proper because the shift difference is a unit. For any modulus with at least two distinct prime bases, assigning one full prime-power component to \(a\) and the others to \(b\) by CRT gives such a site. Thus every draw from a distribution proportional to a positive power of this product supplies a factor.

For \(B(x)=(W(x)/n^2)^k\), each nonroot contributes at most \(4^{-k}\). At \(k=\lceil\log_4(16n)\rceil\) all nonroots together contribute at most \(1/16\). An unnormalized interval sum of \(B\) to absolute error \(1/4\) therefore rounds to the exact idempotent count. Subtract the known anchors and bisect to locate a mixed root in \(O(\log n)\) readings.

For odd \(n>1\), write \(P_k(x)=W(x)^k/\sum_y W(y)^k\), \(k\ge1\). A component \(r^e\parallel n\) is called defective when \(x\) is neither 0 nor 1 modulo \(r^e\). These components can be sampled with their exact residues. Costs for \(P_k\) below are polynomial in the numerical power \(k\), \(\log n\) and the written observable data unless specified otherwise.

### Sampling either shifted input law

Under \(g_a^2\), the cofactor \(D=n/\gcd(x-a,n)\) has weight proportional to \(\varphi(D)/D^2\) on divisors of \(n\). Given \(D\), return \(x=a+(n/D)u\bmod n\) for a uniform unit \(u\bmod D\), using \(x=a\) at \(D=1\).

Draw \(U\) uniformly modulo \(n\) and trial-divide \(\gcd(U,n)\), stripping powers until the residual is one. Each prime \(r\mid n\) is proposed independently with probability \(1/r\). The scan ends by the largest proposed prime, so its expected length is at most \(1+\sum_{r\mid n,\ r\text{ prime}}r/r=1+\omega(n)\). For each proposed \(r\), find \(e=v_r(n)\) by division. The local weights at exponents \(j=0,1,\ldots,e\) are \(1\) and \((1-1/r)r^{-j}\) for \(j>0\). Keep \(r\) with probability \(r(1-r^{-e})/(r+1-r^{-e})\), then sample its positive exponent from those weights. This gives \(D\) factored in expected polynomial bit time. Since \(\sum_{D\mid n}\varphi(D)/D^2\le1+\log n\), accepting with probability \(D^{-2(k-1)}\) also samples \(g_a^{2k}\) at the logarithmic power above.

Independent draws from the two single-copy laws give the product law when conditioned on equality. For \(n=pq\) squarefree the single total is \(\prod_{r\in\{p,q\}}(r^2+r-1)\) and the product total is \(\prod_{r\in\{p,q\}}(2r^2+r-2)\). Their ratio, with the single total squared in the denominator, is of order \(n^{-2}\) on balanced inputs.

## Shifted Ramanujan columns

Let \(n=pq\) for distinct odd primes \(p<q\), \(s=p+q\), and \(\phi=(p-1)(q-1)\). For products of translates \(f_a(X)=(X-a)(X-a-1)\), local zero multiplicities are sums of consecutive margins of the exponent table in CRT coordinates. On an odd cycle their vanishing forces every margin to vanish. Thus the real divisor relation projector \(\Pi\) centers both coordinates. Its column \(C_a=n\Pi\delta_a\) is the shifted Ramanujan sum \(\prod_{r\in\{p,q\}}(r{\bf1}_{x\equiv a\bmod r}-1)\). The elementary rectangles generate the zero-margin lattice. [Bacher, de la Harpe and Nagnibeda, *The lattice of integral flows and the lattice of integral cuts on a finite graph*](https://doi.org/10.24033/bsmf.2303). [Ramanujan, *On certain trigonometrical sums and their applications in the theory of numbers*](https://ramanujan.sirinudi.org/Volumes/published/ram21.pdf).

Consider \(\big|\prod_i C_{a_i}(x)^{m_i}\big|^2\) with positive binary multiplicities and pairwise unit anchor differences. The two local choices are independent. At \(r\), let \(m(z)=m_i\) on anchor \(a_i\) and zero elsewhere. Write \(H=\max m_i\), and let \(t\) anchors attain it. Dividing by the largest local weight gives weight 1 at each maximizer and \((r-1)^{-2d}\) elsewhere, with \(d=H-m(z)\ge1\).

To sample the ordered local labels, propose weight 1 at each maximizer and \((r-1)^{-2}\) at every other residue. The latter group has proposal probability
\[
 \beta_r=\frac{r-t}{t(r-1)^2+r-t}\le1/r.
\]
Use the uniform gcd ticket above and thin each proposed prime with probability \(r\beta_r\) for its first proposal. Otherwise choose a uniform maximizing anchor. On a retained prime propose uniformly among the other residues and accept if the first \(2(d-1)\) independent base-\((r-1)\) digits are zero, stopping at the first nonzero digit. After rejection restart the local proposal. A trial accepts with probability at least \(1-1/r\), and the digit test uses at most two digits in expectation. The ticket identifies each retained prime and its position in \(p<q\). Untouched coordinates require only a uniform maximizing anchor index. This samples the actual anchor index, or a known exceptional residue, at each prime in expected polynomial bit time in the written input.

With one maximizer, correct that public anchor by CRT at the exceptional primes to return the full numerical \(x\). This includes the exact single-column law, whose chance of differing from its anchor modulo \(r\) is \(1/r\). With \(t\ge2\), let \(E_r\le(r-t)/(r-1)^2\le1\) be the total weight outside the maximizers after scaling. All top-anchor gcd tests on a numerical draw fail with probability \((t+E_pE_q)/[(t+E_p)(t+E_q)]\le1/t\), since the coordinates must choose the same maximizer or both miss. For the two anchors 0 and 1, each with power one, the ordered labels report mixed-corner incidence. Rejecting the two public anchors costs at most two trials in expectation.

In one local field the product at shifts 0 and 1, each with power one, is \(-(r-1)\) on those two labels and \(+1\) elsewhere. The local squared mass is therefore \(2(r-1)^2+(r-2)=r(2r-3)\). Each of the four CRT corners has product amplitude \(\phi\). Consequently
\[
 Z=\sum_x |C_0(x)C_1(x)|^2=n(2p-3)(2q-3),\qquad
 \Pr(\text{mixed corner})=2\phi^2/Z .
\]
When both primes grow this probability tends to \(1/2\). The independent-draw equality probability is \(Z/(n\phi)^2\), asymptotic to \(4/n^2\) in that regime.

Define \(w(x)=|C_0(x)C_1(x)|^2\) off the anchors and set \(w(0)=w(1)=0\). Every individual value is obtainable from \(n,x\) by gcd and integer arithmetic. For either translate off its anchor the column value is \(+1\) if the difference is a unit, and \(1-g\) if its gcd is a proper divisor \(g\). The zeroth Fourier coefficient, in mean normalization, is
\[
 \widehat w(0)=\frac1n\sum_x w(x)
       =4n-6s+9-\frac{2(n+1-s)^2}{n}.
\]
The derivative of the displayed polynomial in \(s\) is \(-2+(4-4s)/n<-2\) throughout the admissible range. An estimate of this **one specified mean** with absolute error at most one therefore identifies the unique integer \(s\) by monotone search over \(2\le s\le n\). Recover \(p,q\) from \(T^2-sT+n=0\) and verify both factors. On balanced inputs the mean is of order \(n\). Achieving \(L_n[1/4,O(1)]\) by this reduction still requires the stated absolute precision on the raw mean.

### Selected normalized modes and trimmed means

Keep both anchors and write \(P(x)=|C_0(x)C_1(x)|^2/Z\). Let \(b_j(x)\) be bit \(j\) of the canonical representative \(0\le x<n\), \(L=\lceil\log_2 n\rceil\), and \(h_j(x)=(-1)^{b_j(x)}\). The functions \(h_j\) and \(h_i h_j\) are Walsh characters of the binary representation. A reading here is the normalized expectation under \(P\), a real number in \([-1,1]\).

After trial division through 64 assume \(p,q>64\). In each local component the mass outside \(\{0,1\}\) is \((r-2)/(r(2r-3))<1/(2r)\). Conditioned on the four corners, \(P\) is uniform there. Thus for any sign function the difference in expectation from the uniform corner law is less than \(1/p+1/q\). Given an additional absolute reading error at most \(1/16\), multiplying the result by four and rounding recovers the **exact** sum of the signs at the four roots, since \(4(1/16+1/p+1/q)<1/2\).

Subtract the two known anchor signs. Denote the resulting sums at the mixed roots by \(m_j\) for \(h_j\) and \(m_{ij}\) for \(h_i h_j\). There is a bit \(i\) with \(m_i=0\), as the mixed roots are distinct. Orient them as \(u,v\) with \(h_i(u)=1\). For each \(j\) we then have \(h_j(u)=(m_j+m_{ij})/2\), using \(m_{ii}=2\). This reconstructs every bit of \(u\). At most \(2L-1\) adaptive readings suffice, or all \(L+\binom L2\) signs may be specified in advance. This formulation uses constant absolute precision on normalized observables and no energy measurement. The Walsh indices refer to the canonical residue.

For a single column, the uniform mean with the anchor set to zero is \(\phi-\phi^2/n=u-u^2/n\), where \(u=p+q-1\). Since \(u/n\le7/15\), consecutive admissible integers are separated in this mean by at least \(1/15\). Absolute error \(1/40\) suffices to recover \(u\) and verify the factors. The local labels give exact samples of corner incidence. The trimmed raw means and the Walsh signs of the canonical mixed root require additional information.

## Numerical observations of the shared residue

Write \(d=r^e\parallel n\) for a full prime-power component and \(v=\min(e,v_r(x(x-1)))\). The joint law factors in CRT coordinates. The total unnormalized masses in one component are
\[
 w_0=(r-2)r^{e-1},\quad
 w_v=2(r-1)r^{e-v-1}r^{2kv}\quad(1\le v<e),\quad
 w_e=2d^{2k}.
\]
The top level consists of precisely the two equally weighted residues 0 and 1. Call the component defective if \(v<e\). Its probability \(\delta_r=1-w_e/\sum_v w_v\) is strictly less than \(1/r\). Indeed, at \(k=1\) the sum is \(d[1+2(r+1)(d-1)/r]\), and hence the ratio of lower to top mass is \(1/r-(1+2/r)/(2d)<1/r\). Every lower-to-top term decreases as \(k\) increases.

Apply the uniform gcd ticket from the single-copy sampler. Each prime \(r\) is proposed independently with probability \(1/r\), with its full exponent \(e\) found by division. Keeping the proposal with probability \(r\delta_r\) gives exactly the defect set.

For a kept component choose its lower level in proportion to \(w_v\). At level zero take a uniform residue different from 0 and 1 modulo \(r\), and a uniform higher lift. For \(1\le v<e\) choose a fair endpoint \(a\in\{0,1\}\) and a uniform unit \(u\bmod r^{e-v}\), then return \(a+r^v u\bmod d\). This is the true conditional local value. All these steps, including drawing a uniform local unit, cost polynomial bit work apart from the explicitly charged trial divisions. The rational weights have \(O(k\log n)\) bits. The remaining full components are conditionally independent fair endpoints. Their prime bases and their separate choices need not be found.

For the two-prime law \(P(x)=|C_0(x)C_1(x)|^2/Z\), the local squared weights computed above give defect probability \((r-2)/[r(2r-3)]<1/r\). The same gate and a uniform defective residue in \(\{2,\ldots,r-1\}\) sample its complete defect record. For two prime factors any defect reveals the full factorization. For squarefree \(n\) with more than two prime bases, the same computation applies to the product of the local centered columns over **all** bases. The projection onto zero prime-field margins used for disjoint supports below is a different operator in that dimension.

### Invariant residues and a Jacobi orientation

Let a written modular arithmetic circuit compute \(f\) using integer constants, addition, subtraction and multiplication, with \(f(0)=f(1)\bmod n\). On the unfactored product of the remaining components, \(f(x)\) is the given common endpoint value. On each sampled defective component compute \(f(x_d)\bmod d\) from its physical residue. Combining the two parts by CRT gives the full numerical value \(f(x)\bmod n\), and the same record works simultaneously for any written list of circuits. In particular this samples \(x(x-1)\bmod n\) and all its canonical bits, without factoring the unobserved cofactor. The integer \(D=n/\gcd(x(x-1),n)\), including its complete prime factorization, is also determined by the defect record.

One can obtain an orientation jointly with a different numerical image. Choose \(a\) such that \(c=a(a-1)\) is a unit and its Jacobi symbol \((c/n)=-1\). Let \(y=x-a\). On each full component set
\[
 I_a(x)=
 \begin{cases}y+c/y & r\nmid y,\\0&r\mid y,\end{cases}
 \quad\pmod{r^e}.
\]
This convention is publicly evaluable from \(x,n\): start with \(g=\gcd(y,n)\), repeatedly replace it by \(\gcd(g^2,n)\) until stable, and apply CRT to zero modulo \(g\) and the displayed unit formula modulo \(n/g\). At either endpoint the residue of \(I_a\) is \(1-2a\). Its full numerical value is therefore known from the defect record. The same holds for Jacobi marks of the cubics \(F_b(x)=y(y^2+by+c)\) when \(1-2a+b\) is a unit. At a unit \(y\), the cubic has Jacobi sign equal to that of \(I_a+b\); at a nonunit native \(y\) its local sign is zero. Any zero global sign is replaced by a fresh independent fair sign for that occurrence whenever binary output is requested.

Under either product law, the filled Jacobi sign \(J_a=(y/n)\) is a fair sign independent of the entire tuple of \(I_a,D\), zero flags of the cubics, and any number of these filled cubic marks. To prove this, on a full component with unit \(y\) replace \(y\) by \(c/y\), and on the other local sites leave it fixed. This is an involution. On the unit branch its corresponding label \(x'\) satisfies
\[
 x'(x'-1)=c\,x(x-1)/y^2.
\]
Consequently the valuation, the probability weight and \(D\) are unchanged, and the map exchanges the two endpoints. The invariant \(I_a\) is unchanged locally, and the new cubic is \(c^2/y^4\) times the old one. If \(y\) is a unit modulo \(n\), its global sign flips under the involution because \((c/n)=-1\). Otherwise \(J_a\) is independently filled. Thus the desired joint record is obtained by computing the invariant fields from the sampled defects and adjoining a fair sign. At the two endpoints this sign has opposite values. The theorem does not assert independence from *arbitrary* additional functions of the defect coordinates. For \(n\equiv3\bmod4\), the simple involution \(x\mapsto1-x\) instead shows directly that the filled \(((2x-1)/n)\) is independent of the actual numerical \(x(x-1)\bmod n\).

### Banks of unmasked shifted signs

Let \(g\) be a unit with \((g/n)=-1\), and let
\[
 t_i=g^{e_i}s_i^2\bmod n,\qquad a_i=(1-t_i)^{-1}\bmod n,
\]
with supplied exponents, unit witnesses and invertible denominators. A nontrivial gcd in these input checks itself gives a divisor. For a uniform idempotent \(x\), the *whole* word of unmasked signs \(((x-a_i)/n)\) has the public distribution
\[
                 \left(\left(\frac{-a_i}{n}\right)Z^{e_i}\right)_i ,
\]
where the notation \((-a_i/n)\) here denotes the Jacobi symbol, and \(Z\) is one common fair sign. Indeed, switching a local endpoint from 0 to 1 multiplies the local symbol by \((t_i/r)^e\) at \(r^e\parallel n\). These contributions are powers of the ones for \(g\); at least one odd-exponent component contributes a negative sign for \(g\). Independent fair endpoint choices therefore give a fair product. At 0 and 1 the two values of \(Z\) are opposite. On moduli with at least two prime bases, removing those two anchors from the corner set preserves its word law.

On a distinct odd semiprime the unpowered squared Ramanujan product admits this entire word exactly: sample the defect record, use the common-sign formula if there are no defects, and otherwise use the resulting factors to fill both coordinates exactly. This argument also works for \(P_k\) on semiprimes. On arbitrary odd \(n\) a single shifted sign with \((t_i/n)=-1\) is exactly fair under \(P_k\), for every \(k\). At an odd-exponent component with negative local ratio, the total weight enhancement above one on each of the residue classes 0 and 1 modulo \(r\) is equal by reflection. The local signs on these two classes are opposite and the complete linear-character sum at \(r\) vanishes. Independence across components and fair filling prove the claim.

For arbitrary odd \(n\), the whole word, also with both anchors deleted when there are at least two prime bases, admits a simple exact sampler at \(k=\lceil3\log_4 n\rceil\). Divide every weight by \(n^{2k}\). Each noncorner then weighs at most \(4^{-k}\) and there are fewer than \(n\) such sites. The noncorner probability \(\delta\) is at most \(n^{-2}\) since the allowed corners have total normalized weight at least one. With probability \(1-\gamma\), \(\gamma=n^{-2}\), give the public corner word. On the remaining branch enumerate the \(n\) numerical sites, compute the exact total and the noncorner subtotal, and use the noncorner law with probability \(\delta/\gamma\), otherwise using the corner word. Conditional noncorner sampling uses exact prefix weights in that same enumeration. The \(O(n)\) fallback is paid by \(\gamma\), and all integers have polynomial binary length. This draws the true powered word even on the off-corner sites.

### Unrestricted shifted signs and quadratic residuosity

For the unpowered Ramanujan product on a distinct odd semiprime, suppose only that \(a(a-1)\) is a unit. Use fair filling at the zeros of the linear Jacobi mark. In one native field the sum of \(\chi_r(x-a)\) is zero, and the two endpoints have equal excess weight. Multiplying the two local answers gives
\[
 \mathbb E J_a=\prod_{r=p,q}
 \left[\frac{r-2}{2r-3}\bigl(\chi_r(-a)+\chi_r(1-a)\bigr)\right].
\]
Its absolute value is zero unless \(t=(a-1)/a\) is a square modulo \(n\). In the square case its absolute value is at least \((2/3)^2\). A reading to absolute error \(1/8\) distinguishes the two possibilities. Conversely, any unit quadratic-residuosity instance \(t\) with positive Jacobi symbol can be submitted through \(a=(1-t)^{-1}\); \(t=1\) is public and a proper gcd at the inverse gives the two prime factors. This identifies a decision problem behind the observation, without assuming it equivalent to factoring. See Goldwasser and Micali, [*Probabilistic encryption*, JCSS 28 (1984), 270–299](https://doi.org/10.1016/0022-0000(84)90070-9).

A decision oracle for quadratic residuosity of positive-Jacobi units supplies a table of local sign pairs, up to a common exchange of the two prime labels. For a positive-Jacobi tag \(t\), the oracle gives its common local sign. Give the first negative-Jacobi tag \(g\) the pair \((+1,-1)\). For each further negative tag \(t\), the oracle gives the common local sign of \(t/g\), which multiplies both entries for \(g\). Extend the table as successive queries arrive.

To sample shifted signs from the unpowered squared Ramanujan product, first draw the complete defect record. A defect supplies both factors. On an empty record choose the two endpoint bits \(x_p,x_q\in\{0,1\}\) independently and fairly. Multiply \((-a_i/n)\) by the entries for \(t_i=(a_i-1)/a_i\) at the coordinates with bit one. The result is \(((x-a_i)/n)\) jointly for every tag, since the ratio between the endpoint values in either field is precisely that field's sign of \(t_i\). Exchanging both prime labels preserves the joint law. The family with written square witnesses above already has its public sign formula.

## Centered marks on disjoint supports

Let \(n\) be odd and let \(\mathcal P\) be its set of distinct prime bases. For \(r\in\mathcal P\) let \(A_r\) average over the \(n/r\) residues sharing a given label modulo \(r\). Write \(J\) for global averaging. The projection onto the simultaneous zero-margin space is
\[
              \Pi=I-J-\sum_{r\in\mathcal P}(A_r-J).
\]
Distinct centered margins are orthogonal by the Chinese remainder theorem, including when \(n\) has repeated prime powers. This is the prime-field margin condition derived above from the orders of the translated quadratics. A prime power contributes one field margin, including when its exponent exceeds one.

Take two disjoint finite sets \(A,B\) whose union injects modulo each prime dividing \(n\). For the four consecutive endpoints used below, division by 2 and 3 ensures this property. For written lists it can be checked by gcds of pairwise differences. Let \(f,g\) be nonzero complex marks supported on \(A,B\), each with sum zero. Define \(F=\Pi f,\ G=\Pi g\), and use \(\|f\|_{\rm ct}^2=\sum_a|f(a)|^2\). For every prime base \(r\) let \(f_r(x)\) be the mark at the unique \(a\in A\) equal to \(x\bmod r\), or zero if absent. Then
\[
                  nF(x)=nf(x)-\sum_r r f_r(x)
\]
and likewise for \(G\). At any native site in \(A\) all terms of \(G\) vanish, and conversely. At any other site with \(FG\ne0\), one prime matches an endpoint of \(A\) and a different prime matches an endpoint of \(B\). The matching differences have proper gcds with \(n\). If there are two or more prime bases the product is nonzero somewhere: assign one nonempty group of full prime powers to one marked \(a\) and the rest to one marked \(b\) by CRT. Neither local sum cancels. Consequently **every sample** from the normalized product yields a verified split by an endpoint scan, including on inputs with repeated prime powers.

For \(n=pq\) with distinct primes, precisely two sites occur per ordered pair of nonzero marks at endpoints \((a,b)\). One is \(a\bmod p, b\bmod q\), the other has the two assignments exchanged. The product amplitude in either orientation is \(f(a)g(b)/n\). All these sites are distinct. Hence
\[
       \sum_{x\bmod n}|F(x)G(x)|^2=2\|f\|_{\rm ct}^2\|g\|_{\rm ct}^2/n^2 .
\]
The two endpoint tags have independent squared-mark laws and the orientation is fair. Their symbolic distribution and the exact normalizer are both available without the primes. Returning the canonical residue of either orientation would supply a factor.

### Sampling a single centered column

For \(f=\delta_a-\delta_b\) assume \(a-b\) is a unit. Put \(s=\sum_{r\mid n,\ r\ {\rm prime}}r/n\). At the two anchors the projected values are \(\pm(1-s)\), and \(\sum_x|\Pi f(x)|^2=2(1-s)\): take the inner product of \(f\) with its projection. The total normalized mass away from the anchors is exactly \(s\). On an odd input with at least two prime bases, \(s\le8/15\). The largest possible two-base value is \(1/3+1/5\); increasing an exponent decreases the sum, and adjoining a new prime to a squarefree product with two bases decreases it as well.

Draw a uniform binary ticket \(U\in[0,1)\). Trial-strip prime bases through dyadic radii \(R\), testing each newly encountered integer on the residual. Whenever the residual is one, prime or a prime power, the factorization is complete. Standard primality and integer-root tests have polynomial bit cost. If the factorization is incomplete, at least two remaining prime bases exceed \(R\). For every \(r\mid n\) its cofactor then exceeds \(R\); thus \(s\le L/R\) for \(L=\lceil\log_2(2n)\rceil\). Return a fair anchor if \(U>L/R\); otherwise continue. On completion compare the same ticket to the exact \(s\). Return a fair anchor for \(U>s\), and otherwise use the off-anchor law below. Each stage costs \(O(R)\) times a polynomial in \(L\) and after a cleared stage the continuation probability is at most \(L/R\). This gives expected polynomial bit cost. Ticket comparisons may be performed by lazily refining dyadic prefixes; for each of the \(O(L)\) rational thresholds the chance of requiring more than \(b\) extra random bits is at most \(2^{1-b}\).

With the primes known, draw \(r\) with weights \(r\), choose \(a\) or \(b\) fairly, and draw a uniform member of its residue class modulo \(r\). Discard an anchor; at any other site put \(d_t=t({\bf1}_{x=a\bmod t}-{\bf1}_{x=b\bmod t})\) and accept with probability
\[
          \frac{(\sum_t d_t)^2}{|\mathcal P|\sum_t d_t^2}.
\]
Cauchy–Schwarz bounds it by one. The proposal probability is \(\sum_t d_t^2/(2n\sum_t t)\). The total acceptance probability is \((1-s)/|\mathcal P|\), by the off-anchor mass computed above, so conditioning here also has polynomial expected cost. For a prime modulus this projection is zero; for a prime power one may recognize its base directly and apply the same formulas when its norm is positive. Applying the sampler twice independently does not implement multiplication at a shared site.

### A cubic map of the eight sites and relative parity

Take \(n=pq\), \(3<p<q\), \(f=\delta_0-\delta_1\), \(g=\delta_2-\delta_3\). The second vector is a translate of the first. Each surviving site matches \(a\in\{0,1\}\) at one prime and \(b\in\{2,3\}\) at the other. Its signed amplitude is \((-1)^{a+b}/n\), so the counting norm squared is \(8/n^2\) and all eight sites are equiprobable. For either mixed root \(v^2=1\bmod n\), put \(e=(1+v)/2\bmod n\). The two sites with tags \(a,b\) are \((1-e)a+eb\) and \(ea+(1-e)b\), equivalently \((a+b\pm(b-a)v)/2\bmod n\). Over \(\mathbb Z/n\mathbb Z\) the cubic
\[
         E(x)=x(x-1)(7-2x)/6,\qquad w(x)=2E(x)-1
\]
takes \(E=0\) at 0 and 1 and \(E=1\) at 2 and 3. Thus \(w\) is exactly uniform on the two nontrivial roots \(w_0,-w_0\) of \(w^2=1\bmod n\), independently of the chosen endpoint tags. Choose \(w_0\) to have an even canonical representative in \([0,n)\). There is exactly one such orientation. For each \(j\ge1\) consider the parity of the two canonical representatives \(w\) and \([2^j w]_n\), at the same physical sample. Each individual parity is exactly fair. Their exclusive-or is deterministic:
\[
  ([w]_n\bmod2)\mathbin{\rm xor}([2^j w]_n\bmod2)
                 =\lfloor 2^j w_0/n\rfloor\bmod2 .
\]
Changing orientation flips both parities because \(n\) is odd, and for even \(w_0\) the second representative differs from the even integer \(2^j w_0\) by the odd modulus times the indicated quotient. For \(j=1,\ldots,\lceil\log_2 n\rceil\) these are the binary digits of \(w_0/n\). The resulting half-open interval for \(w_0\) has width below one. Verify the recovered root and take \(\gcd(w_0-1,n)\). Thus even a supplier of these joint parity words with total variation error bounded by a constant strictly below \(1/2\) suffices, by independent repetition and bitwise majority. No anchor subtraction, unknown normalization, or variable bit precision is needed.

Some joint observations have exact physical suppliers. With endpoint tags sampled, let \(x'\) be the complementary orientation and let \(H(X,Y)\) be a polynomial given by a binary arithmetic circuit. Set \(u=H(a,b),v=H(b,a)\) in the ring. The true residues \(H(x,x')\), \(H(x',x)\) are complementary CRT lifts of \(u,v\). Their sum and product as ring elements are exactly \(u+v,uv\). This computes the canonical representatives of any number of these symmetric outputs jointly, even for adaptively chosen circuits. The two parity observations above take canonical representatives before the final comparison. Retaining the necessary relative sign is the open acquisition step.

### Jacobi characters on the eight original sites

At a sampled site the cubic \(E\) equals one at the uniformly chosen prime \(r_B\) carrying tag \(b\), and zero at the other prime. For every unit \(t\bmod n\) the sign
\[
              J_t=\left(\frac{1+(t-1)E(x)}n\right)
                  =\left(\frac{t}{r_B}\right)
\]
uses the same uniformly chosen \(r_B\) on the entire physical record. If \((t/n)=+1\), the sign is deterministic and positive exactly when \(t\) is a quadratic residue modulo \(n\). If \((t/n)=-1\), it is fair. This gives an exact quadratic-residuosity decision from the former sign; no equivalence between that decision problem and factoring is needed.

Apply the same local-sign table to one uniformly chosen coordinate for the entire record. The endpoint tags are independent of this choice. The table supplies \(J_t\) also when the next unit depends on earlier answers. In particular, for the public family \(t_i=g^{e_i}s_i^2\) with supplied unit witnesses and a common negative-Jacobi \(g\), the joint law is \(J_{t_i}=Z^{e_i}\) for one fair sign \(Z\).

More generally let a supplied ring circuit \(H\), with public constants, addition, subtraction and multiplication, request the raw Jacobi mark of \(H(x)\). Sample and retain the public endpoint tags \(a,b\); compute \(A=H(a)\), \(B=H(b)\bmod n\). A proper gcd of either value gives both factors. A global zero at either endpoint gives raw sign zero. For units,
\[
              \left(\frac{H(x)}n\right)
                =\left(\frac{A}n\right)\left(\frac{B/A}{r_B}\right).
\]
The preceding oracle procedure applies path by path. If a proper gcd reveals the factors after the first tag \(g\) with \((g/n)=-1\), choose the prime whose local sign of \(g\) agrees with the retained answer. If every earlier tag had positive Jacobi symbol, choose the prime with a fair coin. Fair filling of any zero, if requested, uses a fresh independent coin. This describes adaptive words of arithmetic-circuit signs and tags. The numerical site \(x\) itself, and paired canonical parities of \(2E(x)-1\) that reconstruct its mixed root, carry more information than the certified squareclass words. The spectrum of the signed amplitudes on these eight sites is treated in *Fourier bands and algebraic masks for the idempotents of a composite*.

### Disjoint intervals with positive input marks

The role of centering on each support can be measured without a limiting approximation. Suppose \(n=pq\), \(4H\le\min(p,q)\), and take \(I=[0,H)\), \(J=[H,2H)\) with unit marks. Let \(W(x)=|(n\Pi{\bf1}_I)(x)(n\Pi{\bf1}_J)(x)|^2\). The two interval indicators now have positive total mass. In the table, \(I,J,O\) refer to the sets of allowed residues of a coordinate, with \(O\) meaning neither interval.

| Category | Total mass |
|---|---|
| A native label in \(I\cup J\) | \(A=2H^3(n-p-q+H)^2\) |
| Both coordinates in the same interval, off the native labels | \(2H^3(H-1)(p+q-H)^2\) |
| Coordinates in opposite intervals | \(C=2H^2(p-H)^2(q-H)^2\) |
| Only the \(p\)-coordinate in either interval | \(2H^3(q-2H)(p-H)^2\) |
| Only the \(q\)-coordinate in either interval | \(2H^3(p-2H)(q-H)^2\) |
| Both coordinates in \(O\) | \((p-2H)(q-2H)H^4\) |

Indeed \(n\Pi{\bf1}_I(x)=n{\bf1}_I(x)-p{\bf1}_{x_p\in I_p}-q{\bf1}_{x_q\in I_q}+H\), and similarly for \(J\). Counting CRT points gives each line. The mass on the \(2H\) native labels is uniform. Write \(Z=\sum_x W(x)\). Using \(H^3n^2/2\le A\le 2H^3n^2\), the five remaining rows divided by \(A\) are bounded respectively by \(4H(1/p+1/q)^2,\ 4/H,\ 4/q,\ 4/p,\ 2H/n\); their sum is at most \(8/H\). Also \(C/A\ge(3/4)^4/H\). Thus the normalized spectrum gives at least \(1/(32H)\) to the opposite-interval sites, and its total variation distance from the public uniform law on \(I\cup J\) is at most \(8/(H+8)\).

This yields an exact joint sampler at a stated price. Emit a uniform native label with probability \(H/(H+8)\). On the other branch factor \(n\), form the six rational masses, and subtract the already delivered mass from the first category. Sample the residual categories by their exact weights. With the factors available the applicable coordinates are uniform in intervals and their complements. In the same-interval off-diagonal category draw two different indices uniformly; CRT supplies the label. If a classical factorization routine has expected cost \(T(n)\), this sampler costs \(\operatorname{poly}(\log n)+O(T(n)/H)\) in expectation, under the stated separation promise.

Conversely an approximate joint sampler at total variation error at most \(1/(64H)\) gives a verified split after \(O(H)\) expected draws. Ignore native labels. At any other output \(x\), scan \(\gcd(x-j,n)\) over \(0\le j<2H\); every tag hit gives a proper divisor since \(x\) is outside the native intervals. The opposite-interval category alone gives the required success bound. The estimated law lands outside with probability at most \(9/H\), so an \(O(H)\) scan costs only \(O(1)\) amortized gcds per draw. In particular numerical \(H\) up to \(L_n[1/4,O(1)]\) is admissible in this readout. The faster simulation that always returns public labels loses exactly the off-anchor mass; that loss is of the same order as the factor signal. For the two signed differences of the previous sections there is no public-site mass at all.

### Products of more than two centered translates

For \(k\ge2\) take centered marks \(f_1,\ldots,f_k\) with pairwise disjoint supports whose union is injective modulo every prime base. Let \(e_k(\mathcal P)\) denote the elementary symmetric sum of order \(k\) of the distinct prime bases, zero for \(k>|\mathcal P|\). Then
\[
 \mathbb E_x\left|\prod_{i=1}^k(\Pi f_i)(x)\right|^2
       =\frac{k!\,e_k(\mathcal P)}{n^{2k}}\prod_i\|f_i\|_{\rm ct}^2 .
\]
At any native anchor a factor from a different support vanishes, and the product of just the local marginal sums vanishes there too. We may therefore expand \(n^{2k}\) times the squared product entirely in local sums. At one prime \(r\) two different marks cannot both be nonzero. In either the amplitude or its conjugate expansion only assignments using distinct primes survive. A prime used only on one side contributes zero by centering and CRT independence. Consequently the assignments on the two sides must use the same prime for each mark. Each such pairing contributes \(r\|f_i\|_{\rm ct}^2\) from its prime, by uniformity on that field fiber. Summing the injections proves the identity for repeated-prime inputs as well as squarefree ones. For two primes it agrees with the counting-normalized eight-site calculation.

An all-input sampler for the shared site at cost \(L_n[1/4,O(1)]\) would give a classical factorization at that cost by the endpoint gcd scan.

### Low-order moments with an unknown number of prime bases

There is an all-input extension of the relative parity test. Strip small primes through \(2L\), recognize primes and perfect powers, and suppose the remaining odd composite has \(h\ge2\) distinct prime bases, where \(L=\lceil\log_2(2n)\rceil\). For \(k=2,3,\ldots,L\) use the \(k\) translates with signed pairs \((2i,2i+1)\), \(0\le i<k\). Every nonzero endpoint difference is a unit. At the correct value \(k=h\), a surviving word assigns a different prime base to every pair, and at that prime its coordinate equals one of the pair's endpoints. All such assignments and endpoint choices have equal squared amplitude \((\prod_{r\mid n,\ r\ {\rm prime}}r)^2/n^{2h}\); each full assignment has the same number \(n/\operatorname{rad}(n)\) of canonical lifts.

By Lagrange interpolation modulo \(n\), form \(U_k(X)\) equal to one at the first pair and zero at every other pair. Interpolation requires only inverses of the unit endpoint differences. At \(k=h\), \(E=U_k(x)^n\bmod n\) selects the full component of a uniformly random prime base. Indeed an integer divisible by \(r\) raised to \(n\) vanishes modulo \(r^a\) for \(r^a\parallel n\). An integer equal to one modulo \(r\) raised to \(n\) is one modulo \(r^a\), by repeatedly raising \(1+rv\) to the \(r\)-th power in the binomial theorem. Thus \(E^2=E\bmod n\), including for repeated prime powers. Multiply \(2E-1\) by one independent fair sign modulo \(n\) and call the result \(w\). This makes each individual parity fair at the correct order and leaves every relative parity unchanged. For each physical word orient \(w\) to the even one of its two signed representatives, denoted \(w_e\). It is a nontrivial square root of one.

Write \(b_j\) for the exclusive-or of the two canonical parities of \(w,[2^jw]_n\) for \(1\le j\le L\). Exactly as above, the \(b_j\) are the first \(L\) bits of \(w_e/n\). The resulting bit string ranges over at most \(h\) values, and its atom masses are integer multiples of \(1/h\). This turns an unknown sparse distribution into a specified low-order measurement problem. Request the normalized real moments \(\mathbb E(-1)^{\sum_{j\in T}b_j}\), each to absolute error at most \(1/(8L)\). A conjunction of \(t\) literal bits is a linear combination of \(2^t\) of these signs with coefficients of absolute value \(2^{-t}\), so its probability has the same error. At the trial \(k=h\), multiplication by \(k\) and rounding recovers its exact count.

Start with the empty conjunction. For each unused bit test the two possible refinements by these rounded counts. If some bit splits the current cell, take its smaller nonempty child. Otherwise every remaining bit is constant in the cell and the corresponding rounded counts identify it. Each true split at least halves the integer population. Thus at most \(\lfloor\log_2 k\rfloor+1\) bits occur in any tested conjunction. There are polynomially many selected moments since \(2^t\le 2k\). The recovered string determines the even root by interval rounding and its gcd gives a verified split. At incorrect trial orders cap the number of splits and measurements by the same bounds and discard inconsistent counts or failed gcds. An increasing loop reaches the correct order before it could request the normalized law of an identically zero product; a randomized supplier can give each requested reading polynomially small failure probability, with an undefined-law flag or capped call for unsuccessful trials. The guarantee presupposes a uniform resource bound for every call the algorithm makes.

This is an all-input reduction to selected modes of a common probability law at each trial order. It uses at most \(O(\log\log n)\) canonical parity signs of the same physical word in one moment, a polynomial number of readings, and inverse-polynomial absolute precision. Separate fair parity bits supply no such correlations. Sampling the physical word or computing its necessary joint moments at the quarter-exponent cost remains open.

## Finite checks

### Gcd amplitudes and Ramanujan products

For anchors 0, 1, 2 on \(n=15,35,77\), enumerate all eight multiplicity vectors in \(\{1,2\}^3\). Normalizing the accepted local proposal masses and multiplying them gave the direct squared-product probability at all 1,016 sites across these fixtures.

Exact enumeration covered 51,359 sites over all moduli from 2 through 320. It checked the cofactor law, local thinning probabilities, the squared product total, both split bounds on 236 moduli with two or more prime bases, and the trimmed mean on 58 distinct odd semiprimes. Perturbing each of those means by \(+7/8\) and \(-7/8\) left the decoded factors unchanged. Four larger comparisons used a known-factor formula for the reference mean. The single-copy implementation drew 1,280 samples from five supplied moduli. On the 92-bit modulus its deterministic random stream produced zero nontrivial cofactors in 256 draws, consistent with the rarity of the correction branches.

For \(67\cdot71,73\cdot79,131\cdot137\), the normalized Walsh readings were evaluated by summing the full native product weights. The decoder saw only the modulus and a reading callback. All twelve runs recovered a mixed corner under zero, positive, negative and alternating \(1/16\)-scale errors. They took 25, 25 and 29 readings respectively for the three moduli. Computing these reference moments required a sum over native sites.

### Defects, numerical images and Jacobi signs

The first exact suite checked 21 powered-word laws, 258 supported output patterns and 420 production draws, with deliberately forced rare correction paths reported separately. On distinct odd semiprimes through 160 it compared 1,109 linear means and 18,454 paired means against direct enumeration, including 568 positive-Jacobi residuosity classifications. The complete-defect suite checked 1,983 physical sites and 432 invariant strata, validating the local thinning and the reciprocal pairing on 33 admitted fixtures. At a 92-bit modulus all 64 production draws had an empty defect record in the registered stream. The numerical-output regression checked 3,336 full circuit values, 1,062 reciprocal CRT values and 566 reflection values; ten semiprime-power settings also checked both Ramanujan gate parameters. Known prime bases were used for the direct forward checks. The samplers receive public inputs and random bits. No finite test provides a generic canonical idempotent address.

### Centered marks and relative parity

Native integer row sums were computed on 20,095 sites across 21 odd moduli to check projection energies, nonzero-site gcds, the off-anchor rejection formula and disjoint-product norms. The fixtures include repeated prime powers, three prime bases, and product orders exceeding the number of bases. Thirty disjoint-interval cases covering 88,196 native sites matched the six-category mass table exactly. The single-column sampler performed 2,048 operational draws, including 490 factor-free clearances and one off-anchor draw in the 512-draw stream at \(1009\cdot1013\). The finite implementation uses an elementary primality test on its small fixtures; the bit-complexity statement uses polynomial-time primality testing, for example [M. Agrawal, N. Kayal and N. Saxena, PRIMES is in P](https://doi.org/10.4007/annals.2004.160.781).

The parity decoder was tested on \(35,1001,7007,46189,508079\). Direct native projection and interpolation produced respectively 8, 48, 336, 384 and 4,224 surviving sites. For each modulus the decoder received only the modulus, trial order, and normalized moments perturbed once by \(+1/(8L)\) and once by \(-1/(8L)\). All ten decodes returned a verified proper divisor. They used 14 to 78 readings and at most two relative bits per moment on these fixtures. These are direct checks of the general bound and the nonlinear reduction. The moment values in this protocol were obtained by enumeration.

On \(n=35,77,143,221,437\), all 6,336 site/unit pairs gave the predicted Jacobi signs, including 396 positive-symbol unit classifications across the moduli and 120 entries in separately certified squareclass banks. The adaptive circuit test used seven small polynomial circuits, all endpoint tags, both hidden orientations and seven initial selector states. It matched the distribution of all 280 paths and 840 circuit evaluations, including zero endpoints and proper-gcd exits. Known-prime local evaluations supplied reference answers. The simulated decision oracle operated by a public precomputed table of squared units on these small inputs. None of these finite runs supplies an unrestricted residuosity decision or a numerical sample of the original eight sites on new unfactored inputs.
