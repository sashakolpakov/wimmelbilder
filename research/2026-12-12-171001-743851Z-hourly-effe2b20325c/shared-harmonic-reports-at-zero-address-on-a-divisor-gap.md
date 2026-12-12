# Shared harmonic reports at zero address on a divisor gap

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to six, \(p\) its least prime and \(q=n/p\). Take any disclosed prime \(C>n\). Condition on the full residue \(r=0\) in the common-rank frame on the physical pad \(nC\). The following reports all concern **one** latent address \(v\). Binary harmonic coefficients may be chosen after disclosure of \(C\).

* A depth-\(d\) adaptive sequence of sine or cosine bits can be sampled exactly, with a possible verified proper-factor exit on a general composite, in \(\exp(O(d))\) times polynomial expected bit work. On semiprimes the algorithm can always finish the exact draw. Thus \(d=O((\log n)^{1/4}(\log\log n)^{3/4})\) fits the quarter-time budget for polynomial-bit parameters.
* For \(d\) fixed written harmonics and finite interval partitions, a deterministic arithmetic test either produces a verified proper divisor or certifies a public substitute law within a requested total variation distance \(\epsilon\). The test takes \((H(d+1))^{O(d+1)}\) times polynomial bit work, with \(H\) a power of two of order \(((d+1)M/\epsilon)^2\) and \(M\) the product of the partition sizes. This includes arbitrary post-pad coefficients, actual endpoint ties, and phases concentrated on short arcs. For fixed dimension and bounded partitions an inverse-quarter error costs quarter time.

* Suppose every hard row comes with a verified congruence \(n\mid Cz_i-2a_i t_i\) and \(\gcd(t_i,C)=1\). There is an exact joint sampler on all native composites with polynomial expected work in the written input, the least common multiple of the \(t_i\), and the total number of times the lifted angles can cross the written cuts. The number of possible label combinations can be exponential in the number of rows.

These are ways of generating coupled observations on unfactored inputs. Previously, random prime selection supplied ordinary address bins together with a different bank of rows. Here the pad can be chosen adversarially, the prescribed address conditioning is fixed, and the frequencies act directly on the common latent address. [Random-prime sampler and the conditional law](https://github.com/sashakolpakov/wimmelbilder/blob/cb02e7807fdff80fd52364efd52998173b77bb43/research/2026-12-12-165035-739618Z-hourly-b8230773552c/address-bins-and-common-rank-row-reports-on-a-random-prime-pad.md).

## The observable and its public substitute

Use \(P=p\) for the true law and \(P=n\) for a public substitute. Put \(s_P=(P-1)/2\), draw independent uniform integers \(0\le I<s_P-1,\ 0\le J<s_P\), and put \(W_P=I-J\). In the conditional frame,
\[
        v_P=[-2P^{-1}W_P]_C,\qquad b_P(a)=[-2aP^{-1}]_C,\qquad e(t)=\exp(2\pi i t).
\]
For an integer \(a\) and positive integer \(t\), any integer \(z\) with \(P\mid Cz-2at\) gives
\[
 u=z-2at/C,\qquad t b_P(a)/C=\gamma_P+u/P,\qquad
 C\gamma_P=t b_P(a)-(Cz-2at)/P.                              \tag{1}
\]
The last expression is divisible by \(C\). When \(n\mid Cz-2at\), the same \(u\) works for both laws and, for \(\gcd(C,t)=1\),
\(\gamma_p\equiv q\gamma_n\pmod t\), by reducing the last equality of (1) modulo \(t\). The finite check enumerates all integers \(z\) in a prescribed window around \(2at/C\) and tests these divisibilities by \(\gcd(n,Cz-2at)\). A proper gcd is already a factor. All loop lengths depend on window width, even for a very large binary center.

## Exact adaptive sine and cosine transcripts

For a report at frequency \(a\), given \(v_P\), use a fresh bit with success probability \((1+\operatorname{Re}e(a v_P/C))/2\) or \((1+\operatorname{Im}e(a v_P/C))/2\). A path in the decision tree specifies its frequencies and its observed signs. Its probability is a linear combination of at most \(3^d\) characteristic values \(E_P(a)=\mathbb E e(a v_P/C)\), with coefficient absolute sum at most one. This follows by multiplying the affine trigonometric polynomials for the success and failure factors. It applies also to a choice of frequency based on the preceding reported bits. The work bound charges the rule for generating the written tree and evaluating its frequencies.

At a dyadic height \(H\) test divisors through \(2H\), stopping at the square root. For every needed \(a\), test (1) at \(t=1\) for \(|u|\le H\). A proper divisor terminates the search. If no divisor was found, \(p>2H\). For each \(P\), the centered representative \(u_P=P(b_P(a)/C-\operatorname{round}(b_P(a)/C))\) has \(|u_P|\le P/2\) and is one of the aliases (1). If neither representative has magnitude at most \(H\), the geometric sums give \(|E_P(a)|\le4/H^2\). Otherwise the unique small representative is shared: a native one elicited either the proper-factor exit or divisibility by all of \(n\), and a public one is automatically native.

For shared \(u\), let \(D_b(x)=b^{-1}\sum_{0\le j<b} e(jx)\). Then
\[
 E_P(a)=D_{s_P-1}(u/P)\overline{D_{s_P}(u/P)}.
\]
Each factor differs by at most \(14/P\) from the characteristic function of a continuous uniform on \([0,1/2]\) at frequency \(u\). Indeed the uniform on \([0,b/P]\) has characteristic value \(D_b(u/P)\int_0^1e(tu/P)\,dt\). The second factor differs from one by at most \(\pi |u|/P\), and \(|D_b(u/P)|\le\min(1,5/(2|u|))\) on this centered range. Changing the continuous interval to \([0,1/2]\) adds at most \(6/P\); at \(u=0\) both values equal one. Thus \(|E_p(a)-E_n(a)|\le64/H\) on clearance.

The true and public CDFs of the lexicographically ordered paths consequently differ at each cut by at most \(64\cdot2^d/H\). Retain one uniform binary ticket. At heights \(1,2,4,\ldots\), apply the tests and compare the ticket with the public CDF boundaries to this tolerance, using certified endpoint enclosures. If none is close, return the public path. If \(p\) is found, use the true CDF on the same ticket. A proper composite-divisor exit is also permitted. On a semiprime, any proper factor yields \(p\) by division and comparison. Rational angles can be evaluated to absolute error \(2^{-b}\) in polynomial bit work in \(b,d,\log C\) and the written inputs, using the geometric series, the removable zero denominator separately, and elementary trigonometric series with guard bits. The nonzero denominator has absolute value at least \(4/C\). One can enclose the public CDF to \(1/H\) and the ticket to \(1/H\) at each stage. With \(2^d\) boundaries the probability of reaching height \(H>1\) is \(O(4^d/H)\). Its work is \(O(6^d H)\) times polynomial written work. There are \(O(\log n)\) stages and geometric tails for final exact comparisons. This proves the first assertion. The result compares the complete transcript on a common ticket; fresh independent phase bits computed from different \(W\)'s would miss the products above.

## Hard interval labels on the same address

Write \(a_1,\ldots,a_d\) for the reported integer frequencies and \(M\) for the product of the sizes of their canonical half-open interval partitions. Output grouping, including unions of arcs, can be done after partition refinement. Use \(0<\epsilon\le1/2\), \(d\ge1\), and round \((10^4(d+1)M/\epsilon)^2\) up to the next power of two \(H\). The public substitute draws one \(W_n\) and computes every bin of \([b_n(a_i)W_n]_C/C\) exactly. The following deterministic tests certify its error or expose a factor.

Test native divisors up to \(2H\). For every row test (1) at \(1\le t\le H\) and \(|u|\le H\). Throughout the algorithm a proper gcd returns a verified factor, and a trial scan can stop once it reaches \(\lfloor\sqrt n\rfloor\). Call a row resonant if at least one test gives divisibility by \(n\), and retain just one such \((t,u)\) per row. Put \(T\) equal to the least common multiple of the retained \(t\)'s, or one if there are none. Thus \(T\le H^d\), and on clearance \(T\) is coprime to both \(n\) and \(C\). Simultaneous phases in these rows depend on only two common variables,
\[
             R=[(n/P)W_P]_T,\qquad w=W_P/P .
\]
Specifically (1) gives the following actual angle, with exactly the same coefficients for both \(P\)'s:
\[
        \left\{\frac{\gamma_n R}{t}+\frac{u}{t}w\right\}.          \tag{2}
\]
For each fixed \(R\), the constraints of one output cell on its resonant rows are therefore a set \(E_R\subset[-1/2,1/2]\) which is a union of at most \(J_0=10(d+1)(H+1)\) intervals and isolated endpoints. Indeed, on this unit real interval each of the at most \(2d\) circular endpoints has at most \(2+H\) preimages per row with nonzero slope. A zero slope gives a constant test. Keep the original inclusion rules under negative slopes as well. All subsequent estimates admit individual endpoint atoms.

**Rows without a short alias.** In a remaining row each Fourier mode of index \(1\le |h|\le H\) has magnitude at most \(4/H^2\) for both laws, by the triangular geometric sums. Replace the indicator of its requested interval by its convolution on the circle with the nonnegative integral-one Fejér kernel of degree \(H\). This gives a polynomial taking values in \([0,1]\), of coefficient absolute sum at most \(4+4\log(2H)\). The replacement costs at most \(32/\sqrt H\) in expected absolute error for either law, uniformly in the endpoints. To see this, write \(\delta=1/\sqrt H\). The kernel formula \(\sin^2((H+1)\pi t)/((H+1)\sin^2(\pi t))\) puts at most \(1/\sqrt H\) mass outside the centered interval of radius \(\delta\). The mass of a \(\delta\)-collar of a cut under the row law is bounded by integrating the smoothed indicator of the collar expanded once more by \(\delta\), divided by \(1-1/\sqrt H\). Its mean is at most the expanded length plus \(4(4+4\log(2H))/H^2\). Only two boundary collars and the kernel tail can affect the result. Thus multiplying the replacements into the joint report costs at most \(32d/\sqrt H\). No coordinate independence was used. The product expands in modes \(a=\sum h_i a_i\) with \(|h_i|\le H\), coefficient absolute sum at most \(\Lambda=(4+4\log(2H))^d\), and still carries the exact indicator \(w\in E_R\).

**Comparison on each marked progression.** Set
\[
 D_0=10^5(d+1)M(\Lambda+1)/\epsilon,\qquad
 Y=\lceil D_0 T J_0\rceil,\qquad P_0=\lceil D_0(TJ_0+Y+1)\rceil.
\]
Upper dyadic roundings are sufficient, including for the logarithm in \(\Lambda\). Test native divisors through \(P_0\). For every combined mode \(a\) just listed, test (1) with \(t=T\) and \(|u|\le Y\). On clearance, distinguish the following two cases.

The mass at each signed \(W_P\) differs by \(O(P^{-2})\) from \(P^{-1}f(W_P/P)\), where \(f(w)=(2-4|w|)_+\); the full absolute error summed over all integers is at most \(40/P\) for \(P>P_0\). This follows by substituting the multiplicities \(s_P+w\) for \(1-s_P\le w<0\) and \(s_P-1-w\) for \(0\le w\le s_P-2\) and including the two ends of the support. Here the integer in those multiplicities denotes \(W_P\). At fixed \(R\), keep the unique class \(W_P\equiv(n/P)^{-1}R\bmod T\); its offset may differ between the two laws.

If there is no shared alias in the window, the centered value \(\eta_P=P(T b_P(a)/C-\operatorname{round}(T b_P(a)/C))\) has absolute value greater than \(Y\) for both laws. Along each of the above progressions, every initial geometric sum has magnitude at most \(P/(2|\eta_P|)\). Summation by parts against \(f/P\), with supremum \(2/P\) and total variation \(4/P\), costs at most \(3/Y\) per marked interval. Thus the absolute mode contribution is at most \(3TJ_0/Y+40/P\).

Otherwise the centered alias \(\eta\) is shared, since \(P>2Y\). On this progression the phase factor is exactly
\[
             e(\gamma_n R/T)\, e(\eta w/T).
\]
After replacing the weights by \(f/P\), the comparison integral for this residue is the same in both laws:
\[
        \frac{e(\gamma_n R/T)}{T}\int_{E_R} f(w)e(\eta w/T)\,dw .
\]
The mesh of each sum in \(w\) is \(T/P\). For a compactly supported function of bounded variation, a shifted mesh sum with spacing \(h\) differs from its integral by at most \(h\) times its total variation. This follows by comparing each rectangular mesh contribution to the integral over its own cell. The variation here is at most \(10J_0+20|\eta|/T\); this includes open and closed boundary points and point intervals. After summing over all \(R\) the error is at most \((40+10TJ_0+20Y)/P\). This also covers the mode \(a=0\).

With the indicated parameters, summing the mode errors against the coefficient absolute sum and adding the two smoothing errors gives absolute probability error less than \(\epsilon/M\) in every output cell. Summation proves the total variation guarantee. There are at most \((2H+1)^d\) combined frequency tuples, and each mode test examines \(O(1+Y)\) integer gcds. All searches and the trial bound \(P_0\) obey the announced complexity, with no numerical charge for a binary row multiplier. The simulator executes the tests and then draws from the substitute. It does not need to compute any of the integrals appearing in the proof. If the tests expose the least prime or reveal a divisor on a semiprime, a desired draw can instead be made using its true \(p\).

For a canonical address represented by an even integer \(r_0\) of small absolute value, the same hard-bin simulator extends by translation. Use \(W_p-r_0/2\) instead of \(W_p\). Translating the uniform summand \(J\) bounds the full change in total variation by \(|r_0|/(p-1)\), also after all joint measurements. Trial division through \(2+2|r_0|/\epsilon\) before the zero-address simulation absorbs this error with half of the error budget. The claimed work now additionally charges this trial height.

## Exact interval reports with supplied aliases

Suppose each row comes with integers \(t_i\ge1,z_i\) such that \(\gcd(t_i,C)=1\) and \(n\mid Cz_i-2a_i t_i\). Verify both conditions. Set \(u_i=z_i-2a_it_i/C\) and \(T=\operatorname{lcm}_i t_i\). Let \(B_i\) be the number of rational cuts in the circular partition for row \(i\), including the canonical seam. The entire vector of hard interval labels at \(r=0\) has an exact sampler with expected cost polynomial in the written data, \(T\), and
\[
             J=1+\sum_i B_i(1+\lceil |u_i|/t_i\rceil).
\]
This remains useful when the product of the numbers of intervals is large. For example, any supplied list of positive multiples \(a_i\) of \(n\) up to \(C\) admits \(t_i=1,z_i=0\). In this case \(T=1\), and \(J\) is at most one plus three times the total cut count, even when the multipliers themselves have hundreds of bits.

First test divisors in increasing order through \(\max_i t_i\), stopping at the square root. A hit gives the least prime and hence a direct draw. Otherwise \(T\) is coprime to \(n\). For each \(R=0,\ldots,T-1\), use (2) to sort the preimages in \([-1/2,1/2]\) of every cut in every nonconstant row. A line of slope \(u_i/t_i\) crosses any specified circular cut at most \(1+\lceil |u_i|/t_i\rceil\) times on this interval. A constant row simply returns the label at its exact angle. Retain singleton pieces at the breakpoints and open pieces between them. In this order, preceded by the order on \(R\), there are \(O(TJ)\) categories. The labels of all rows are constant on each category. Ordering by the category permits a simpler proof and sampler even when the same vector of labels occurs in several separated pieces.

For the reference distribution take \(R\) uniform and independent of \(w\) with density \(f(w)=(2-4|w|)_+\). Its cumulative probabilities at the ends of the categories are exact rationals obtained by integrating this piecewise linear density. For either underlying \(P\), each cumulative event comprises whole progressions on the earlier residues and a single real prefix, with its proper endpoint convention, on the current one. The weight approximation above costs at most \(40/P\) over all progressions together (for small \(P\) the bound below is trivial). On each retained progression the test function is \(f\) or \(f\) times a prefix indicator. Its total variation is at most eight, including an endpoint atom. The mesh \(T/P\) and the weight \(1/T\) give error at most \(8/P\) per residue. Thus every category boundary differs from the reference boundary by at most \(100(T+1)/P\), independent of the number of pieces. In particular a reference singleton of zero mass can carry native mass, and its two CDF boundaries are both covered by the bound.

Draw one uniform ticket and retain it. At dyadic heights \(H\), extend the increasing trial scan through \(H\). On clearance, \(p>H\). Enclose the ticket to \(1/H\). If its enclosure is separated from every internal reference boundary by \(100(T+1)/H\), return the unique reference category and its labels. This gives the exact native labels on the same ticket. The chance of reaching height \(H>1\) is \(O(\min(1,TJ(T+1)/H))\) by the union bound at the preceding cleared stage. Incremental trial scans take \(O(H)\) divisions per stage and there are \(O(\log n)\) stages. If a stage finds \(p\), use the same ticket against the exact native CDF. For each category its mass is a sum of the two explicit affine multiplicities of \(W_p\) on a clipped integer progression, divided by \(s_p(s_p-1)\). Computing these sums needs only integer endpoint division and arithmetic sums. Comparisons requiring more ticket bits have a geometric tail. This proves the expected cost, including the initial trial scan and a possible late repair. The calculation uses no independence assumption on the row reports.

## Which acquisition would suffice

The conditioning matters. At any residue \(r\) the exposed harmonic \(a=n\) has phase
\[
             n v/C\equiv q(r-2W)/C\pmod1 .
\]
Its circular distance from \(qr/C\) is at most \(n/C\). Supply any prime \(C>100n\) of polynomial bit length, and for \(1\le j\le\operatorname{bitlength}(n)\) prescribe \(r_j\) nearest to \(C/2^j\). A sine or cosine coin at this one frequency, taken at the address \(r_j\), estimates the corresponding component of \(e(q/2^j)\) with a deterministic phase error at most \((n+q/2)/C\). At constant component accuracy, both means distinguish the two phases half a turn apart left by the previously recovered low bits of \(q\). Independent repeats and a union bound use polynomially many coins over the entire list. Verify the divisor by division; 2 and 3, primality and recursion are immediate preprocessing. A quarter-time supplier of this one frequency at these conditioning residues would therefore suffice on all inputs. Acquiring this change of conditioning within the budget remains open.

The same conditional receiver can be expressed with two frequencies coprime to every input, namely 1 and \(n+1\). On one address their complex phases have quotient \(e(nv/C)\). Even eight equal sectors per phase give a quotient estimate of angular error at most one eighth of a turn when each sector is represented by its midpoint. Adding the preceding conditioning error still leaves less than one quarter of a turn, so the same bit decision works. This identity requires both sector labels on the same address at each prescribed residue. Sampling the two frequency marginals on fresh independent addresses loses the quotient.

## Executable controls

The adaptive-bit control compared 112 path probabilities to direct sums on seven small inputs using certified complex balls. Of 56 sampled transcripts, 48 runs exposed a verified divisor by gcd and eight returned the native path by trial division. A two-bit experiment on a 239-bit semiprime used only public frequencies in its sampler, cleared at height 32,768 after 65,535 trial divisions and 1,966,066 gcds, and matched independent native-CDF grading. A separate deliberately factor-bearing frequency exercised the gcd exit.

For hard rows, an independent enumeration of 1,277,552 pairs of uniform integers reproduced eight joint histograms, including negative slopes, zero drift and exact endpoint ties. The exact supplied-alias implementation also checked 781 category masses, 144 ordinary tickets and 14 tickets inside singleton masses. At 239 bits, twelve public multiples of the input with 36 written cuts gave 26 open intervals and 27 singleton categories. Two draws returned all twelve labels after 16,383 and 65,535 trial divisions respectively. Both matched a grader that inverted the true triangular distribution directly using the known least prime. These runs exercise the zero-residue constructions. The conditioning residues used in the cofactor decoder require a separate supplier.
