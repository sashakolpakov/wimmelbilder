# Certifying the successful fields of the twelve-helper pilot

In each of the 17 fields where the fixed exponent test passed on the published twelve-helper panel, it passes on **every** odd-order key. In the other 127 fields, the observed key already proves that the test cannot pass on every key. These statements are unconditional. The classification was obtained after the pilot and uses integer class-group operations and an upper bound on the number of reduced forms. It gives a field-level explanation for the previously observed relation outcomes. Even in a field where every relation test passes, its terminal native gcd can fail to split the input. [Pilot protocol, records and original image-element checks](https://github.com/sashakolpakov/wimmelbilder/blob/2681a1d9a75e56fb64ffd077a3da1e33d033308b/research/2026-12-12-052621-436806Z-hourly-ebf2e85fd73c/spreading-a-fixed-odd-order-test-across-twelve-prime-helpers.md).

## A bound that can certify the whole image

Let \(D<0\) be a negative fundamental discriminant on the panel, \(G=\mathrm{Cl}(D)\), and \(E\) the odd part of \(\operatorname{lcm}(1,\ldots,1000)\). For a Haar class \(g\), the public key \(h=g^{2^B}\), with \(2^B>|G|\), is uniform in \(G_{\rm odd}\). Hence the chance that \(h^E=1\) is exactly \(1/|G_{\rm odd}^E|\).

A successful public key has order dividing \(E\). Recover its exact order by removing the prime powers of \(E\) that are unnecessary for annihilation. For every reported order \(m_i\) check \(h_i^{m_i}=1\) and \(h_i^{m_i/r}\ne1\) at every prime \(r\mid m_i\). Put \(m=\operatorname{lcm}_i m_i\). Then \(m\mid |G_{\rm odd}|\), including when witnesses generate overlapping subgroups. Let \(e\) be the largest recorded height of any \(g_i^E\), so this class has order \(2^e\). Genus theory gives \(|G[2]|=2^r\), with \(r=2\) for odd \(D\) and \(r=3\) for even \(D\) here. This uses that the field comes from three distinct odd primes in its radicand. A cyclic group of order \(2^e\), \(e\ge1\), meets \(G[2]\) in just two elements. Together the witnesses give the lower bound \(T=2^{r+\max(0,e-1)}\) on \(|G_2|\).

For an integer upper bound \(H\ge |G|\), write \(|G_{\rm odd}|=md\). This gives an odd integer \(1\le d\le I=\lfloor H/(mT)\rfloor\). If \(md\mid E\) for every odd \(d\le I\), the odd group order divides \(E\), so its entire image under the \(E\)-power map is trivial. More generally, if this divisibility test fails, an upper bound for the image order is the largest \(md/\gcd(md,E)\) over those odd \(d\). Indeed, on a finite abelian group of order \(n\) the image under powering by \(E\) has size at most \(n/\gcd(n,E)\). This follows at each prime by decomposing the group into cyclic factors. The certificate uses no candidate class number or assumed group invariant factors.

## Counting an upper bound for the field

A reduced primitive form has leading coefficient \(a\le Y=\lfloor\sqrt{|D|/3}\rfloor\). In this maximal order there are at most \(\tau(a)\) integral ideals of norm \(a\), hence at most that many reduced forms. The elementary estimate \(\sum_{a\le Y}\tau(a)\le Y(1+\log Y)\) already gives a lower bound \(m2^r/[Y(1+\log Y)]\) for pass probability. For the certificate we decrease this numerical upper bound by excluding inert primes. An inert prime dividing the norm of an integral ideal must divide that ideal as a rational ideal. In particular it never divides a primitive reduced ideal's norm.

Let \(W\) be a product of distinct small primes with \((D/p)=-1\), using the Kronecker symbol also at two. A valid choice for \(H\) is the number of ordered positive pairs \((x,y)\) satisfying \(xy\le Y\) and \(\gcd(xy,W)=1\). To keep the computation small, the program includes successive inert primes below 200 until adding the next would make \(W>200000\). Put \(C(t)=\#\{1\le j\le t:(j,W)=1\}\) and \(s=\lfloor\sqrt Y\rfloor\). A hyperbola split gives the exact integer
\[
 H=2\sum_{1\le x\le s,\ (x,W)=1} C(\lfloor Y/x\rfloor)-C(s)^2 .
\]
The main calculation evaluates \(C\) using one period. A separate verifier uses inclusion-exclusion on both operands, summing the ordinary divisor summatory function over the resulting divisors of \(W^2\). No class group is enumerated. Counting the hyperbola points by this formula costs a numerical \(O(\sqrt Y+W)\) steps, up to bit costs, and is reported here only for the finite panel.

## The seventeen certificates

First use all earlier successful draws in the old first-helper field, and the one assigned draw in each other successful spread field. These 50 previously retained positions certify 14 fields. In each remaining field we then tried small split prime forms in order beginning at prime 3. The first eligible prime form sufficed in all three. The extra leading primes, 3, 7, and 3, are shown in the table. They are retrospective group witnesses and do not alter any pilot outcome. The final columns suffice to check \(md\mid E\) for every admissible \(d\) by direct integer arithmetic.

| Original input index | Helper | Extra leading prime | \(m\) | \(T\) | \(H\) | \(I\) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 5 | — | 2225641 | 8 | 100077939 | 5 |
| 0 | 13 | — | 8599555 | 4 | 383734072 | 11 |
| 0 | 19 | — | 885429 | 64 | 653728113 | 11 |
| 0 | 67 | — | 848565 | 32 | 1294333668 | 47 |
| 0 | 97 | — | 1740845 | 8 | 280428954 | 20 |
| 1 | 71 | — | 3555757 | 8 | 313495883 | 11 |
| 2 | 149 | — | 3262749 | 32 | 636379652 | 6 |
| 3 | 41 | — | 12546615 | 4 | 761207720 | 15 |
| 3 | 67 | — | 334947 | 8 | 451604738 | 168 |
| 4 | 5 | — | 5166315 | 8 | 237321976 | 5 |
| 4 | 59 | 3 | 8010489 | 8 | 1433158323 | 22 |
| 5 | 53 | — | 1355781 | 32 | 544174996 | 12 |
| 5 | 101 | 7 | 178139 | 256 | 835874568 | 18 |
| 8 | 41 | — | 373980985 | 16 | 233132246208 | 38 |
| 9 | 7 | — | 21979623 | 16 | 39191845467 | 111 |
| 10 | 5 | — | 1759930337 | 4 | 58730078560 | 8 |
| 10 | 11 | 3 | 1311955155 | 8 | 178284644275 | 16 |

For example, input 5 and helper 101 give \(m=178139\), \(T=256\) and \(I=18\). Every odd multiple \(md\) for \(d=1,3,\ldots,17\) divides the same preselected \(E\). The same test passes in each row of the table. Thus the spread arm happened to meet 17 fields with full pass probability one, and its single draw passed on each. In every one of the other 127 fields the original element-order verification gave an order of \(h^E\) between 61 and 7,878,751,781. Each order divides the relevant full image size and gives a rigorous upper bound of its reciprocal on pass probability. These data establish a dichotomy on the observed panel. They do not determine the exact full image sizes of those 127 fields or the frequency of either behavior on a new input population.

The supplied scripts take the earlier public spread-evidence directory as their argument. Run `success_bounds.py PRIOR` and `extra_public_forms.py PRIOR` to regenerate `bounds.json` and `extras.json` respectively. The second script uses the retained bounds beside it. Run `verify.py PRIOR` to check all 53 exact public key orders and two-primary heights via PARI, verify the discriminants using recovered public factors, recompute the large integer bounds by the alternate formula, and verify every divisibility certificate. The finite computations use Python with SymPy and PARI/GP. The prior package supplies the exact primitive ideal-lattice powering implementation used by the main calculation.
