# Factoring from parity conditioned on a first residue

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(\rho=1-1/B\), and \(L=\lceil\log_2(2n)\rceil\). Write \(X=G-B\) for a positive geometric wait \(G\) of mean \(B\), and use \([x]_m\) for least nonnegative residue. For an odd written \(a\), the unconditional full pair \(([X]_a,[X-B]_2)\) has an exact sampler in expected polynomial bit work. Draw \(X\) once and reduce it twice, since \(B\) is even. These are also the adjusted readings on a minimum site next to a surviving site in the geometric minimum experiment. [Centered wait sampler](centered-native-waiting-times-at-binary-quotas.md#one-geometric-wait-including-its-moving-endpoint) · [Derivation of the two readings](two-modulus-minimum-intervals-and-totient-recovery.md#what-the-two-readings-measure)

**For \(a=n\), fresh samples of just the second parity at prescribed first residues recover the complete factorization of \(n\).** Another receiver always prescribes the first residue zero, always requests parity, and varies only the odd first modulus. Both use \(O(L\log(2L))\) conditional samples per attempt and polynomial additional bit work. A third receiver uses fixed first modulus \(n\), fixed first residue zero, and nonadaptive half-interval queries on powers of two. These results require the source to answer each prescribed condition with the stated law.

## An exact translation of a geometric draw

For any positive \(a,b\) and any \(0\le u<a\), set
\[
 q_u=\left\lfloor\frac{u+B-1}{a}\right\rfloor,\qquad
 C_u=[B+a q_u]_b .
\]
Conditional on \([X]_a=u\), the least possible value of \(G\) is \(u+B-aq_u\). Successive admissible waits are \(a\) apart and their masses have ratio \(\rho^a\). Thus a conditional draw of the entire second residue has the form
\[
 [u+aT-C_u]_b,\qquad
 \Pr(T=k)=(1-\rho^a)(\rho^a)^k,\quad k\ge0.
\]
[Conditional first-residue formula](full-first-residue-and-a-conditional-second-interval.md#conditional-distribution-of-the-survivor)

**Supplying \(C_u\) suffices to sample this full conditional residue in expected polynomial work in \(L,\log(2a),\log(2b)\).** Generate independent centered waits \(X_1,X_2\) until \(D=X_1-X_2\ge0\). For \(d\ge0\), summing the two geometric masses gives
\[
 \Pr(X_1-X_2=d)=\frac{1-\rho}{1+\rho}\rho^d .
\]
The acceptance probability is \(1/(1+\rho)>1/2\). The accepted difference has tail \(\Pr(D\ge d)=\rho^d\). Use \(T=\lfloor D/a\rfloor\) in the display above. This computation also applies at a first residue supplied in advance, at any positive prior mass. In particular, for odd \(a\) and \(b=2\), the sole translation bit is \(q_u\bmod 2\).

There is an alternative parity implementation that sometimes needs no translation information on a particular draw. Independently sample two copies \(T_1,T_2\) by the difference procedure. The probability of a tie is \((1-\rho^a)/(1+\rho^a)\). On a tie return the bit \([u-q_u]_2\), obtaining the floor parity as needed. Otherwise return a fair bit. Its signed mean after multiplying by \((-1)^u\) is
\[
 (-1)^{q_u}\frac{1-\rho^a}{1+\rho^a}.
 \tag{1}
\]
This agrees with the conditional law by the alternating geometric series. In this implementation the expected number of calls for the translation bit is at most \(\min(1,a/B)\).

## Two ways to recover the threshold with a parity bit

For \(a=n\), let \(\tau=n-B\). Here \(q_u=0\) through \(u=\tau\) and \(q_u=1\) from \(u=\tau+1\) to \(n-1\). Since \(\rho^n\le e^{-1}\), the magnitude in (1) is at least \(\tanh(1/2)\). A majority of \(O(\log(2L))\) fresh signed outcomes decides which side contains \(u\), with error at most \(1/(20L)\) at each call site. Binary search for the last nonnegative-mean site locates \(\tau\) in \(O(L)\) calls to this comparator. A union bound along the intended search path gives \(B=n-\tau\) with probability at least \(9/10\), on adjusting the absolute sample constant.

Alternatively, hold \(u=0\) and keep an interval of even candidates for \(B\), initially \(2,4,\ldots,n-1\). If there are \(s\ge2\) candidates starting at \(\ell\), take \(j=\lfloor s/2\rfloor\) and query the odd modulus \(a=\ell+2j-1\). The largest current candidate is at most \(2a\), since \(\ell\ge2\). On the correct search path \(q_0=\lfloor(B-1)/a\rfloor\) is exactly \(\mathbf1_{\{B>a\}}\). The two branches have \(j\) and \(s-j\) candidates. Also \(a/B\ge1/2\), giving a bias of magnitude at least \(\tanh(1/4)\) in (1). The same allocation of fresh samples recovers \(B\). The queried parity is the raw bit itself since \(u=0\).

For the nonadaptive variant take \(a=n,u=0\). Then \(q_0=0\) and \(T=0\) with probability \(1-\rho^n\ge1-e^{-1}\). For each \(j=1,\ldots,L\), request membership of the second residue in the lower half of \(\mathbb Z/2^j\) at unit slope one. Whenever \(T=0\), the bit indicates whether bit \(j-1\) of \([-B]_{2^L}\) is zero. Thus each fresh answer is correct with probability at least \(1-e^{-1}>1/2\). Majority votes with \(O(\log(2L))\) samples per \(j\) recover all \(L\) bits with probability at least \(9/10\). All first moduli, first residues, second moduli and cut locations for this variant are fixed before the first sample.

## Conditioning on three consecutive residues

The first receiver still works if each call prescribes a window of three consecutive first residues and the source returns only the raw second parity. More generally, take odd \(1\le w\le n\) and a nonwrapping window \(I=[t,t+w-1]\subset[0,n-1]\). If the whole window lies on one side of the threshold \(\tau\), then \(q_u=q\) throughout, and the conditional masses of \(u=t+j\) are proportional to \(\rho^j\). With \(Y=[X-B]_2\), summing (1) over these sites gives
\[
 \mathbb E[(-1)^{Y+t}\mid [X]_n\in I]
 =(-1)^q \frac{1-\rho^n}{1+\rho^n}
    \frac{1-\rho}{1+\rho}\frac{1+\rho^w}{1-\rho^w}.
\]
The last two factors equal \(\tanh(x)/\tanh(wx)\) for \(x=-\log(\rho)/2>0\), and are at least \(1/w\) by concavity of \(\tanh\) on \([0,\infty)\). Consequently \(O(w^2\log(2L))\) fresh raw bits suffice per split to orient a window wholly on one side with failure probability at most \(1/(20L)\).

Maintain an inclusive bracket \([l,h]\) for \(\tau\). While its length exceeds \(4w\), place the whole window as centrally as possible in this bracket. A positive estimated sign allows the update \(l=t\); a negative one allows \(h=t+w-2\). In a crossing window either update retains the true threshold. In a one-sided window the correct sign also retains it. Each update removes a fixed fraction of the bracket while the loop runs. After \(O(L)\) splits, its \(O(w)\) candidate totients can all be used at once. The argument uses the parity of the known window start \(t\); the actual first residue inside the window is hidden throughout.

## Verifying and restarting

For a single positive guess \(H\) for \(B\), or the product \(H\) of the positive candidate totients at the end of the window search, the correct-search event implies \(B\mid H\). The product has \(O(wL)\) bits. For every divisor \(m\mid n\), \(\varphi(m)\mid B\). Use ordinary primality and perfect-power tests, and for a remaining composite with at least two distinct primes use uniform random bases and the chain of squarings starting with the odd part of \(H\). A proper gcd gives a verified split. If \(H\) is a multiple of \(B\), a uniform unit has independent orders at the distinct odd prime-power factors. The exponent of two in each local order has no atom greater than \(1/2\) in its cyclic unit group. Two such exponents differ with probability at least \(1/2\), in which case a gcd with an element of the squaring chain minus one separates some of the factors. Sampling a uniform residue first can instead reveal a nonunit gcd; the zero residue may be resampled. Cap the number of base trials per node at \(O(\log(2L))\), giving constant probability of finishing all nodes when \(H\) is a true multiple. Require prime output factors with product \(n\), and restart on failure. This bounds work on mistaken threshold transcripts as well. [Verified totient-to-factor conversion](two-modulus-minimum-intervals-and-totient-recovery.md#a-constant-alphabet-at-the-square-root-scale)

For fixed odd window width, the expected number of fresh conditional parity samples through verified completion is \(O(L\log(2L))\). The unconditioned sampler at the start only generates its own first residue. The positive prescribed-residue interval sampler has an explicit factorization charge as the first modulus approaches \(n\). Obtaining the threshold parity law at this modulus within the proposed quarter-exponent budget remains open.
