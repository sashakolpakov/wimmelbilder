# A torsor origin and a point on its quadratic twist

The linked elliptic section split 46 of 96 ordinary balanced inputs from the modulus alone. A global-square displacement of the same two elliptic tables split 0/96, and independent square-class-matched tables split 1/96. Thirty-three linked splits survived every guard and both controls. The three challenge-size cohorts each gave 0/28. [Preregistered procedure](torsor-linked-twist-protocol.md) · [Isolated input-only worker](torsor-linked-twist.py) · [180-input stream](torsor-linked-twist-rows.jsonl)

| Cohort | Moduli | Equal index | Full rectangle | Clock or chart | Rectangle alone outside all controls and guards |
|---|---:|---:|---:|---:|---:|
| 24-bit primes | 32 | 3 | 25 | 8 | 17 |
| 29-bit primes | 32 | 0 | 15 | 5 | 12 |
| 32-bit primes | 32 | 0 | 6 | 5 | 4 |
| Historically split ARSE | 28 | 0 | 0 | 0 | 0 |
| Unsplit ARSE challenges | 28 | 0 | 0 | 0 | 0 |
| Matched ARSE-size generated controls | 28 | 0 | 0 | 0 | 0 |

The union of linked-rectangle and clock/chart splits was 52/96. Compared with the earlier 64-center menu on the same 96 products, seven inputs split under both, 39 only under the linked rectangle, and five only under the earlier menu. The linked method pays for up to 16,384 comparisons per pair; the earlier method paid for 64. [Earlier benchmark and costs](torsor-affine-center-menu.md)

One 64-bit example missed the displaced and square tables as well as all setup/clock/chart checks. Seed 3, left index 61 and right index 47 returned
\[
16549537020620991743=4189662791\cdot3950088073 .
\]
All 66 first successful linked rectangles across the four starts of each modulus were checked by independent signed scalar multiplication at the returned prime. For a fixed square root of the twist parameter, 28 gave equal signed points and 38 gave opposites. The counts of successful rectangles overlap across seeds on the same input. [Signed affine verifier](torsor-linked-twist-grade.py) · [Native checks and witnesses](torsor-linked-twist-grade.json)

## Why the same-curve link survives at one prime

Here $u,v$ denote torsor coordinates, $X,Y$ elliptic coordinates, and $x,y$ are reserved for the integer factor plane $xy=n$. Start with a marked torsor quotient $Z=(X_0,Y_0)$ on $E:Y^2=f(X)=X(X^2+AX+C)$, where $X_0=4b u_0^2$ is a unit. A conic supplies new data independently of the curve order:
\[
w^2=b(z^2+Az+C),\qquad (z_0,w_0)=(X_0,Y_0/(2u_0)).
\]
Given a uniform affine slope $t$ through the public point, its second intersection is
\[
z=X_0+\frac{b(2X_0+A)-2w_0t}{t^2-b},\qquad w=w_0+t(z-X_0).
\]
On clear unit charts take $\lambda=z/b$ with Jacobi symbol $-1$. The conic identity gives $f(z)=\lambda w^2$, so $Q'=(\lambda z,\lambda^2w)$ is rational on the twist $E^\lambda$ with coefficients $\lambda A,\lambda^2C$. The solver evaluates Kummer abscissas on both equations; it needs no local square root.

At exactly one of the two native primes, $\lambda$ is square. There $Q'$ corresponds to the point $Q=(z,\sqrt\lambda\,w)$ on the original equation. The signed points $Q$ and $Z$ belong to the same 2-descent coset, since $z/X_0$ is square. A uniform projective slope would draw a uniform conic point. Conditioning on the active square class maps its eligible affine points bijectively to the corresponding eligible points on $E$, once a square root for each admitted $z/b$ has been chosen. The implemented finite-slope map omits the vertical conic point, and poles, zeros, nonunits and the attempt cap are recorded.

The first few multiples may therefore collide inside one powered elliptic group. On the other prime an odd multiple preserves the descent square class of every unit abscissa. The ratio of the rescaled right and left abscissas remains nonsquare there, making any live equality at the active prime a proper divisor. For a pair of odd indices $a,b'$ on the active side, equality of abscissas means the exact signed relation $[ma]Z=\pm[mb']Q$. The second register comes from a conic and quadratic twist of the first torsor quotient. This construction does not require a second independently marked genus-one torsor.

All 720 conic origins were obtained in 1,440 proposals. No conic pole, conic zero or proper setup divisor occurred. Across the 180 inputs each full-table rule tested 11,548,544 live pairs, including 90,223 equal-index positions. Every input-only section was completed. The frozen 4-process replay took 35.32 seconds. Post-seal native grading on the 152 inputs with independent factors checked 311,296 signed positions, 77,824 twist-unscaling identities and 3,648 first-hit or miss decisions. [Source and protocol freeze](torsor-linked-twist-freeze.json) · [Panel runner](torsor-linked-twist-panel.py)

## Sampler details and validation, 17 December

The [existing prime-menu theory](linked-torsor-prime-menu-theory.md) already proves the finite-conic half-weight law, distinct signed target counts and exact residual-torsion fibers. Its probabilities were applied in the [held-pair section grade](held-pair-section-32/postgrade/results.md). This refinement verifies the exceptional directions, gives exact guard and cap accounting, and connects that law to the [cleared self windows](torsor-linked-twist-self-bsgs.md#conditioning-the-existing-incidence-law-on-cleared-self-windows). [Residual concentration and acquisition hypotheses](torsor-paired-residual-incidence.md) remain separate requirements.

Fix an odd prime field $\mathbb F_r$, $bC\ne0$, $\Delta=A^2-4C\ne0$, and the source above with $u_0\ne0$. Write $\chi_r(0)=0$ and $\epsilon_r=\mathbf1_{w_0\ne0}$. The finite non-pole slopes are in bijection with the affine conic minus $(X_0,-w_0)$. Substituting the line gives
\[
(z-X_0)\bigl((t^2-b)(z-X_0)+2w_0t-b(2X_0+A)\bigr)=0.
\]
Each point with $z\ne X_0$ has its unique slope. If $w_0\ne0$, the tangent slope $b(2X_0+A)/(2w_0)$ supplies the base point and its opposite is omitted. If $w_0=0$, the tangent is vertical and the omitted point is the base itself. A pole $t^2=b$ cannot also cancel the remaining constant term: squaring that cancellation and using the conic identity would give $b^2\Delta=0$.

The following disjoint categories count all $r$ proposals in the code's guard order.

| Native category | Number of slopes |
| --- | ---: |
| Pole, $t^2=b$ | $\pi_r=1+\chi_r(b)$ |
| Non-pole with $z=0$ | $\zeta_r=1+\chi_r(bC)$ |
| Non-pole with $w=0$ | $\nu_r=\chi_r(\Delta)+\epsilon_r$ |
| Unit chart, $zw\ne0$ | $\upsilon_r=r-\pi_r-\zeta_r-\nu_r$ |

The ordinate-zero conic has $1+\chi_r(\Delta)$ points; exactly one is omitted when $w_0=0$. The two zero categories do not overlap because $bC\ne0$.

Let $H$ be the abscissa-descent kernel, $\mathcal C=Z+H$, $h=|H|=|E(\mathbb F_r)|/2$ and $t_2=|\mathcal C\cap E[2]|$. Fix roots $s(z)^2=z/b$, anchored by $s(X_0)=2u_0$. The signed lift $(z,w)\mapsto(z,s(z)w)$ is a bijection onto
\[
\mathcal C\setminus\bigl(E[2]\cup\{-Z\}\bigr).
\]
This is an analytic convention: the worker computes Kummer abscissas and no local square root. Giving this lift an independent fair sign recovers the existing weights: one at every point of $\mathcal C\setminus E[2]$, except one half at each of $\pm Z$ if $w_0\ne0$. If $w_0=0$, $Z$ is already excluded as two-torsion and no half-weight correction occurs. The conventions agree on every negation-invariant event, but not generally on oriented events. Abscissa weights are two, except one at $X_0$ when $w_0\ne0$; if $w_0=0$ that abscissa is excluded.

Writing $n_r^\pm$ for unit-chart slopes with $\chi_r(z/b)=\pm1$ gives
\[
n_r^+=h-t_2-\epsilon_r,\qquad n_r^-=\upsilon_r-n_r^+.
\]
The exhaustive census over known fields of orders $3,5,7,11,13,17,19$ covers 12,944 parameter triples, 202,816 source tuples (12,064 with $w_0=0$), and 3,307,872 finite-slope images. All 5,362,800 stated checks pass, including exact images and weights. Empty eligible sets occur and define no conditional distribution. [Census source](conic-slope-pushforward-check.py) · [Receipt and edge cases](conic-slope-pushforward-check.json)

### Jacobi orientation, attempt cap and proposal guards

For a fixed regular setup at distinct odd primes $p,q$, assume IID uniform proposals modulo $pq$. The accepted orientation sets are $T_p^+\times T_q^-$ and $T_p^-\times T_q^+$, where $|T_r^\pm|=n_r^\pm$. Thus the proposal acceptance rate and conditional probability of the active role are
\[
\alpha=\frac{n_p^+n_q^-+n_p^-n_q^+}{pq},\qquad
\Pr(p\text{ active}\mid\text{accept})=
\frac{n_p^+n_q^-}{n_p^+n_q^-+n_p^-n_q^+}.
\]
The orientation need not be balanced. Conditional on one orientation, the active slope is uniform on its eligible set and independent of the inactive slope. No uniform law on the left point or curve is assumed.

The archived code records proposal guards and **continues** at lines 79–90 of [the sampler](torsor-linked-twist.py); its pre-loop discriminant guard returns separately. With cap $L=64$, origin acceptance has probability $1-(1-\alpha)^L$ and the mean number of attempted proposals is $[1-(1-\alpha)^L]/\alpha$. At $\alpha=0$ these are $0,L$. Conditioning on acceptance within the cap preserves the accepted-point law.

For the different event of acceptance **before any proper proposal guard**, put
\[
\gamma=1-\frac{\pi_p\pi_q+\zeta_p\zeta_q+\nu_p\nu_q+\upsilon_p\upsilon_q}{pq}.
\]
A proper recorded guard occurs exactly when the native category labels differ. A zero abscissa at one prime and zero ordinate at the other gives a whole-modulus product gcd, but the separately recorded coordinate gcds are proper. Acceptance before such a guard and within $L$ proposals has probability
\[
\frac{\alpha}{\alpha+\gamma}\bigl(1-(1-\alpha-\gamma)^L\bigr).
\]
This also describes a modified policy stopping at the first proper guard; the archived policy does not. Its conditional accepted-point law is unchanged. At $\alpha+\gamma=0$ the probability is zero. If a proposal has mean work $\bar c$, the archived policy's mean proposal work is $\bar c[1-(1-\alpha)^L]/\alpha$, with the continuous value $L\bar c$ at zero. Origin setup and accepted-point evaluation cost extra.

### Half-weights after both self windows clear

Use the self-window protocol's odd multiplier $m$, $R=[m]Z$, $S=R+[m]H$, and $\kappa=|H[m]|$. For width $W\ge1$, put $A_0=2W-1$, $B=2W^2+W$, assume $\operatorname{ord}(2R)>B$, and let $S_>=\{v\in S:\operatorname{ord}(2v)>B\}$. Let $U$ be the union of fibers $[b']v=\pm[a]R$ for odd $1\le a,b'\le A_0$. Both sets are invariant under negation. Removed two-torsion stays two-torsion under odd multiplication, so contributes nothing to $S_>$. The two half-weight deficits at $\pm Z$ map to $\pm R$, both in $U\cap S_>$ via $a=b'=1$. Consequently the exact native linked-return probability conditional on the right window clearing is
\[
\boxed{\frac{\kappa|U\cap S_>|-1}{\kappa|S_>|-1}}.
\]
Its denominator is positive since $\pm R$ are distinct members of $S_>$. This specializes the prior target-weight law without canceling nonunit indices or declaring cells independent. The [self-window corollary](torsor-linked-twist-self-bsgs.md#conditioning-the-existing-incidence-law-on-cleared-self-windows) supplies the further hypotheses for $|U\cap S_>|=2F_{A_0}$. These are native order conditions; observing no proper gcd in a composite run does not establish them.

The archived tape is deterministic SHAKE output for each fixed modulus, seed and proposal index. Integer rejection is unbiased if raw words are IID uniform; domain separation alone does not establish that model for four fixed seeds. The probability formulas describe fresh IID uniform proposals, or that explicit hash idealization conditional on the fixed setup. For an arbitrary tape law the first-acceptance mass at $t\in\mathcal A$, the accepted composite-slope set, instead is
\[
\omega(t)=\sum_{j=0}^{L-1}\Pr\bigl(T_j=t,\ T_i\notin\mathcal A\text{ for all }i<j\mid\text{fixed setup}\bigr).
\]
Push these actual masses through the conic map and normalize. A fixed tape gives an atom or no accepted origin. The remaining question is whether a public acquisition policy produces sufficiently small contracted images or concentrated residuals frequently enough to repay its complete acquisition and evaluation costs. The fixed-origin counting law does not establish that.
