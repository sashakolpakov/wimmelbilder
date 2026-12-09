# Same-row action refreshes and quadratic-value-preserving moves

Let \(n>1\) be odd, \(L=1+\lceil\log_2 n\rceil\), and let a projective row be represented by a primitive pair \(z=(x:y)\). For unit actions define
\[
 Q_a(x,y)=x^2+a y^2,\qquad D_a=\gcd(Q_a(x,y),n),\qquad
 \Pi_\theta(a,z)\ \propto\ D_a^\theta.
 \tag{1}
\]
Physical generators are uniform among the unit multiples of their projective row. The [joint action and row source](joint-action-and-projective-row-tilts-through-depth-duality.md) acquires (1) at exponent two, without factors, and transfers other acquired fixed-center depth laws. Here two additional conditional operations retain actual coordinates. First, keep an arbitrary supplied row and refresh its action. Second, on the unit-coordinate sector keep the actual quadratic value while changing both the action and the row. Both have polynomial expected cost at exponent two. They do not refresh the row conditional on a prescribed action.

## 1. Refreshing the action at an unchanged row

The desired conditional law at a supplied primitive \((x,y)\) is
\[
 \Pr(a\mid x,y)=
 \frac{\gcd(x^2+a y^2,n)^\theta}
 {\displaystyle\sum_{b\in(\mathbb Z/n)^\times}
       \gcd(x^2+b y^2,n)^\theta},
 \qquad a\in(\mathbb Z/n)^\times.
 \tag{2}
\]
This operation is defined even when the input row was not sampled from (1). It preserves the input generator exactly.

Set \(B=\gcd((xy)^L,n)\) and \(C=n/B\), computing the power modulo \(n\). These are coprime full-support factors. At each prime of \(B\), exactly one coordinate is a nonunit, so \(x^2+a y^2\) is a unit for every unit \(a\). Draw \(a_B\) uniformly among units modulo \(B\). On \(C\), both coordinates are units. Put \(t=x/y\bmod C\); the remaining law is proportional to
\[
                         \gcd(t^2+a,C)^\theta.                    \tag{3}
\]
Empty CRT components require no draw.

Use an exact fixed-center projective sampler on \(C\), with line weight \(\gcd(v,C)^\theta\) for \((u:v)\). Reject unless \(u\) and \(a=v/u-t^2\) are both units. Every accepted line has the unique affine coordinate \(q=v/u\), and gives exactly one admissible action \(a=q-t^2\). Its weight is precisely (3).

Here is a uniform rejection bound. At \(p^e\Vert C\), the fixed-center counts at depths \(j=0,\ldots,e\) are
\[
 c_0=p^e,\qquad c_j=(p-1)p^{e-j-1}\ (0<j<e),\qquad c_e=1.
 \tag{4}
\]
Every positive-depth line is accepted. At depth zero the accepted count is \((p-2)p^{e-1}\): the affine \(q\) must avoid both zero and \(t^2\) modulo \(p\). Thus local acceptance is at least \(1-2/p\), independently of the exponent. If \(h=\omega(C)\), ordering the odd primes gives \(p_i\ge i+2\) and
\[
 \Pr(\text{accept})\ge\prod_{p\mid C}(1-2/p)
       \ge\prod_{i=1}^h\frac{i}{i+2}
       =\frac{2}{(h+1)(h+2)}.
 \tag{5}
\]
CRT with \(a_B\) returns the exact conditional action (2). No conditional normalizer is evaluated.

Consequently every acquired fixed-center exponent source transfers to (2), with an \(O(L^2)\) retry factor and polynomial arithmetic overhead; its exponent representation and precision costs are retained. At exponent two, draw a uniform primitive pair, complement its fixed-center depth, and complete a uniform fixed-center line at that depth, as in the linked source. This is a gate-free polynomial-expected-time implementation of (2). A supplied depth suffices for completion: on its full support use an affine line \((1:Dv)\) with \(v\) uniform among the appropriate units, and on the coprime complement use \((u:1)\) with uniform \(u\). No factorization is required.

## 2. An explicit exponent-two local law and a second implementation

On the unit chart put \(q=t^2+a\). The unnormalized weights for \(j=\min(v_p(q),e)\) at exponent two are
\[
 w_0=(p-2)p^{e-1},\qquad
 w_j=(p-1)p^{e+j-1}\quad(0<j<e),\qquad w_e=p^{2e}.
 \tag{6}
\]
Their sum and the probability of a nonzero \(q\bmod p^e\) are
\[
 Z=p^{2e-1}(p+1)-2p^{e-1},\qquad
 \varepsilon_p=\frac{p^{2e-1}-2p^{e-1}}{Z}<\frac1p.
 \tag{7}
\]
Thus one ordinary uniform-gcd ticket gives another exact implementation. Draw \(U\bmod C\) uniformly and trial-factor \(\gcd(U,C)\). The candidate events \(p\mid U\) are independent over the bases and have probabilities \(1/p\). At each candidate retain it with probability \(p\varepsilon_p\). The resulting independent selected primes are precisely the sites where \(q\ne0\bmod p^e\). The exponent \(e\) is found by division into \(C\). At a selected site choose \(j<e\) from the rational weights (6) and a uniform \(q\) in that stratum. At \(j=0\), exclude \(q\equiv t^2\pmod p\); this rejection has acceptance at least \(1/2\). Set \(q=0\) on the unfactored complement and reconstruct \(a=q-t^2\) by CRT.

Trial factoring the ticket costs \(O((1+\sum_{p\mid\gcd(U,C)}p)\operatorname{poly}(L))\), so its expectation is polynomial: each term \(p\) is paid with probability \(1/p\). All local tables have at most \(L+1\) entries and rational coefficients of polynomial bit length. This implementation may perform expensive work on rare tapes; the implementation in Section 1 does not need those prime searches.

## 3. Keeping the actual quadratic value while changing the action and row

Suppose both coordinates of the supplied generator are units. Write
\[
                    t=x/y,\qquad q=t^2+a\pmod n.
\]
Draw \(t'\) uniformly from the units modulo \(n\), rejecting unless \(a'=q-(t')^2\) is a unit. Keep the physical \(y\) and return
\[
               x'=yt',\qquad y'=y,\qquad a'=q-(t')^2.
 \tag{8}
\]
The old and new outputs satisfy the exact congruence
\[
                    Q_{a'}(x',y')=y^2q=Q_a(x,y)\pmod n.
 \tag{9}
\]
In particular this is a coupled physical draw; the quadratic value is not replaced by a synthetic variable.

At a prime \(p\ge5\), at most two of the \(p-1\) unit residues for \(t'\) are forbidden. At \(p=3\), existence of the old unit \(t\) with \(q-t^2\) a unit excludes \(q=1\pmod3\), so no unit residue is forbidden. If \(h'\) is the number of prime bases at least five, ordering them gives \(p_i\ge i+4\). Therefore
\[
 \Pr(\text{accept})\ge
 \prod_{\substack{p\mid n\\p\ge5}}\frac{p-3}{p-1}
 \ge\prod_{i=1}^{h'}\frac{i+1}{i+3}
 =\frac{6}{(h'+2)(h'+3)}.
 \tag{10}
\]
Uniform unit proposals themselves cost polynomial expected time. Unit tests and the operations in (8) have \(O(L)\)-bit operands. Thus (8) costs polynomial expected work on every feasible supplied input, with no factors or normalization oracle.

For every exponent, this is the true conditional refresh of \(t\) given \(q,y\) in the restriction of (1) to unit coordinates: in these coordinates the weight is \(\gcd(q,n)^\theta\), independent of \(t\), and the only remaining conditions are that \(t\) and \(q-t^2\) are units. Keeping a conditional variable and replacing the other by its exact conditional law preserves that restricted distribution.

This restriction is acquired cheaply at exponent two. From the counts in the linked source and (7), the local probability that both coordinates are units under \(\Pi_2\) is
\[
                        1-\frac{2}{p^e(p+1)}.                    \tag{11}
\]
Its product is at least \(1/3\), since the sum of its deficits is at most
\(\sum_{k\ge3}2/[k(k+1)]=2/3\). Rejecting an ordinary \(\Pi_2\) draw until its coordinates are units therefore costs at most three trials on average. The action refresh in Section 1 and the move (8) each preserve this restricted law. Their conditional output contracts remain valid on adaptively supplied feasible inputs. State-dependent selection between the two transitions is not, by itself, asserted to preserve the stationary distribution.

## 4. What the acquired moves change

The same-row action refresh genuinely changes the depth, whereas the quadratic-value move retains it. Put \(\nu_p(j)=w_j/Z\) from (6). On the unit-coordinate sector, every action refresh has depth law \(\prod_{p\mid n}\nu_p\), independently of the retained \(t\) and of the earlier outputs. Thus successive refreshed depth vectors are independent innovations, even when any number of value-preserving moves are inserted using the observed history. Stopping rules do not turn the stopped sequence into unconditioned independent draws.

There is a related explicit kernel on all rows. First use the existing uniform action-row completion at the written old depth, then apply Section 1. At a positive old local depth both coordinates are units. At old depth zero they are both units with probability \((p-2)/p\); otherwise the depth remains zero for every action. The resulting local transition is
\[
 K(j,\cdot)=\nu_p\quad(j>0),\qquad
 K(0,\cdot)=(1-2/p)\nu_p+(2/p)\delta_0.
 \tag{12}
\]
Its only possible nonzero eigenvalue other than one is
\((2/p)(1-\nu_p(0))\le2/p\). This is an actual inexpensive mixing transition for the already acquired exponent-two law. It does not move the stationary depth weights toward the critical law.

For clarity, consider the following declared readout experiment. Start on the unit chart with a supplied unit \(t_0\), \(a_0=-t_0^2\), hence \(q=0\). Perform at most \(T\) action or value-preserving refreshes. Test the returned depths for a proper gcd, and compare returned chart coordinates and actions using only the gcds of \(t_i-t_j\), \(t_i+t_j\), and \(a_i-a_j\). Until the first action refresh with a nonzero \(q\) at some prime-power component, every value-preserving move draws a fresh uniform unit \(t\), and every action equals \(-t^2\). By (7), the probability of that first departure is at most \(T\sum_{p\mid n}1/p\). Before a departure, conditional on the past at a requested value-preserving move, its fresh \(t\) is uniform. Each comparison against an earlier state therefore vanishes modulo a prime with probability at most \(2/(p-1)\); repeated identical states give only a global zero or a unit in these tests. A union bound gives
\[
 \Pr(\text{a proper divisor from this output menu})
       \ll (T+T^2)\sum_{p\mid n}\frac1p.
 \tag{13}
\]
This remains valid for a history-dependent ordering of the moves with the stated cap. It is only a bound for the declared output readout, not for arbitrary processing of the transcript or for unrelated gcds during an implementation.

On a balanced squarefree semiprime, the proper-depth probability at one action refresh is \(\Theta(1/p+1/q)\). The new refreshes are genuinely acquired correlated operations, but neither their exact normalization nor their fast local mixing supplies constant factor visibility at quarter-scale work. A normalized row refresh at a fixed action remains a different operation.

The two constructions and their local invoices were developed in joint discussion.


## 5. A growing bank with one shared quadratic value

Let \(r\ge1\) unit slopes \(t_1,\ldots,t_r\bmod n\) be written. The exact conditional law
\[
 \Pr(q\mid t_1,\ldots,t_r)\ \propto\
 \gcd(q,n)^2\prod_{i=1}^r
             {\bf1}_{\gcd(q-t_i^2,n)=1}                         \tag{14}
\]
has a polynomial-expected-work sampler in \(r,L\). Draw a fixed-center exponent-two line \((U:V)\), reject unless \(U\) is a unit, and put \(q=V/U\). Reject unless every \(a_i=q-t_i^2\) is a unit. The accepted affine line has weight exactly \(\gcd(q,n)^2\). Moreover the proposal atom \((1:0)\), always accepted, has mass
\[
                       \prod_{p\mid n}\frac{p}{p+1}
                              \ge\frac1{L+1}.                  \tag{15}
\]
Thus neither the number of masks nor a hidden normalizer causes an exponential retry cost. Return every actual pair \((a_i,(t_i,1))\); all of their quadratic values equal \(q\).

There is also a full joint version with density
\[
 \Pr(q,t_1,\ldots,t_r)\ \propto\
 \gcd(q,n)^2\prod_i
      {\bf1}_{t_i\in U(n)}{\bf1}_{q-t_i^2\in U(n)}.             \tag{16}
\]
On **each** proposal draw all slopes independently and uniformly from \(U(n)\), independently of the proposed fixed-center line, and apply the same tests. Redraw the slopes as well as the line after a rejection. The atom in (15) pays this joint rejection too. Fixing the slopes from an initial draw and then using (14) instead produces a different joint law, with a conditional normalizer divided out. The numerical \(r\) is charged, as are the \(r\) returned rows. If physical generators with unit scale are desired, draw one common uniform unit \(y\) and return \((yt_i,y)\); their actual quadratic values all equal \(y^2q\), and each marginal generator is uniform. The common scale is part of this stated coupling.

Even the restriction \(q\in U(n)\) of either law is directly acquired, although it can be rare in the original law. This is the condition \(\gcd(q,n)=1\), not merely \(q\ne0\bmod n\).

For (14), put \(Y=4rL\). Trial division finds all prime bases \(p\le Y\) and their full powers, in \(\operatorname{poly}(r,L)\) work. At a named \(p^e\), draw uniform unit \(q\) until all \(q-t_i^2\) are units. Every nonsquare \(q\bmod p\) passes, so acceptance is at least one half. On the remaining unfactored cofactor \(C\), propose uniform unit \(q\) and test all masks. Every prime there exceeds \(Y\). The rejection probability is at most
\[
          \sum_{p\mid C}\frac{r}{p-1}
                      \le\frac{rL}{Y-1}<\frac12.               \tag{17}
\]
CRT joins the independent uniform local allowed residues. Because the weight \(\gcd(q,n)^2\) is identically one on this restriction, this is exactly (14) conditioned on \(q\) being a unit.

The random-slopes law (16) conditioned on unit \(q\) has an equally direct sampler. At a named odd prime, the number of allowed unit slopes modulo \(p\), for a fixed unit \(q\), is \(p-1\) if \(q\) is a nonsquare and \(p-3\) if it is a square. Choose these two \(q\)-classes with weights \((p-1)^r\) and \((p-3)^r\), respectively. Then draw uniform \(q\) in the chosen class and independent uniform allowed slopes, lifting all higher digits uniformly. The square class has zero weight at \(p=3\); for \(p\ge5\), each conditional slope rejection accepts at least one half. These integer weights have \(O(rL)\) bits. On \(C\), jointly propose \(q,t_1,\ldots,t_r\) as independent uniform units and reject any failed mask. The same union bound (17) gives acceptance at least one half. CRT gives the full joint conditional law, without enumerating tuples or local sign patterns.

The unit-value constructions always have depth one. They do not select a proper nonunit value, choose independently hidden eigenline signs at a fixed action, or acquire the critical action law.

