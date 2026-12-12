# Square-norm targets and fresh prime pivots in class-square samples

This note separates two questions about the public target obtained by squaring a uniform ideal class. An explicit infinite family has a square leading norm and a specified odd-order half, yet its induced root is the ordinary integer root. Separately, on arbitrary rough odd inputs, target-cost banks of fresh raw class-square samples almost surely have no ordinary square dependency among their native-unit leading norms. The latter statement permits adaptive choices and rejection of fresh samples. It does not apply to words formed from previously acquired classes.

## 1. A synchronized square norm with an exact order-five half

Choose any prime \(t\equiv151\pmod{588}\), and put
\[
 N=(t^5-9)/2,\qquad
 O=\mathbb Z[\theta],\quad \theta^2=-2N,\qquad \alpha=3+\theta.
\]
There are infinitely many such primes by the [prime number theorem in a fixed progression](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf). Then \(t\equiv7\pmod{12}\) and \(t\equiv4\pmod{49}\). Thus \(N\) is odd, \(N\equiv2\pmod3\), and
\[
 v_7(N)=1.
\]
The last assertion follows from \(4^5-9\equiv35\pmod{49}\). In particular \(N>7\) is composite and nonsquare.

The norm of \(\alpha\) is \(t^5\), its trace is six, and \((t,6N)=1\). The ideals \((\alpha)\) and \((\bar\alpha)\) are coprime: a common prime ideal would divide both the norm \(t^5\) and the trace six. Therefore
\[
 P=(t,\alpha),\qquad P^j=(t^j,\alpha)\ (1\le j\le5),
 \qquad P^5=(\alpha).
\]
These identities also follow locally by selecting the root \(\theta=-3\) at each prime power dividing \(t^5\). All these ideals are proper and invertible, since their norms are prime to the conductor. The forms for \(P\) and \(H=P^2\) are
\[
                    [t,-6,t^4],\qquad [t^2,-6,t^3].
\]
They are primitive, strictly reduced, and different from the principal form. Hence \([P]\) and \([H]\) both have exact order five. The unique odd-order half of \([H]\) is \([P]\).

Nevertheless \(H=P^2\) as integral ideals, so the normalized native root induced by this half for \(\operatorname{Nm}H=t^2\) is exactly \(t\) modulo global sign. Equivalently \(P^2\bar H=(t^2)\), and its scalar generator divided by \(\operatorname{Nm}P=t\) is \(t\). Comparing it with the ordinary square root yields no proper gcd. Since \(t\le N^{1/4}\), this family lies inside the small-square stratum for the fixed order of discriminant \(-8N\).

Moreover \((3/t)=-1\) and \((-2N/t)=(9/t)=1\), so this is a prime accepted by the one-of-two splitting test, in its \(-8N\) branch. This is a counterexample to the deterministic sufficiency of square leading norm, genus compatibility, and a specified odd-order half. It is not an obstruction to all algorithms on these inputs: the displayed inputs deliberately have the known factor seven, and no hard-input or density assertion is made. The prime-progression refinement was supplied by the connected-relations collaborator.

## 2. A finite counting bound for a prescribed prime support

For the rest of the note let \(N\) be odd, nonsquare and coprime to six. Write
\[
 L=\log N,\qquad Q=L^{1/4}(\log L)^{3/4}.
\]
Only sufficiently large \(N\) are considered in asymptotic estimates; a fixed finite initial range can be treated directly. For \(s\in\{2,6\}\), let \(D_s=4sN\), \(G_s=\operatorname{Pic}(\mathbb Z[\sqrt{-sN}])\), and
\[
 Y_s=\left\lfloor\sqrt{D_s/3}\right\rfloor.
\]
Every canonical primitive positive form in this order has leading norm at most \(Y_s\). For a leading norm \(a\) prime to \(N\), the number of primitive ideals of that norm is at most \(\tau(a)\). Indeed the conductor has support in \(N\). At an unramified split prime a primitive ideal chooses one of two branches; an inert prime cannot occur in a primitive ideal; a ramified prime has at most one choice. Thus the bound remains valid at the auxiliary primes two and three.

Let \(\mathcal P\) be any set of at most \(M\) primes. For \(B\ge e^{12}\), \(M+1\le B\), and
\[
                       \sigma=1-\frac3{\log B}\ge\frac34,
\]
Rankin's inequality gives
\[
\begin{split}
 \sum_{\substack{a\le Y\\ \operatorname{sf}(a)\ {\rm supported\ on}\ \mathcal P}}
       \tau(a)
 &\le Y^\sigma
 \prod_{p\in\mathcal P}(1-p^{-\sigma})^{-2}\\
 &\quad{}\times
 \prod_{p\notin\mathcal P}
       \frac{1+p^{-2\sigma}}{(1-p^{-2\sigma})^2}\\
 &\le Y\exp\left\{-\frac{3\log Y}{\log B}+O(\log B)\right\}.       \tag{1}
\end{split}
\]
Here \(\operatorname{sf}(a)\) denotes the product of primes having odd valuation in \(a\). The second Euler product is bounded uniformly for \(\sigma\ge3/4\). To bound the first one, replace its distinct primes by the smallest \(M\) integers at least two. Its logarithm is at most a constant times
\[
 \sum_{n=2}^{M+1}n^{-\sigma}\le
 1+\frac{B^{1-\sigma}-1}{1-\sigma}=O(\log B).
\]
No factorization of \(N\), or numerical identification of \(\mathcal P\), is used by this counting argument.

For comparison, the special event that \(a\) itself is a square has the simpler count
\[
 \#\{\text{canonical primitive ideals of native-unit square norm}\}
 \le\sum_{u\le\sqrt{Y_s}}\tau(u^2)
 \ll \sqrt{Y_s}(1+\log Y_s)^2.                              \tag{2}
\]
One can replace \(\tau(u^2)\) by \(2^{\omega(u)}\) here using primitivity at every unramified split prime, obtaining \(O(\sqrt{Y_s}\log Y_s)\). The weaker displayed bound suffices for the numerical exponent.

## 3. A paid adaptive fresh-sample theorem

Use the exact all-order raw class sampler. In order \(s\), each canonical class has the same known mass
\[
 \alpha_s=\frac1{8J_s Z_s},\qquad
 J_s=1+\left\lfloor\log_2\left\lfloor\sqrt{Y_s}\right\rfloor\right\rfloor,
 \qquad Z_s=2Y_s\lceil\log_2(2Y_s)\rceil.                    \tag{3}
\]
Each trial costs expected polynomial bit work. This formula includes nonmaximal orders and does not assume a class-number lower bound. See the [all-order descriptor sampler](https://github.com/sashakolpakov/wimmelbilder/blob/44aea42625accc73463ed25e3abe98aa9775ee4d/research/2026-12-10-105511-750594Z-hourly-66a6950c7c0f/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#exact-uniform-sampling-in-a-held-order).

After a successful raw draw \(g\), canonically reduce \(h=g^2\). A class \(h\in G_s^2\) has \(|G_s[2]|\) preimages. Thus its mass in this single raw experiment is precisely \(\alpha_s|G_s[2]|\). For the present orders,
\[
                   |G_2[2]|=2^{\omega(N)},\qquad
                   |G_6[2]|=2^{\omega(N)+1}.              \tag{4}
\]
These follow from the order genus formula; the odd conductor is supported on \(N\). [Ibukiyama, Proposition 3.4](https://arxiv.org/pdf/2303.14983#page=12).

Fix constants \(c_0,c_1\). Allow an adaptive algorithm to choose either field before each new raw trial, retain or reject its public result, and stop according to its history. Suppose its expected total number of raw trials is at most \(e^{c_0Q}\), and its retained bank is capped at \(e^{c_1Q}\) records. It may start with an arbitrary prescribed prime pool of at most \(e^{c_1Q}\) members. All retained norms are the canonical leading norms. Count only native-unit records; a nonunit leading norm is a separate direct gcd opportunity, which the theorem does not exclude.

Choose a fixed \(b>c_1+1\), put \(B=e^{bQ}\), with integer rounding as needed, and trial divide \(N\) through \(B\). This has target-scale cost. If it gives no proper factor, then
\[
                        \omega(N)\le L/\log B.
\]
At any stage let \(\mathcal P\) include the initial pool and every prime dividing an earlier retained norm. Its size is at most \(e^{c_1Q}(1+O(L))\), so \(M+1\le B\) for large \(N\). The algorithm need not compute this support.

Conditional on the entire preceding history, (1), (3) and (4) bound the probability that the current raw trial produces a native-unit target whose squarefree kernel is supported on \(\mathcal P\) by
\[
 \begin{split}
 \varepsilon_N
 &\le \exp\left\{\omega(N)\log2
             -\frac{3\log Y_s}{\log B}+O(\log B)\right\}\\
 &\le \exp\left\{-\left(\frac32-\log2\right)
                       \frac{L}{\log B}+O(Q)\right\}
   =\exp\{-\Omega(L/\log B)\}.                           \tag{5}
 \end{split}
\]
The estimate is uniform in the history, the field choice and the positions or sizes of the old primes. Since \(L/\log B\gg Q\), summing the conditional estimate over the trials reached before stopping shows that the probability of any such raw event is at most
\[
                         e^{c_0Q}\varepsilon_N
                         =\exp\{-\Omega(L/\log B)\}.     \tag{6}
\]
Formally sum the indicators of “trial \(j\) is reached and is bad” and use the tower property. This argument requires only the expected raw-trial bound, not a deterministic cap on the number of trials. Adaptive postselection of the current fresh result cannot increase the chance that a bad result ever appeared within this expected budget.

Except on the event in (6), every retained native-unit norm contains an odd-valued prime that divided none of the earlier retained norms or the initial pool. These are triangular pivots. In any nonempty subset of the bank, the last retained member supplies a prime of odd total valuation, since it occurs in none of the earlier members of that subset. Consequently no nonempty subset product is an ordinary rational square, even after multiplication by a number whose squarefree kernel is supported on the initial pool.

The result applies to fresh raw class samples, including a field chosen from the history and rejection based on the current public target. It does not cover new words made solely from old classes, arbitrary nonuniform class oracles, or a search that changes the canonical representative to a different represented integer. Such operations can have different norm laws. It also does not rule out a factor from a nonunit norm, a public invariant comparison not based on ordinary square products, or a useful exponent relation.

In particular no class-number assumption, exceptional-field deletion or independent winning-field assertion is hidden in (6). Charging raw trials supplies the needed point-mass bound directly.

The same estimate applies to \(C^2g^2\) when \(C\) is chosen before the fresh trial. More generally it covers a menu of at most \(e^{c_2Q}\) expressions \(C^2g^{2E}\) declared conditional on the earlier history, provided \(|G_s[2E]|/|G_s[2]|\le e^{c_3Q}\) throughout. For the triangular-bank conclusion, retain at most one expression per fresh seed; all menu tests use the support pool from before that trial. Each possible target now has raw mass \(\alpha_s|G_s[2E]|\); a union bound absorbs the menu and kernel factors in \(O(Q)\). Multiple correlated outputs from one seed are not asserted to have separate pivots. The written powering and composition work must still be paid. A translation chosen freely after inspecting the new class is not covered by this assertion.

There is also a direct bound for the canonical-nonunit exit when \(N\) is squarefree. Every native prime \(p\mid N\) is then ramified in the maximal order \(O_s\). A primitive ideal with norm divisible by \(p\) has a unique factor over \(p\); removing it bounds the number with norm at most \(Y_s\) by
\[
 \sum_{u\le Y_s/p}\tau(u)\le
          \frac{Y_s}{p}(1+\log Y_s).
\]
Consequently the probability that a fresh raw class-square trial has a nonunit canonical norm is at most
\[
       C\,\frac{2^{\omega(N)}}{\log N}
                       \sum_{p\mid N}\frac1p.            \tag{7}
\]
For balanced semiprimes this is \(O(N^{-1/2}/\log N)\). For these balanced inputs, over a target-cost expected number of fresh trials the same stopped-trial argument makes these canonical-gcd events rare. Formula (7) does not price internal arithmetic gcds, noncanonical representatives, or reused class words, and is not asserted here for non-squarefree \(N\).

## 4. Relation to the protected output

Conditional on a canonical public square \(h=g^2\), a uniform \(g\) is a uniform torsor for \(G_s[2]\). The full native-prime-power sign map is onto, so a private normalized root is uniform modulo global sign. That statement requires public representatives to be chosen from public data alone. Publishing the literal integral square of the private ideal can identify its integral half and destroy the asserted conditional law.

For a publicly produced square norm \(t^2\), the synchronized root \(t\) is available at once. A fresh uniform protected root above the same public record would split with probability \(1-2^{1-\omega(N)}\). The order-five family proves that an odd-order half can still select precisely the synchronized sheet. The fresh-bank estimate addresses a different issue: how often the canonical norms from paid fresh samples can create an ordinary square comparison at all. Neither statement provides an all-input quarter-scale relation supplier.

The family and the raw-trial formulation were obtained during the project's discussion of direct class-square sampling. The controlled translation and canonical-gcd refinements were proposed in that discussion. The exact source and its conditional rank receiver are treated separately in [Protected native roots from squared ideal classes](https://github.com/sashakolpakov/wimmelbilder/blob/56a2cd6de731a372820dedc2503bb8e1b7527a94/research/2026-12-12-055512-741295Z-hourly-cc1d163ad954/protected-native-roots-from-squared-ideal-classes.md). No numerical experiment is used in this note.
