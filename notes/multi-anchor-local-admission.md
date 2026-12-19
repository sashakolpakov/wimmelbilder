# Four anchors through the local character tests

Fix $N=pq$ for distinct primes $p,q>3$ and $t\ge4$. Let the pairwise differences of the integer nodes $a_i\equiv0\pmod{96}$ be units modulo $N$. Suppose the monic irreducible polynomial $f$ satisfies $f(a_i)=N^2$ and $f'(a_i)\equiv R_i^{-1}\pmod N$ for published unit squares $R_i=h_i^2\bmod N$. Write $F=\mathbb Q(\alpha)$, $f(\alpha)=0$ and $\gamma_i=a_i-\alpha$. Assume $f(T+1)$ is Eisenstein at three. Which subsets can represent a square in $F$? [Simultaneous original anchors](simultaneous-original-anchors.md)

**What must hold at each original node?** Fix $s\in\{p,q\}$. The simple root $a_j\bmod s$ lifts to a root $\alpha_j\in\mathbb Z_s$ of $f$ and determines a field embedding into $\mathbb Q_s$. Exact division gives

$$
 N^2=(a_j-\alpha_j)u_j,\qquad
 u_j=\frac{f(a_j)-f(\alpha_j)}{a_j-\alpha_j}
      \equiv f'(a_j)\equiv R_j^{-1}\pmod s.
$$

Thus $u_j$ is a square unit in $\mathbb Z_s$ by Hensel's lemma, so the diagonal factor $a_j-\alpha_j$ is a square in $\mathbb Q_s$. For $i\ne j$ the factor $a_i-\alpha_j$ is a unit with residue $a_i-a_j$. Let $A_s$ have zero diagonal and entry $(1-\chi_s(a_i-a_j))/2$ in row $j$, column $i$, where $\chi_s$ is the quadratic character. If $\prod_i\gamma_i^{e_i}$ is a global square, the binary vector $e$ satisfies $A_p e=A_q e=0$. At the prime over three, shifted Eisenstein gives residue field $\mathbb F_3$ and $\alpha\equiv1$. Every $\gamma_i$ has residue $-1$. A global square therefore has even weight.

**What happens at consecutive nodes?** Set $a_i=96i$. Suppose one prime factor $s$ satisfies

$$
 s\equiv-1\pmod{8\prod_{3\le\ell\le\max(t-1,3),\ \ell\ {\rm prime}}\ell}.
$$

Then $\chi_s(2)=1$, $\chi_s(-1)=-1$, and $\chi_s(\ell)=1$ for every odd prime in the product by quadratic reciprocity. Every positive difference has character $+1$ and every negative difference character $-1$. The matrix $A_s$ has ones strictly below its diagonal and zeros elsewhere, so its kernel is spanned by the last coordinate vector. Imposing even weight leaves zero. This excludes **every nonempty square relation** for this field law on such inputs, for all allowed derivative data. The congruence is a condition on one prime and the chosen $t$.

**Can a single public node law pass these tests at each fixed input?** Trial-divide through $4096(t+1)^2$, handling small inputs directly. On a continuing input draw $U_1,\ldots,U_t$ independently and uniformly modulo $N$ and set $a_i=96[U_i]_N$ with representatives in $[0,N)$. Check gcds of all pairwise differences with $N$. Return a proper gcd and regard a whole-modulus collision as a miss. These draws take expected polynomial bit work in $t$ and $\log N$. All nodes vanish modulo 96, have $O(\log N)$ bits, and the node selection uses independent coins before any private square roots are drawn. Thus conditioning on its public gates preserves the independent full fibers of subsequent private roots.

Take $e=(1,1,1,1,0,\ldots,0)$. Put $E_s=\{a_i\text{ pairwise distinct mod }s,\ A_s e=0\}$. The CRT makes the two lists of residues independent and uniform over $\mathbb F_p^t$ and $\mathbb F_q^t$. Consequently

$$
 \Pr(E_p\cap E_q)=\Pr(E_p)\Pr(E_q)\ \ge\ 2^{-11}4^{-t}.
$$

Here $E_p\cap E_q$ includes every difference gate, and $e$ already has even weight. The event need not be recognized by the sampler.

**What is the finite-field count?** Fix $s$ and write $\eta=\chi_s(-1)$. Among the first four nodes prescribe every forward sign $\chi_s(a_j-a_i)$ for $i<j$ to be $+1$, except for the pair $(2,4)$ where it is $\eta$. In row $j$, changing the orientation on the $j-1$ smaller indices contributes $\eta^{j-1}$. The prescribed incident forward signs contribute $\eta$ in rows 2 and 4, giving product $+1$ in all four rows.

Given $k\le3$ distinct previous nodes $u_i$, and any prescribed signs $\sigma_i$, sum $2^{-k}\prod_{i=1}^k(1+\sigma_i\chi_s(x-u_i))$ over $x$. Away from the $k$ nodes this is the exact indicator. At the nodes it is between zero and one. Each nonempty subset of $h$ linear factors yields a squarefree polynomial whose complete quadratic-character sum has absolute value at most $(h-1)\sqrt s$. The count is at least $s/2^k-k\sqrt s-k$, hence at least $s/2^{k+1}$ for $1\le k\le3$ in the guarded range. The first node is unrestricted. The first four nodes thus have the prescribed signs and are distinct with probability at least $2^{-9}$. [Weil, On Some Exponential Sums](https://doi.org/10.1073/pnas.34.5.204)

For each later node the required sign is $\chi_s(\prod_{i=1}^4(x-a_i))=1$. The polynomial has four distinct roots, so at least $(s-4-3\sqrt s)/2$ residues satisfy the test. Excluding previous nodes loses at most $t$ additional residues. Since $s>4096(t+1)^2$, the conditional probability is at least $(1-1/(4t))/2$. Multiplying these lower bounds for both fields gives

$$
 2^{-18}4^{-(t-4)}(1-1/(4t))^{2(t-4)}\ \ge\ 2^{-11}4^{-t}
$$

by Bernoulli's inequality. This is an inverse-quasipolynomial lower bound for the specified **local** event when $t=(\log n)^{O(1)}$ and $n=\lceil\log_2 N\rceil$. It gives no lower bound for global squarehood in $F$.

**Would prescribing the square identity solve the derivative condition?** For $P(T)=\prod_i(T-a_i)$ consider $f=B^2-PM^2$. Exact node values $f(a_i)=N^2$ require $B(a_i)=\pm N$. Hence

$$
 f'(a_i)\equiv-P'(a_i)M(a_i)^2\equiv R_i^{-1}\pmod N.
$$

This requires an actual modular square root of $-1/(R_iP'(a_i))$ at each node, with a public construction preserving the original private fibers. For four selected nodes $-P'(a_i)=\prod_{j\ne i}(a_j-a_i)$, whose character is positive on the event above. Knowing the two local characters still supplies no such public square root. For a proposed $P$ consisting only of the four selected factors, every further node also has its own value and derivative constraints. The local count does not solve these interpolation conditions.

**Can one keep the same four-coordinate parity when $t$ is polynomial in $n$?** There is a different node law with constant local passage probability. Replace the trial-division cutoff by $2^{17}(t+1)^3$. Draw just the first four nodes as above, test the six differences, and put $c_i=a_1-a_i$ for $i=2,3,4$. Over either residue field, the substitutions

$$
 u=1/(x-a_1),\qquad v=y/(x-a_1)^2
$$

take $y^2=\prod_{i=1}^4(x-a_i)$ to the elliptic curve $E:v^2=\prod_{i=2}^4(1+c_i u)$. Denote its point $(0,1)$ by $P$ and its group identity by $O$. The two points with $u=0$ are $P,-P$. Its points with $v=0$ are the three affine points of order two.

For $k=2,\ldots,t-3$ use the node with residue $x_k=a_1+1/u([k]P)$. It has the explicit square certificate $y_k=v([k]P)/u([k]P)^2$. Over each prime $s$, if $\operatorname{ord}_s(P)>2(t+1)$, none of the listed multiples is $O$, $P$, $-P$ or of order two. Their $u$-coordinates are distinct since two equal coordinates give equal or opposite points. Consequently all $t$ nodes are distinct, and at every new row the desired product of four differences is $y_k^2\ne0$ modulo $s$.

These operations are public over $\mathbb Z/N$. The six initial differences are units. Writing $d=c_2c_3c_4$, rescale $(u,v)$ to $(du,dv)$ to obtain a monic Weierstrass cubic with no linear or mixed term in its second coordinate. Compute $2P$ by doubling and successive multiples by adding $P$ with the chord formula. Test all denominators by gcd, including $u([k]P)$. A proper gcd returns a factor and a whole-modulus zero is a miss. On the long-order events all these denominators are units. Lift each new residue $x_k$ to $96[96^{-1}x_k]_N$ before interpolation. The geometry uses $O(t^2)$ group and gcd operations including all pair checks, with polynomial written size. It precedes all sampling of private roots.

**How often does the construction have sufficiently large order?** Work at a single prime $s$, conditional on distinct first four nodes. The ordered triple $\theta_i=-1/c_i$ for $i=2,3,4$ ranges uniformly over distinct nonzero field elements. Indeed, given $a_1$, the three nonzero differences range uniformly over ordered triples without repetition. Fix $\delta_3=\theta_3-\theta_2$ and $\delta_4=\theta_4-\theta_2$. There remain exactly $s-3$ choices of $\theta_2$. Put $z=u-\theta_2$. The translated curve has equation

$$
 v^2=d\,z(z-\delta_3)(z-\delta_4).
$$

As $\theta_2$ varies, rescaling $v$ identifies each curve over $\mathbb F_s$ with one of two fixed curves, indexed by the squareclass of $d$. The rescaling preserves $z$. The distinguished point has coordinate $z=-\theta_2$, so distinct choices give distinct coordinates. A curve has at most $k^2$ points killed by $k$, since the multiplication-by-$k$ morphism has degree $k^2$. For $K=2(t+1)$ this gives the conditional bound

$$
 \Pr_s(\operatorname{ord}(P)\le K\mid\text{distinct first four})
 \le\frac{2\sum_{k=1}^K k^2}{s-3}\le\frac{2K^3}{s-3}<2^{-10}.
$$

The torsion bound uses the degree of the multiplication morphism, not a
distributional assumption on a point in a fixed curve.
[Sutherland, multiplication-by-$k$ theorem](https://math.mit.edu/classes/18.783/2023/LectureSlides5.pdf#page=18)

This bound is uniform in the pair of fixed differences. The prescribed first-four sign event, including distinctness, has unconditioned probability at least $2^{-9}$. Subtract the short-order mass. At each prime the joint sign and long-order event has probability at least $2^{-10}$, without an independence hypothesis between order and signs. The two primes have independent initial lists by CRT. Thus the tailored law gives distinct nodes and $A_pe=A_qe=0$ with raw probability at least **$2^{-20}$ for every $t\ge4$** on the continuing inputs. The square relations on the quartic certify the later local rows. The question of global squarehood of $\gamma_1\gamma_2\gamma_3\gamma_4$ in the compiled number field remains.
