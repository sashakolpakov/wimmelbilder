# Sampling coprime rough pairs in a short strip around a modular hyperbola

Alexander Kolpakov — Thanksgiving 2026

Put $X=\lfloor\sqrt n\rfloor$ for an integer $n\ge3$. Let $M\ge2$ be coprime to $n$, and let $a$ be an arbitrary unit modulo $M$. Consider integer pairs in the address $a$ satisfying
$$
 X\le u<2X,\qquad n\le uv\le n+XH,\qquad
 u\equiv a,\quad v\equiv n/a\pmod M.                              \tag{1}
$$
Take the integer height $H\ge0$. Impose both $(u,v)=1$ and the requirement that neither operand has a prime divisor at most $z$, for an integer $z\ge2$. These are surrogate candidate pairs; the exact-product subset is specified by $uv=n$. We give an exact sampler, including a terminating fallback for every empty cell. For fixed sufficiently large $s$, on the range
$$
 (\log(3X))^2\le z,\qquad M z^{s+1}\le H\le X/8,                   \tag{2}
$$
every unit address has nearly the same mass, with a quantitative error below. One may take $M,z,H$ of size $\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))$ simultaneously. The algorithms use $n$ itself, including its full integer value in the strip endpoints. No native factorization is an input.

## Exact pair generation at a supplied address or over all addresses

Let $J=1+\lceil H/M\rceil$. Draw $u$ uniformly from its address in $[X,2X)$, and draw $j$ uniformly from $0,\ldots,J-1$. Let $v_0$ be the first integer at least $n/u$ in the required residue class; propose $v=v_0+Mj$. Reject if the upper product bound fails, if the gcd is nontrivial, or if either coordinate fails the small-prime sieve. The vertical interval has length $XH/u\le H$. Each permitted pair thus has exactly one ticket, and every ticket has the same proposal probability. To obtain the pooled law across all addresses, draw $u$ uniformly in the entire horizontal interval and reject when $(u,M)>1$. In particular, externally choosing a uniform address and then sampling conditionally need not give the pooled law.

Let $T$ be the number of horizontal choices times $J$ and $C$ the number of permitted pairs for the requested law. When $T=0$ the cell is empty. Otherwise try at most $T$ independent proposals, then scan the $T$ tickets on failure, retaining a uniform permitted pair by reservoir sampling, or reporting emptiness. Both ways of returning a pair induce the same uniform law. When $C>0$ the expected number of inspected tickets is at most $T/C+T e^{-C}\le2T/C$; when $C=0$ it is at most $2T$. A sieve to $z$ and trial divisions give total bit work at most $(1+\text{tickets inspected})\operatorname{poly}(z,\log(2+nM(H+1)))$. This is an invoice even at a thin or empty address. There is no assertion of polynomial work in $\log n$ when the scan can be long.

The companion standard-library Python implementation accepts the four integers $n,M,H,z$ and optionally an address. For example, run `python3 strip_sampler.py 150235091 31 512 13 --address 1`. Omitting the option selects the pooled law.

## The size of each address

Write $V=\prod_{r\le z,\ r\nmid M}(1-1/r)$ over primes $r$. Thus $V\gg1/\log(2z)$. We record precisely the estimate used for small-prime sieving. In any interval of real length $W$ in a specified unit class modulo $M$, the number of $z$-rough integers is
$$
 \frac{W V}{M}\bigl(1+O( s^{-s/2})\bigr)+O(z^s+1)                 \tag{3}
$$
for every sufficiently large fixed real $s$. The implied constants are absolute for the dimension-one sieve here. For squarefree $d$ made up of the allowed sieve primes the raw divisible count is $W/(Md)+O(1)$ by CRT. Apply the upper and lower fundamental-lemma weights of level $D=z^s$, which have absolute value at most one. Their weighted main terms differ relatively from $V$ by $O(s^{-s/2})$ and the total remainder is $O(D+1)$. Omitting primes dividing $M$ only improves the dimension-one product-ratio upper bound required by the lemma. Replacing the strict sieve cutoff by a cutoff immediately above $z$ gives the same statement. [Kurlberg, Lester and Rosenzweig, Theorem 2.2, stating the fundamental lemma from Friedlander and Iwaniec](https://kurlberg.github.io/eprints/2dscar.pdf#page=9)

Suppose $1\le H\le X/8$ and set
$$
 \eta=s^{-s/2}+\frac{M(z^s+1)}{HV}
          +\frac{\log(3X)}{z}+\frac{M\log(3X)}H .
$$
When the right side is sufficiently small, the number $C_a$ of accepted pairs at every unit address is
$$
 C_a=(\log 2)\frac{XH}{M^2}V^2(1+O(\eta)).                        \tag{4}
$$
Indeed (3) at the moving vertical interval counts $XHV/(uM)$ up to relative $O(s^{-s/2})$ and additive $O(z^s+1)$. In the horizontal interval, partial summation of (3) gives
$$
 \sum_{u\ \mathrm{rough},\ u\equiv a\ (M),\ X\le u<2X}\frac1u
 =\frac VM(\log2+O(s^{-s/2}))+O((z^s+1)/X).
$$
The rough horizontal count is $O(XV/M)$ in this range, which controls the sum of the vertical endpoint errors.

For a fixed surviving $u$, all its prime divisors $r$ exceed $z$ and are coprime to $M$. There are at most $\log(2X)/\log z$ of them. Each excludes at most $H/(Mr)+1$ vertical candidates through $r\mid v$. Comparing their total with the rough vertical count $\gg HV/M$ yields a relative loss $O(\log(3X)/z+M\log(3X)/H)$. This proves (4) with the full coprimality test. In (2), for each prescribed small constant tolerance first choose $s$ large enough and then take $X$ sufficiently large. For fixed $s$ the bound retains the stated $O(s^{-s/2})$ error as $X$ grows. At a supplied address the expected number of proposals is $O(V^{-2})$; pooling all unit cells costs $O((M/\varphi(M))V^{-2})$, by (4) and the raw ticket counts. The extra factor is at most $1+\log M$ up to an absolute constant, for example by the ordered-prime product. Therefore these are exact, quarter-scale samplers in the numerical range specified after (2).

The number of padded tickets is public. A single raw proposal therefore also gives the unbiased count estimate $T$ times its acceptance indicator. At a supplied address in (2), multiplicative Chernoff bounds give relative error at most $\delta$ with failure probability at most $\alpha$ using $O(V^{-2}\delta^{-2}\log(2/\alpha))$ proposals, for $0<\delta,\alpha<1$. One can use $O(\log^2(2z))$ in place of $V^{-2}$ without computing the product. For the pooled count include the factor $M/\varphi(M)$ or use its logarithmic upper bound. A bounded function of a uniformly accepted pair can likewise be averaged to additive error $\delta$ with $O(\delta^{-2}\log(2/\alpha))$ independent pairs. These estimates price an actual strip histogram at numerical precision; they measure the relaxed strip law.

## True addresses, verified gcds and a list-recovery test

Suppose now $n=pq$ with distinct primes $p,q\asymp X$. At any *chosen* address in (2), the probability that a coordinate immediately gives a proper gcd with $n$ is $O(M/(XV))$, with a constant depending on the balance bounds. Each horizontal native prime has $O(1)$ multiples in the horizontal range. Each such multiple has $O(HV/M)$ possible rough partners by (3). The vertical range is also contained in $[X/2,2X]$ for sufficiently large $X$. Fixing any vertical multiple restricts $u$ to an interval of length $O(H)$ in its specified class, so the same argument applies backwards. Divide by (4). This estimate holds conditional on any preceding choices of the address when the next pair is sampled afresh. On a given address at most two pairs can have exact product $n$ for sufficiently large $X$, giving probability $O(M^2/(XHV^2))$. In contrast, if $XH<M$, the product congruence forces $uv=n$. For example $M=2,a=1,H=0$ can then return a true factor whenever a pair of odd native primes survives the prescribed interval and sieve. The ticket bound in that thin regime can be of order $X$.

For a prime address modulus $M=\ell\nmid n$, a pooled pair supplies the totient guess $n+1-u-v\bmod\ell$. It is correct exactly at $u\equiv p$ or $q\bmod\ell$, since $(u-p)(u-q)\equiv0$ there. This is about a residue guess: a correct address can contain pairs of wrong integer product. Each sum residue has at most two addresses; by (4), each address has probability at most $C/\ell$ in the pooled law, uniformly in $n$. To choose $k_\ell$ distinct guesses, discard duplicate sums until the preassigned size is reached; assume the size does not exceed the image. Before $k_\ell\le c\ell$ guesses the discarded mass is at most $2C k_\ell/\ell\le1/2$ for small enough absolute $c$. Consequently each prime is correctly covered with probability $O(k_\ell/\ell)$, also trivially for larger sizes. The conclusion describes these draws and this duplicate rule. A general postprocessing operation using the exact integer $n$ could use other information.

For contrast with the positive sampler, consider the sufficient lattice certificate for totient recovery from auxiliary residue lists. There $A=\log_2(2n)$, $B=\sum k_\ell\log_2\ell$, and $G$ is the sum of $\log_2\ell$ over the primes whose list contains the true residue. The certificate requires $B\ge A$ and $G>4\sqrt{AB}$. [Auxiliary-prime counts and the list-agreement inequality](https://github.com/sashakolpakov/wimmelbilder/blob/657b928af6ca2f03050f9c236c7d0a664517da4f/research/2026-12-12-113440-342242Z-hourly-0ab22f720c4e/cyclic-quadrics-and-auxiliary-prime-count-residues.md)

Take distinct primes in $[Y,2Y]$ satisfying (2), choosing the physical height as needed and choosing the list sizes before the draws. Then $\mathbb E G\ll B/Y$. If the experiments at distinct auxiliary primes are independent, the probability of the certificate is at most $\exp(-c_0A)$ for large $n,Y$ with $B\ge A$, for an absolute $c_0>0$. To see this, divide $G$ by $\log_2(2Y)$. Its independent nonnegative summands are bounded by one. The exponential Markov bound for a sum of such variables, at upper threshold $h$ above mean $\mu$, gives $(e\mu/h)^h$. At $h=4\sqrt{AB}/\log_2(2Y)$, the negative log of that bound is at least a constant times
$$
   \frac{At}{\log(2Y)}\log(cY/t),\qquad t=\sqrt{B/A}.
$$
By the elementary Chebyshev prime sum, $B=O(Y^2)$, hence $1\le t\le C'Y/\sqrt A$. For large $A$ the expression $t\log(cY/t)$ is increasing throughout this interval and its minimum is $\log(cY)$. Independent quarter-scale retries still have negligible total success probability for this certificate. Without independence across auxiliaries the first-moment bound remains. Neither estimate precludes another decoding rule or another source of auxiliary residues.

## Finite checks

Two enumeration orders agreed on 1,396 unit-address tables across 60 parameter choices, including 64,240 accepted pair incidences counted across overlapping tests. On $n=150235091$, $M=31$, $z=13$, $H=512$, all 30 addresses were feasible. The 4,932 coprime pairs had cell sizes 152 through 176; seven pairs gave a proper gcd and one had exact product. Excluding common primes removed 79 of 5,011 rough pairs. At height zero the larger prime provided the unique physical pair. The composite $10125$ had empty exact-product cells at $M=17,z=13$. These small examples check enumeration, including small heights outside the uniform asymptotic guarantee (2).

The separate executable check compared the full multiset of 3,198 proposal tickets against direct physical enumeration for 424 addressed and pooled laws. It tested termination on 203 empty supports and forced 337 individual outputs through the fallback reservoir. All recorded checks passed; the finite checks use the displayed small test inputs and make no numerical assertion about the absolute constants of the sieve.
