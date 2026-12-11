# Factoring with factored neighbors in a short window

December 11, 2026

Suppose a factoring algorithm can use the complete factorizations of both neighbors of its input, or even of most integers in a short interval around it. We give a condition under which supplying this information preserves the all-input complexity target. For both neighbors of an odd integer, one needs only linearly many smaller subproblems. A larger construction supplies every entry in a full primorial period that has a prime divisor below a public cutoff. The fraction of omitted entries tends to zero. In each case the remaining problem is to construct a factoring algorithm that succeeds with the specified table on every composite input.

## The neighbor table

Write $L(n)=\lceil\log_2(2n)\rceil$ and

$$
Q(L)=L^{1/4}(\log(2+L))^{3/4}.
$$

All unmarked logarithms are natural. The target is expected bit complexity $\exp(O(Q(L(n))))=L_n[1/4,O(1)]$. A verified factoring algorithm returns an exact prime factorization. Outputs can be checked by multiplication and polynomial-time primality tests.

Fix a nondecreasing, efficiently computable integer radius $H(n)\ge1$ with $\log(2H(n))=O(Q(L(n)))$. Fix nested, publicly enumerable sets of primes ${\cal P}(n)$ such that

$$
  2\in{\cal P}(n),\qquad
  |{\cal P}(n)|\log(2+L(n))=O(Q(L(n))).
$$

Assume their enumeration and the bit lengths of their elements fit within the target. For an odd input $n$, the table contains the complete factorization of every positive $n+c\ge2$ with $0<|c|\le H(n)$ that is divisible by at least one prime in ${\cal P}(n)$. Admissibility is decidable by division. The table may be restricted to any subset of these offsets whose membership can be decided at target cost.

**Theorem.** Ordinary all-input factoring attains the target if and only if there is a uniform algorithm attaining it on every odd composite with access to this table. The algorithm may request entries adaptively. For the reverse reduction it suffices that its expected bit cost with the exact table, counting the cost of reading replies, is bounded uniformly by the stated target.

**Proof.** An ordinary complete factoring algorithm can ignore the table. It can also produce the table explicitly by at most $2H(n)$ calls on integers of bit length $O(L(n))$.

For the other direction, start at $N\ge2$, and freeze $H=H(N)$ for counting states. Factor any state $m\le4H+2$ directly by trial division. At a larger even state, divide by two and restore that factor on return. Return immediately on primes. At a remaining odd composite $m$, build the exact table before invoking the conditional algorithm. For an admissible neighbor $m+c$, select any public prime $s\in{\cal P}(m)$ dividing it and request the factorization of

$$
                         m'=(m+c)/s .
$$

Restoring $s$ gives the complete reply. Since $m>4H+2$ and $s\ge2$, every child is smaller than its parent. One may strip a whole power of $s$ in the same step. Use $s=2,c=0$ for an even state. Memoize complete factorizations by the integer value of the state.

Along any path, let $D$ be the product of its divisors $s$. At every depth the current integer has the form $m=N/D+e$ with $|e|<H$. Indeed a new error is $(e+c)/s$, with $|c|\le H$, $s\ge2$, and initial error zero. At a state above the trial-division cutoff, $m-H>1$, so $D\le N$. All primes of $D$ belong to ${\cal P}(N)$ by nesting. There are at most

$$
       (1+L(N))^{|{\cal P}(N)|}
$$

such denominators, by counting their prime exponents. Each admits at most $2H+1$ integer states. The product of these bounds is $\exp(O(Q(L(N))))$. Each state has at most $2H+1$ children. Direct work on terminal children is polynomial in $H+L(N)$, including repeated requests. Tables, factorizations and the memoization data fit within the same total bit budget. With fresh randomness at each conditional call, its expected cost is uniformly bounded given the verified replies. Summing over the bounded set of possible states gives the result. A public rule demanding only some of the entries has the same proof. ∎

**Both immediate neighbors.** With ${\cal P}(n)=\{2\}$ and $H(n)=1$, the algorithm may be promised the complete prime factorizations of $n-1$ and $n+1$ together. The cumulative denominator has the form $2^k\le N$ at nonterminal states, and $|m-N/2^k|<1$. Hence the two recursions together have $O(\log N)$ distinct states. With larger radii the same argument supplies all odd offsets of an odd input in $O(H(N)\log N)$ nonterminal states.

## A dense, explicit choice of offsets

Take $L=L(n)$, $t=\lceil\log_2(2+L)\rceil$, and $y=\max(2,\lfloor(Lt^3)^{1/4}\rfloor)$. Let ${\cal P}(n)$ be the primes up to $y$ and take the radius $H(n)=P_y=\prod_{p\le y}p$. These are monotone choices. For completeness, the primes between $u$ and $2u$ divide $\binom{2u}{u}\le4^u$ for integral $u\ge1$. Summing over dyadic intervals gives $\log P_y=O(y)$. Counting primes separately below and above $\sqrt y$ then gives $\pi(y)=O(y/\log y)$. Since $y\asymp Q(L)$, both bounds needed in the theorem hold.

The offsets $1,\ldots,P_y$ form a complete period modulo $P_y$, as do the negative offsets on sufficiently large inputs. The proportion in either period omitted by the divisibility rule is exactly

$$
 \frac{\varphi(P_y)}{P_y}=\prod_{p\le y}(1-1/p)
 \ \le\ \left(\sum_{j\le y}\frac1j\right)^{-1}.
$$

The inequality follows by expanding the reciprocal Euler product, which includes every integer $j\le y$. Thus the conditional algorithm may use complete factorizations on a proportion $1-O(1/\log y)$ of the entire short window. The rule names precisely which offsets are supplied, including many even offsets of odd inputs. A specific missing rough neighbor can still be essential to a proposed algorithm.

## When a proper split suffices

With a complete factorization in hand, one can always produce a split for which each composite child is at most $m^{2/3}$. If a prime factor is at least $m^{1/3}$, take that prime as one child. Otherwise multiply prime factors, with multiplicity, until their product first reaches $m^{1/3}$. This product and its complement are both at most $m^{2/3}$.

The theorem also holds if the conditional routine returns a verified proper split at each odd composite and every returned **composite** child has size at most $m^\alpha$ for some fixed $0<\alpha<1$. Prime children of any size are allowed. For this version, process the neighbor states of a starting input in increasing order so that all of their tables are available. When a conditional split at one of those states returns a composite child, use a fresh invocation of the whole procedure to complete that child's factorization. The child is at most $N^\alpha$. Even-state divisions are accounted for within the neighbor recursion itself.

In one invocation the expected local cost and the number of new invocations are each at most $\exp(CQ(L))$ for a uniform $C$. The worst expected complete cost $T(L)$ for inputs of bit length at most $L$ consequently satisfies

$$
       1+T(L)\ \le\ \exp(C'Q(L))\bigl(1+T(\lceil\alpha L\rceil+2)\bigr)
$$

above a fixed base threshold. For any fixed $\beta\in(\alpha,1)$, the smaller argument is at most $\beta L$ for large $L$, and $Q(\beta L)\le\beta^{1/4}Q(L)$. Iteration gives $\log(1+T(L))=O(Q(L))$. For an unrestricted proper split, recursive composite children can lie outside the counted neighbor states with bit lengths close to the parent's. That case needs a separate cost bound.

**Adaptive factorizations of smaller integers.** The conditional algorithm may also request the complete factorization of any integer $2\le v\le m^\alpha$ of its choice for a fixed $\alpha<1$. Charge at least one step per query and charge the cost of reading its reply in the local budget. This extra facility can be combined with the neighbor table and either output contract above. Across one neighbor computation the expected number of such queries is at most $\exp(O(Q(L)))$. Given the history at a query, fresh recursion costs at most $T(\lceil\alpha L\rceil+2)$ in expectation. Summing the conditional expectations gives the same recurrence. For example, a routine may inspect the complete prime factorizations of every nonzero $|x^2-m|$ with $x=\lceil\sqrt m\rceil+j$ and $0\le j\le\exp(CQ(L(m)))$. Values equal to one have empty factorization. For fixed $C$, these integers are at most $m^{1/2+o(1)}$, and a fixed $\alpha>1/2$ suffices for large $m$. This supplies the arithmetic data for testing relations among these values. Their ability to produce a proper factor on every input is a further condition.

## A way to use one entry

For a balanced semiprime $N=pq$, suppose $t$ is a prime of $N-9$ with $p\equiv q\equiv3\pmod t$. Then $t^2\mid(p-3)(q-3)$, so $3(p+q)\equiv N+9\pmod{t^2}$. For $t>3$, the full factorization of $N-9$ lets one try $t$ among at most $L(N)$ primes. A fixed balance bound places $p+q$ in an interval of length $O(\sqrt N)$. At $t\ge N^{1/4}\exp(-O(Q(L(N))))$, the progression has only $\exp(O(Q(L(N))))$ candidates there, and an integer-square test on $(p+q)^2-4N$ verifies a split. One can cap the work by trying only prime divisors above the chosen public cutoff. Since $N-9$ is even for odd $N>9$, it is an admissible entry as soon as the radius reaches nine. This example explains the value of a supplied factorization on a particular input. An all-input conditional routine must also succeed when no such marker exists and on the composite inputs generated during descent.

The original predecessor argument divides $n-1$ by its full power of two. The joint discussion supplied the two-sided recursion, the shifted $N-9$ example and independent checks of the state count and split recursion. The dense-window argument adds the prime reservoir and the primorial choice of radius.
