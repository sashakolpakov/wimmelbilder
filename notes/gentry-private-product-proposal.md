# A private smooth product from the small modular square sampler

In the broad-band descent, replace each private shortest-vector attempt by one small-square proposal. Let $`n=\operatorname{bitlength}(N)`$, $`m_b=\operatorname{bitlength}(n)`$, $`k=\kappa d`$, $`e=e_0`$, and $`\Lambda_b=(\log 2)d m_b`$, with the scales of the [complete descent](sieved-box-complete-descent.md). The inverse good-shape probability has coefficient $`4\kappa/9`$ in $`\Lambda_b`$ units. Each successful shape represents its released square as $`A/1`$. Its prime factor records are obtained by one bounded small-prime test. The common field pool is drawn before the private attempts.

## A fixed private attempt

Use $`H=4\lceil\sqrt[3]{N}\rceil^2`$, computed with integer roots. Require $`2H<N`$. In the ideal attempt, use one Vallée proposal on the half representatives $`0\le h<N/2`$ whose centered square belongs to $`[-H,H)`$. The source uses Farey drawers and lattice lines, with a polynomial-time computation of the proposal probability $`P_h`$ for its sampled representative. There is an absolute lower bound $`c/S_H`$ on every $`P_h`$, where $`S_H`$ is the number of half representatives. The algorithm only needs its actual $`P_h`$. [Gentry, *The Geometry of Provable Security*, pp. 411–416](https://www.ionica.nl/wp-content/uploads/2019/04/the-LLL-Algorithms.pdf#page=419) · [Small-square sampler and sign convention](batched-square-relation-acquisition.md)

For every odd modulus, the number of full residues in this window is $`2H+O(\sqrt N\,\tau(N)(1+\log N))`$. Indeed the complete sum $`S(t)=\sum_{x\bmod N}e^{2\pi i t x^2/N}`$ satisfies $`|S(t)|^2=N\gcd(t,N)`$ by the bijection $`(x,y)\mapsto(x-y,x+y)`$. Fourier inversion of the interval gives main term $`2H`$. For $`1\le t\le N/2`$, the absolute interval coefficient before division by $`N`$ is $`O(N/t)`$. Summing the errors uses

```math
 \sum_{t\le N/2}\frac{\sqrt{\gcd(t,N)}}t
 \le (1+\log N)\sum_{a\mid N}a^{-1/2}.
```

Since $`\tau(N)=N^{o(1)}`$, we have $`S_H\le3H`$ eventually, including moduli with repeated prime factors.

Accept the representative with probability $`\min(1,P_*/P_h)`$, where $`P_*=1/(10n^2H)`$. Otherwise the whole slot fails. Eventually $`P_*\le c/S_H`$, so the ideal slot assigns exactly $`P_*`$ to each half representative. Reject zero and attach an independent fair sign to the others. Each permitted nonzero full root then has raw mass $`P_*/2`$. Compute its gcd with $`N`$ privately and return a verified proper divisor if present. For a unit keep the root in its own fixed-width private record and release its centered square. Require the square to be positive, writing it as the integer $`A`$, and require its complete factorization to be squarefree with at most $`2k`$ primes in the existing aligned broad bands. The slot may fail at each of these tests.

Use the fixed private schedule convention of the original E.5. The one-proposal Farey procedure takes a bounded polynomial number of arithmetic and uniform-index operations on polynomial-bit inputs (drawer selection, continued fractions, lattice-line selection, integer point counts and the per-point probability). No repeated Gentry correction is required. A uniform integer draw in a range of cardinality $`U`$ can instead use $`\operatorname{bitlength}(U)+2n`$ independent bits and reduction modulo $`U`$, with total variation at most $`2^{-2n}`$. A correction coin rounded to $`2n`$ fractional bits has the same error bound. Use fixed-width intervals and the source's computable proposal probabilities; zeros and the fair sign are handled separately. Simulate the resulting polynomial-time subroutine on a fixed padded circuit or by oblivious tape scans, then clear its temporary records. Only its failure, verified factor, or released square affects the public schedule. With polynomially many draws within each slot and $`\exp(O(\Lambda_b))`$ possible slots, the full epoch couples to the ideal source except with probability $`2^{-2n+o(n)}`$. Its worst-case work on a coupling discrepancy is $`\exp(O(\Lambda_b))`$ for the bounded descent. This also avoids a public timing selection on a private root.

## Number of good shapes

Fix a covered public pool with good prime population at least $`\delta 2^a/e`$ in each required dyadic band $`(2^a,2^{a+1}]`$, using $`\delta=1/100`$. Write $`h_N=2^{\omega(N)}`$ for the number of unit square roots of one modulo the odd current operand. As in the [broad-band private count](near-k-band-private-shapes.md), eventually each such population exceeds $`2h_N m^2`$ after the retained preprocessing. The algorithm uses neither the good sets nor $`h_N`$.

Use the following integers (all logarithmic floors here can be computed by bit lengths):

```math
 L=\lfloor \tfrac12\log_2(H-1)\rfloor,\quad
 r=\lfloor L/(e+1)\rfloor,\quad
 m=2\left\lceil\tfrac12\big(r+\lceil r/\operatorname{bitlength}(r)\rceil\big)\right\rceil,
 \quad t=\lfloor L/m\rfloor-1.
```

Take $`D_0'=\lfloor(e-t-1)/2\rfloor`$, $`Q'=2D_0'+1`$, and $`\gamma=\delta Q'/(4e)`$. The guards require $`r,D_0'\ge1`$, $`2m\le2k`$, $`t-D_0'\ge\lceil e/4\rceil`$, $`t+D_0'\le e-1`$ and $`e_1<\lceil e/4\rceil`$. They hold eventually: $`r\sim 2k/3`$, $`m/r=1+1/\operatorname{bitlength}(r)+O(1/r)`$, and $`e-t-1\sim e/\operatorname{bitlength}(r)`$. A failed finite guard uses the existing backup.

Form the family of products of $`m`$ distinct good primes from these bands whose band indices sum to $`mt`$. For counting, the number of ordered band words is at least $`(Q')^m/(mD_0'+1)`$ by pairing two reflected half words and applying Cauchy–Schwarz to their sums. In each word at least half its prime choices have no repetition, by the population bound. Each squarefree product has exactly $`m!`$ orderings. The maximum product is at most $`2^{m(t+1)}\le2^L`$, and $`mt>L-2m`$. Therefore the number $`S`$ of distinct products satisfies

```math
 S\ge\frac{2^L\gamma^m}{2(mD_0'+1)m!}.
```

At least $`S^2/h_N`$ ordered pairs have equal unit square class, by finite Cauchy–Schwarz. The fraction of products containing any given prime in its band is at most $`m`$ divided by that band's population, by permutation symmetry. A union over the primes of the first product shows that at most $`S^2/(2h_N)`$ ordered pairs share a prime. Each remaining equal-class pair gives a positive squarefree quadratic residue $`A\le2^{2L}<H`$ with $`2m`$ good prime factors. It has at most $`\binom{2m}{m}\le4^m`$ ordered decompositions into the two products. These integer products lie below $`N`$, so reducing them introduces no additional collisions.

Each resulting $`A`$ has $`h_N`$ full unit roots, each of mass $`P_*/2`$ in the ideal slot. Using $`2^{2L}\ge H/8`$, the raw good-shape probability exceeds the computable bound

```math
 p_{\rm new}=\frac{\gamma^{2m}}
 {4096 n^2(mD_0'+1)^2(m!)^2 4^m}.
```

Its numerator and denominator have polynomial bit length. As $`Q'/e\asymp1/\operatorname{bitlength}(r)`$, $`\log(p_{\rm new}^{-1})=2m\log m+O(m\log\log k+\log n)=(4\kappa/9+o(1))\Lambda_b`$. Counting equal-class pairs supplies the density of the independently sampled square; the sampler never has to find a root of a preselected product.

## Failed attempts, searches and the private tag

Use the original row-attempt ceiling $`\lceil32(\mathscr C+1)/p_{\rm new}\rceil`$. On every counted good shape the existing top jobs start at its $`2m`$ factors and have their original joint success allowance, conditional on the fixed good pool. The initial representation is exactly $`h^2\equiv A/1\pmod N`$. Append the signed relations for the prime factors of the numerator; the empty denominator contributes the identity. The rational and algebraic parity columns, retained norm corrections and E.4 reconstruction are unchanged. Completed rows keep distinct private records. Conditional on the entire ideal public transcript before the final multiplication, each retained slot still has an independent uniform root in its full fiber, including when two squares coincide. Thus the verified public square root gives the original factor probability $`1-2/h_N`$. For the implemented source the preceding coupling transfers the epoch success bound with negligible loss. All choices of retained rows and kernel vectors are public.

The new **private-coordinate** size guard is $`0<A<H<N`$; the bounded small-prime recognizer through $`2Y_0`$ costs the same per call as before, since $`A`$ has at most $`n`$ bits. Verify every reported prime and multiplicity and require residual one. No recursive complete factorization of $`A`$ is made. The $`\lceil\sqrt N\rceil`$ guard on a **raw field value** and all search-child cutoffs remain as in the complete proof. A failed private attempt costs at most one expensive coordinate test, even if its input is nonsmooth; each actual launched tree has at most $`2k`$ top requests. Retained rational records have at most $`n`$ initial value bits per occurrence as before.

The following upper count charges the searches launched by shapes outside the counted subfamily as well. Given the public history before any fresh slot, a launch requires a positive $`2Y_0`$-smooth unit below $`H`$. In the ideal law its probability is at most

```math
  (P_*/2)h_N\Psi(H,2Y_0).
```

Here $`u=\log H/\log(2Y_0)=(4\kappa/3+o(1))d`$. The same global smoothness bound and $`\rho(u)\le1/\lfloor u\rfloor!`$ used in the [frequency-energy descent](frequency-energy-complete-descent.md) give $`\Psi(H,2Y_0)/H\le\exp[-(4\kappa/9+o(1))\Lambda_b]`$. The original preliminary bounded small-prime screen costs $`\exp(o(\Lambda_b))`$. On operands with $`\omega(N)\le d\max(1,\lfloor\sqrt{m_b}\rfloor)`$, the factor $`h_N`$ contributes $`\exp(o(\Lambda_b))`$; on larger-$`\omega(N)`$ operands the screen misses a proper factor with probability at most $`2^{-n}`$, and the entire ensuing hard epoch costs at most $`\exp(O(\Lambda_b))`$. Bounded-predicate discrepancies retain their original union bound after updating the number of possible calls.

Across all slots, the raw private attempt coefficient is at most $`b+4\kappa/9`$, and the expected number of launched trees still has coefficient at most $`b`$. In the preceding five-term work bound only the private-test term changes, to $`b+4\kappa/9+g_0`$. The source change alone leaves the raw-point bottleneck of the displayed sieved-box tuple in place. The scope is the same fixed-input, assumption-relative complete descent as the linked proof.
