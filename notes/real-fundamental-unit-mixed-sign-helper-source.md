# Constant-mass helper fields for a fundamental-unit factor readout

This is a source and readout lemma. It does not acquire a fundamental unit, certify that an acquired unit is an odd power of one, or bound that acquisition cost.

Let $`N=pq`$ with distinct odd primes and $`n=\lceil\log_2N\rceil`$. The algorithm below acquires either a proper factor of $`N`$, or a known squarefree positive helper $`c`$, having one or two known prime factors and $`c\le\operatorname{poly}(n)`$, such that $`D=cN\equiv1\pmod8`$. Under the project's pinned universal zero-free strip, the probability of an earlier factor or of a field whose fundamental positive norm-$`+1`$ unit has mixed scalar signs modulo $`p,q`$ is at least $`1/6`$. All rejected helper proposals are charged.

## 1. The exact unit obstruction to a global sign

In $`O=\mathbb Z[\sqrt D]`$, write the least unit greater than one with norm $`+1`$ as


```math
\epsilon=x+y\sqrt D,\qquad x,y>0,\qquad x^2-Dy^2=1.
```


Because $`D\equiv1\pmod8`$, reduction modulo eight gives $`x`$ odd and $`4\mid y`$. The two coprime consecutive integers


```math
A=(x-1)/2,\qquad B=(x+1)/2
```


satisfy $`AB=D(y/2)^2`$. Since $`D`$ is squarefree, there are positive integers $`z_-,z_+`$ and complementary positive squarefree divisors $`d_-,d_+`$ with


```math
A=d_-z_-^2,\qquad B=d_+z_+^2,\qquad
 d_-d_+=D,\qquad z_-z_+=y/2.
 \tag{1}
```



The possibility $`d_+=1`$ would give
$`\epsilon=(z_++z_-\sqrt D)^2`$, where the smaller positive unit has norm $`+1`$, contradicting minimality. If $`d_-=1`$, then
$`\epsilon=(z_-+z_+\sqrt D)^2`$, where the smaller unit has norm $`-1`$. Thus if a norm-$`-1`$ unit is impossible, both $`d_-,d_+`$ are nontrivial.

A prime $`\ell\equiv3\pmod4`$ dividing $`D`$ excludes a norm-$`-1`$ unit by reduction of its norm equation modulo $`\ell`$. There is no maximal-order ambiguity: for $`D\equiv1\pmod8`$, every maximal-order unit is in $`O`$, since odd half-coordinates would give $`a^2-Db^2=\pm4`$, impossible modulo eight.

The scalar evaluation of $`\epsilon`$ is $`x\bmod N`$, a square root of one. If $`x\equiv+1\pmod N`$, both $`p,q`$ occur in $`d_-`$, hence $`d_+\mid c`$; moreover $`B\equiv1\pmod N`$, so $`d_+`$ is a quadratic residue at both input primes. If $`x\equiv-1\pmod N`$, then $`d_-\mid c`$, and $`A\equiv-1\pmod N`$ shows that $`-d_-`$ is a quadratic residue at both primes. Consequently, when norm-$`-1`$ units are impossible,


```math
\epsilon\bmod N\text{ has a global sign}
 \ \Longrightarrow\ \text{some nontrivial }d\mid c
 \text{ has }d\text{ or }-d\text{ quadratic-residue at both }p,q.
 \tag{2}
```


The factorization in (1) is used only in the proof. The algorithm does not factor $`x\pm1`$ or compute $`d_\pm`$.

## 2. Three sufficient helper patterns

For a single prime helper $`c\equiv N\pmod8`$, impose the publicly computable gate


```math
\left(\frac cN\right)=-1.
 \tag{3}
```



If $`p,q\equiv3\pmod4`$, a norm-$`-1`$ unit is impossible. Gate (3) makes the two Legendre signs of $`c`$ opposite. Negation flips both signs, so neither $`c`$ nor $`-c`$ is a residue at both primes. Every accepted helper in this case forces a mixed fundamental-unit sign.

If $`p,q`$ have different residues modulo four, then $`c\equiv3\pmod4`$, again excluding norm-$`-1`$ units. Let $`p_1`$ be the input prime congruent to one modulo four. The hidden condition


```math
(c/p_1)=-1
 \tag{4}
```


excludes both $`c`$ and $`-c`$ at that prime. Among the two sign patterns allowed by (3), exactly one satisfies (4).

If $`p,q\equiv1\pmod4`$, instead use $`c=rs`$ with distinct primes


```math
r\equiv3\pmod8,\qquad s\equiv3N\pmod8.
 \tag{5}
```


Both helpers are congruent to three modulo four and $`rs\equiv N\pmod8`$. A norm-$`-1`$ unit is impossible. Encode the two Legendre signs of a helper as a vector in $`\mathbb F_2^2`$, with one denoting a nonresidue. If the vectors of $`r,s`$ are linearly independent, the vectors of $`r,s,rs`$ are all nonzero. Since negation does not change either input-prime sign, every nontrivial divisor of $`c`$, with either sign, fails to be a residue somewhere. Equation (2) again forces a mixed fundamental-unit sign.

The algorithm knows only $`N\bmod4`$, not the two individual prime residues. For $`N\equiv3\pmod4`$, use the single-prime family (3). For $`N\equiv1\pmod4`$, choose with equal probability between that family and the pair family (5).

## 3. Acquiring the required prime laws from the pinned estimate

This section prices an explicit sampler, rather than assuming that hidden Legendre vectors are uniform. Use the pinned estimate in [the smoothed prime-ideal estimate](smoothed-prime-ideal-estimate.md), SHA-256 395dced2481c2b7f1a125afced64e6a309a1bb735f43c655ca2c92c784244938. It assumes every nontrivial zeta zero has real part at most $`\beta=31/32`$.

The four independent quadratic characters


```math
\chi_{-1},\quad \chi_2,\quad
 \chi_{p^*},\quad\chi_{q^*},\qquad
 p^*=(-1)^{(p-1)/2}p,\quad q^*=(-1)^{(q-1)/2}q
```


describe the residue modulo eight and the two signs $`(\ell/p),(\ell/q)`$ of an odd prime $`\ell\nmid N`$. Each nontrivial product corresponds to a quadratic field of discriminant at most $`8N`$. The primes and fields here are proof objects, not algorithmic inputs.

Put $`w(u)=u(1-u)`$ on $`[0,1]`$. For any of the sixteen character patterns $`\alpha`$, character expansion and the difference of the relevant quadratic and rational weighted zeta estimates give


```math
S_\alpha(X):=
 \sum_{\substack{\ell\le X\ {\rm prime}\\ \ell\nmid2N,\ {\rm pattern}(\ell)=\alpha}}
       (\log\ell)w(\ell/X)
 =\frac X{96}+E_\alpha(X),
```




```math
|E_\alpha(X)|\le50(n+3)X^{31/32}\qquad(X\ge2).
 \tag{6}
```


For the explicit constant: the averaged sixteen zeta errors are at most $`20(n+6)X^{31/32}`$; deleting powers supported on $`2pq`$ costs at most $`2(n+1)`$; deleting remaining prime powers of exponent at least two costs at most $`\tfrac14\sqrt X\log X`$. These terms fit the displayed bound.

Choose the explicit polynomial cutoff and integer bit bound


```math
X=(10^6(n+3))^{64},\qquad B_X=\lceil\log_2X\rceil.
```


The cutoff is not enumerated. Draw an integer $`\ell`$ uniformly from $`1,\ldots,X`$, test primality, and check $`\gcd(\ell,N)`$. A proper gcd returns a factor. For a surviving prime, check the required public residue and, in the single-prime family, gate (3). Accept it with the exactly rational probability


```math
\frac{\lfloor\log_2\ell\rfloor\ \ell(X-\ell)}
      {B_X X^2}.
 \tag{7}
```


An exact uniform integer in $`0,\ldots,B_XX^2-1`$ implements this acceptance. Other proposals are discarded. The only character evaluation used by the sampler is the Jacobi symbol in (3), computable without factoring $`N`$.

Let $`T_\alpha(X)`$ be the prime sum with $`\log\ell`$ in (6) replaced by $`\lfloor\log_2\ell\rfloor`$. For $`\ell>\sqrt X`$, the relative replacement error is at most $`2\log2/\log X`$. For $`\ell\le\sqrt X`$, the total weight in $`S_\alpha`$ is at most $`\log X`$, using $`w(\ell/X)\le\ell/X`$ and summing over all integers. Equation (6) and the stated cutoff therefore give the concrete bounds


```math
0.99\,\frac X{96\log2}
 \le T_\alpha(X)\le
 1.01\,\frac X{96\log2}.
 \tag{8}
```


Indeed the relative error in (6) is below $`10^{-3}`$, $`2\log2/\log X<2\cdot10^{-3}`$, and $`96\log X/X<10^{-3}`$ for this $`X`$ and $`n\ge4`$.

Conditioned on a prescribed odd residue modulo eight, each hidden two-sign pattern thus has probability at least $`0.99/(4\cdot1.01)>0.24`$. With the additional Jacobi gate, each of the two allowed patterns has probability at least $`0.99/(2\cdot1.01)>0.49`$. As $`n\to\infty`$, these laws are respectively $`1/4+o(1)`$ and $`1/2+o(1)`$, uniformly for fixed inputs of that size.

The total raw acceptance probability in either prime sampler is bounded below by an absolute constant divided by $`\log X`$. Each trial costs polynomial work in $`n+\log X`$, including exact finite-range randomness, primality, gcd, Jacobi evaluation and (7). All failures are therefore paid in polynomial expected bit work.

For the pair family run the two prime samplers independently, and reject the entire pair if $`r=s`$. The largest accepted-prime atom is $`O(\log X/X)<1/2`$, so this rejection costs at most a constant factor. Linear independence of the two sign vectors already excludes $`r=s`$; consequently conditioning on distinctness cannot lower its probability. There are six ordered independent vector pairs, giving probability at least $`6(0.24)^2>1/3`$, and asymptotically $`3/8+o(1)`$.

All these laws can be defined in a comparison process that rejects a would-be factor prime and continues. The actual process agrees until such a prime gives a proper factor. This avoids any unjustified conditioning on survival: an accepted good helper in the comparison process implies that the actual process either already factored $`N`$ or returned that good helper.

## 4. Source probability and the exact readout scope

For mixed input-prime residues, the single-prime supplier satisfies (4) with probability greater than $`0.49`$, before counting earlier factors. For two input primes congruent to three modulo four, the single-prime branch is always good and is chosen with probability one half. For two input primes congruent to one modulo four, the pair branch is chosen with probability one half and is good with probability greater than one third. Thus uniformly for every fixed distinct odd semiprime,


```math
\Pr\{\text{earlier proper factor, or mixed fundamental-unit field}\}
 \ge\frac16.
 \tag{9}
```


All helpers are known primes or products of two distinct known primes, are coprime to $`N`$ on a living branch, and satisfy $`c\le X^2=\operatorname{poly}(n)`$.

On a good field, the scalar $`x\bmod N`$ of the fundamental positive norm-$`+1`$ unit is a mixed root of one, so $`\gcd(x-1,N)`$ is a proper factor. The same is true for any supplied unit $`\pm\epsilon^k`$ with $`k`$ odd, positive or negative. This is a deterministic sign conclusion once the unit is acquired; it uses no fresh protected-root fiber.

If $`k`$ is even, $`\epsilon^k\bmod N`$ is the global sign $`+1`$, and an overall minus sign remains global. Therefore an arbitrary returned norm-one unit is not sufficient. The probability of the source event (9) cannot be multiplied by an unrelated marginal unit-acquisition or odd-exponent probability without a joint argument. This note supplies no fundamental-unit algorithm, regulator bound, odd-exponent certificate, or cost for evaluating an unacquired unit. It supplies a constant-mass field source and the precise successful zero-tag readout once that remaining acquisition is made.
