# Public quadratic Lucas reduction for the diagonal five-kernel section

With smoothness bound 8,192 and three written centers, the direct diagonal of the two vertical five-kernel sections split **19/48** small ordinary products and **0/28** hard RSA challenges. The archived one-start Jacobi-selected torus comparator also split 19/48 and 0/28. The two sources shared four small successes and split 34 distinct small inputs between them. On the four structured high-bit smooth-successor controls the diagonal split one and the ordinary torus split all four.

## What the two curve sections test

Let $u^2=10+6\sqrt5$, $v^2=10-6\sqrt5$, $s=uv$ and $U(c;u)=(c+u)/(c-u)$. For $c=1,2,3$ verify that $a=c^4-20c^2-80$ is a unit. Then
$$U(c;u)U(c;v)
 =\frac{c^2+s+c(u+v)}{c^2+s-c(u+v)},\qquad
 Z=\operatorname{Tr}(U(c;u)U(c;v))=
 \frac{2(c^4+20c^2-80+4c^2s)}{a},\quad s^2=-80.$$
Here $\operatorname{Tr}(z)=z+1/z$. Replacing $v$ by $-v$ conjugates $s$ and gives the quotient orientation. For any unit pair $A,B$,
$$(\operatorname{Tr}(AB)-2)(\operatorname{Tr}(A/B)-2)
  =(\operatorname{Tr}(A)-\operatorname{Tr}(B))^2.$$
Consequently $\operatorname{Norm}_s(V_e(Z)-2)$ equals the square of the difference of the two original powered traces. It is the negative of the original norm of that difference, because the two traces are conjugate. This identity holds over the composite base ring as soon as the denominator is a unit. It turns the complete same-center equality into one Lucas trace in a quadratic algebra. The experiment uses no other curve center pair.

## Modulus-only comparison

The same manifest interleaves one of each of the 28 historical, hard and size-matched cases, with the four structured controls inserted at the registered positions. Each row also has the same three quadratic lanes and original archived Jacobi-negative scalar origin. The quadratic clocks are $L=\operatorname{lcm}(1,\ldots,8192)$ and $(n^4-1)L$. The scalar comparator uses precisely $\gcd(V_{\operatorname{oddpart}(L)}(2(x^2-1)/(x^2+1)),n)$, with the first eligible origin from the archived SHAKE stream. Every counted proper divisor passed exact division.

| Input panel | Curve diagonal splits | Ordinary torus splits | Curve CPU s | Ordinary torus CPU s |
|---|---:|---:|---:|---:|
| Small, generated | 19/48 | 19/48 | 0.45 | 0.06 |
| Historical solved | 0/28 | 0/28 | 2.41 | 0.26 |
| Hard RSA | 0/28 | 0/28 | 9.30 | 0.82 |
| Generated size-matched | 0/28 | 0/28 | 9.33 | 0.83 |
| Structured smooth successors | 1/4 | 4/4 | 3.17 | 0.24 |
| Sanity input 247 | 0/1 | 1/1 | 0.01 | <0.01 |

The diagonal split structured control A-1024. On generated small-5, $n=2{,}773{,}913$, $c=1$, the sign-adjusted quartic norm and direct quadratic Lucas norm independently give 1,624,657 at the smooth clock and 1,700,188 at the extended clock. Each yields the verified factor 1,481.

Every one of the 84 lifted diagonal norms on the hard panel had gcd exactly one. Thus at each prime divisor, for every one of the three centers and both product orientations, the order of $(U(c;u)U(c;\pm v))^{n^4-1}$ exceeds 8,192: any order up to that bound divides $L$. This conclusion is available from $n$ alone. The corresponding 84/84 norms are units on both the historical and generated panels as well.

The [pre-run freeze](cm-five-dual-freeze.json) records the public manifest and the two exact implementations. The [sealed outcomes](cm-five-dual-seal.json) contain per-input divisors and separately charged CPU times. The [137 original input-only records](cm-five-dual-rows.jsonl) have SHA-256 a4437d52e672cd1ebb614299771de19cdc83d01596f230b98ab8800364b79892. The factorization of a structured input has its own row and contributes zero to the hard-challenge total.

## How a native factor can enter

For a native prime $r>5$ write $d=u+v$, so $d^2=20+2s$. The dual Cayley element at a unit center $c$ is determined by $c+s/c$ through $(c+s/c+d)/(c+s/c-d)$. When $-5$ is a square modulo $r$, each of the two roots $s$ gives a cyclic group of order $M_s=r-\chi_r(20+2s)$. Each dual element has at most two written preimages. For a uniform center in $\mathbb F_r$, at exponent $e$ the chance of a regular identity on at least one branch is therefore at most $\min(1,2\sum_s\gcd(e,M_s)/r)$. The same bound also counts $c=0$ if the map is extended projectively: its dual value is the identity and no nonzero $c$ maps to this value.

When $-5$ is a nonsquare, the two choices of $s$ are conjugate and $c+s/c$ separates distinct nonzero written centers. Its two potential preimages have product $s$, outside $\mathbb F_r$. In this case $\operatorname{Norm}_{\mathbb F_{r^2}/\mathbb F_r}(20+2s)=720=144\cdot 5$ gives a single group of order $M=r^2-\chi_r(5)$ and the probability bound $\min(1,\gcd(e,M)/r)$. These are one-center Haar bounds; the benchmark uses the three deterministic centers $1,2,3$.

The three unsuccessful structured inputs show two different mechanisms directly in the sealed gcds. Every written center at both clocks has gcd $1$ on A-3072. On B-1024 and B-3072 every one has gcd $n$: the two powered kernel traces coincide on both hidden axes. The Jacobi-negative scalar comparator gives a proper divisor on all three. On A-1024 the three diagonal centers all give the same proper divisor at both clocks.

The [independent comparison and native group grade](cm-five-dual-grade.json) reproduced **318 exact quadratic/quartic norm residues at each smoothness bound**, covering both clocks, all 49 small/sanity inputs and the first four large cases. All four archived Jacobi-control records matched, including the chosen origin and powered trace. At each clock a whole native dual group is killed at exactly one prime of A-1024, both primes of B-1024 and B-3072, and neither prime of A-3072. This explains five forced prime axes and predicts the bilateral coincidences for every regular center on both B inputs.

Summed over all 28 historical factor pairs, the above bound on the expected number of inputs with any regular one-center identity is at most $5.26\cdot10^{-28}$ at either clock. On the 28 independently generated size-matched pairs the corresponding bound is $7.10\cdot10^{-134}$. Even without independence between centers, three marginally uniform choices cost at most three times each bound. These factor-aware bounds explain why changing the three center addresses at random offers little prospect on these particular panels. They concern the tested dual group, numerical random centers and regular identity test; the hard inputs received only the modulus-only gcd and order clearance above. The grade, generated after both public streams sealed, has SHA-256 `1841c18c29ae398e0ff1b3f0063af0ae7b7fdd6d30df4eb536fe390c36518e46`.

