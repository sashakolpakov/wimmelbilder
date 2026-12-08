# Quadratic address masks and binary state size

The literal address mask for a quadratic unit count can require a large exact linear state space even modulo two. The same calculation bounds the degree volume of any rational diagonal that reproduces the address sequence. It does not bound an algorithm for the total count, a succinct nonlinear representation, or the cost of following one compressed state. Individual addresses are already evaluable by a gcd. [Variable unit-count source](variable-quadratic-unit-counts-factor-every-input.md) · [Required count precision](precision-and-walsh-receivers-for-quadratic-unit-counts.md)

Let N>1 be odd, let a be a unit modulo N, and define the periodic sequence
\[
 f(x)=\mathbf1_{\gcd(x^2-a,N)=1},\qquad x\ge0.
\]
Only in the proof, let S be the distinct primes p dividing N for which a is a square modulo p, and put Q=\prod_{p\in S}p. An empty product is one. For p in S choose either nonzero square root r_p of a modulo p. Then
\[
 f(x)=\prod_{p\in S}\bigl(1-\mathbf1_{x=r_p\bmod p}
                              -\mathbf1_{x=-r_p\bmod p}\bigr).
                                                        \tag{1}
\]
Prime multiplicities and primes outside S introduce no further address restrictions. In particular Q is a period. Its definition is not a method for obtaining it without the input factorization.

## Full Fourier support in characteristic two

Work over an algebraic closure of F_2, which contains all odd-order roots of unity. For one selected prime p let f_p be its local factor in (1). Its Fourier value at the trivial character is p-2=1 in F_2. At a nontrivial p-th root zeta the value is
\[
                 \zeta^{r_p}+\zeta^{-r_p}\ne0.            \tag{2}
\]
Indeed equality to zero would imply zeta^{2r_p}=1; the odd prime p divides neither 2 nor r_p. The complete constant sum at a nontrivial character is zero, giving (2).

The Chinese remainder theorem identifies the additive group modulo Q with the product of the prime additive groups. Equation (1) is a tensor product of their local masks, so its complete Fourier transform is the product of the local transforms. Every Fourier value is nonzero. The Fourier change of basis is invertible because Q is odd. Consequently the Q by Q matrix
\[
                  C_{u,v}=f(u+v\bmod Q)                 \tag{3}
\]
has rank exactly Q over F_2. Negating one index converts it to the usual circulant convention without changing rank. The assertion also holds for Q=1.

Put A(z)=\sum_{j=0}^{Q-1}f(j)z^j in F_2[z]. Its value at each Q-th root is a nonzero Fourier value. The polynomial 1-z^Q is squarefree, since Q is odd. Hence
\[
 \gcd(A(z),1-z^Q)=1,\qquad
 \sum_{n\ge0}f(n)z^n=\frac{A(z)}{1-z^Q}                 \tag{4}
\]
is a reduced fraction. The reduced rational denominator has degree Q, the least period is Q, and the least order of an eventual scalar linear recurrence over F_2 is Q. These conclusions concern the full address sequence, including when N has repeated prime factors.

## Binary sections and finite address blocks

For k>=0 and 0<=b<2^k let f_{k,b}(n)=f(2^k n+b). Every such sequence is Q-periodic, so the F_2-vector space spanned by all binary sections has dimension at most Q. Choose k with 2^k>=Q and use b=0,...,Q-1. The evaluation matrix
\[
            \bigl(f(2^k n+b)\bigr)_{0\le n,b<Q}          \tag{5}
\]
has rank Q: multiplication by 2^k permutes the row residues in (3). These sections are independent. Thus the binary-section span has dimension exactly Q.

In particular a finite automaton reading binary digits from the units end needs at least Q states for this full sequence: the Q equal-length prefixes in (5) leave distinct remaining sequences. Any exact linear digit representation with a d-dimensional state also has d>=Q. More generally, the conclusion applies directly to a cut representation
\[
                     f(2^k n+b)=\ell_n(v_b),             \tag{6}
\]
where v_b lies in a d-dimensional F_2-vector space and each ell_n is linear. The matrix rank in (5) is at most d. A linear representation over Z/2^j Z has the same obstruction after reduction modulo two. No linearity assertion is made for an arbitrary succinct state description.

A large cut already occurs within the finite address range used by the count. Suppose N=pq with distinct odd primes p<q, and S={p}. Let B be the largest power of two strictly below p, so p/2<B<p. The p by B block
\[
                    M_{n,b}=f(Bn+b),\qquad
                    0\le n<p,\quad0\le b<B             \tag{7}
\]
uses only addresses below Bp<p^2<N. The rows run through every residue modulo p; its B columns are distinct columns of the invertible p by p matrix (3). Therefore rank M=B. Any exact linear cut representation for these finite addresses needs dimension at least B. This also gives a B-state lower bound for a digit automaton with the usual leading-zero convention at this fixed digit cut, in either reading direction. The linear-cut statement (7) needs no convention about input encodings.

For balanced p,q this is a numerical N^{1/2} scale. It rules out compiling the literal mask into an explicit linear state space of quarter-exponential dimension. It does not say that evaluating an implicitly described transition, or returning the sum at one endpoint, costs that dimension.

## A degree-volume bound for rational diagonals

Suppose a sequence g(n) over F_2 is the diagonal of a rational function U/V in m variables, with V(0)=1. Let
\[
 h_i=\max(\deg_{z_i}U,\deg_{z_i}V,0),\qquad
                         D=\prod_{i=1}^m(h_i+1).
\]
For b=0,1, the multivariate section operator Lambda_b keeps monomials whose exponents are all congruent to b modulo two and halves those exponents after subtracting b. Frobenius gives the exact identity
\[
                  \Lambda_b(U/V)=\Lambda_b(UV)/V.       \tag{8}
\]
Indeed V(z)^2=V(z_1^2,...,z_m^2), and a section commutes with multiplication by a power series in the squared variables. If a numerator has coordinate degrees at most h_i, its updated numerator in (8) also does: its degree in coordinate i is at most floor((h_i+deg_{z_i}V-b)/2)<=h_i.

All iterated section numerators therefore lie in one D-dimensional polynomial space. Taking the diagonal of a numerator divided by V is linear, and taking a diagonal commutes with these common-digit sections. The binary-section span of g has dimension at most D. If g(n)=f(n) for every n, (5) forces
\[
                              D\ge Q.                  \tag{9}
\]
Even if equality is required only for 0<=n<N, the mixed balanced branch in (7) forces D>=B>p/2. In fact the b-th column of (7) is obtained by evaluating the section numerator for b at p coefficient functionals; its rank is at most D. Later coefficients of g need not agree with the periodic mask for this finite version.

Thus fixed-variable rational diagonals with all coordinate degrees polynomial in log N cannot represent this full finite mask uniformly. Increasing the number of variables, using high binary-encoded degrees, or storing a numerator sparsely is not excluded. Equations (8)-(9) give a lower bound on the dimension of this explicit linear coefficient model, not on the length of every symbolic description or on every coefficient algorithm. The standard finite-automaton construction for rational diagonals takes the rational expression as supplied input and constructs its reachable states; it does not obtain such an input from the gcd predicate. [Rowland and Yassawi, Theorem 2.1, Algorithm 1 and Remark 2.2](https://arxiv.org/pdf/1310.8635#page=6)

## Why this is not a count lower bound

The desired output is K_a(N)=\sum_{x=0}^{N-1}f(x), with a precision requirement that can be much weaker than an address-by-address representation. Already modulo two,
\[
 K_a(N)=\prod_{p^e\Vert N}
 \begin{cases}p^{e-1}(p-2),&p\in S,\\p^e,&p\notin S\end{cases}
                         \equiv1\pmod2.                \tag{10}
\]
On the mixed semiprime branch of (7), K_a(N)=N-2q also gives K_a(N)=-N modulo four. Thus the large mask rank coexists with cheap low-precision aggregate outputs. In addition, each individual f(x) is evaluable in polynomial bit time by its defining gcd, despite the large explicit digit-state space.

The existing binomial Cartier calculation similarly distinguishes a compact symbolic numerator update from an acquired terminal coefficient. The periodic cyclic-quotient calculation permits compact section descriptions outright. Neither is contradicted by the present rank statement. [Binomial numerator updates](../wimmelbilder/notes/binomial-cartier-sections.md) · [Compact periodic sections](cheap-jets-and-parity-sections-of-cyclic-quotients.md)

No quarter-cost evaluator for the required count residues is supplied here, and no obstruction to a direct aggregate evaluator is asserted. Eleven fixed small input/parameter pairs checked the period, polynomial gcd, full circulant rank, section rank and odd count parity. Five mixed semiprime pairs also checked the finite block rank and the modulo-four aggregate. The checks use supplied toy inputs and do not evaluate any growing-input source.
