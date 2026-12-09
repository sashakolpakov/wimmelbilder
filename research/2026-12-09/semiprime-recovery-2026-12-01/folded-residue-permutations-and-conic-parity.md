# Folded residue permutations and conic parity

Folded doubling on the prime-support part of the ordinary half range has sign equal to the null-conic parity. Its value and inverse at a specified address take polynomial bit work. The sign of unrestricted folded multiplication has a public reciprocity formula, and the full twisted-inversion extension loses the informative unit sign on the distinct-semiprime branch \(N\equiv5\bmod8\). The restricted sign reduces to a filtered triangular count. [Conic orbit parity](orbit-parity-of-the-binary-norm-count.md) · [Public inversion counts for ordinary affine permutations](public-inversion-counts-and-short-local-relations.md)

Assume \(N>1\) is odd and squarefree and write \(H=(N-1)/2\). Represent each nonzero residue modulo sign by \(x\in\{1,\ldots,H\}\). For a unit \(a\bmod N\), let \(F_a(x)\) be the representative of \(ax\bmod N\) modulo sign. Put \(s(N)=\#\{p\mid N:p\equiv5\bmod8\}\). We use \((a/p)\) and \((a/N)\) for Legendre and Jacobi symbols.

## Scalar multiplication by support

The support of \(x\) is \(S=\{p\mid N:x\ne0\bmod p\}\). Under the Chinese remainder theorem its stratum is the finite abelian group
\[
    G_S=\left(\prod_{p\in S}\mathbb F_p^\times\right)/\langle(-1,\ldots,-1)\rangle .
\]
The action \(F_a\) on it is translation by the image of \(a\). A translation by an element of order \(e\) has \(|G_S|/e\) cycles of length \(e\). Its sign can be negative only if the 2-Sylow subgroup is nontrivial and cyclic, and is negative exactly when the element generates that 2-Sylow subgroup after projection.

For a singleton, the sign is \((a/p)\) if \(p\equiv1\bmod4\), and \(+1\) otherwise. Indeed the cyclic quotient has order \((p-1)/2\), and if that order is even the sign is the parity character of the exponent of a generator. For \(|S|\ge3\) the sign is always positive. Before the diagonal-sign quotient the 2-Sylow is \(\prod_{p\in S}C_{2^{v_2(p-1)}}\), with dimension \(|S|\) modulo its subgroup of doubles. Removing the diagonal element decreases this dimension by at most one. For a pair the possibilities are

| Prime classes modulo four | Sign on the pair support |
| --- | --- |
| both one | \(+1\) |
| \(p\) one, \(q\) three | \((a/p)\) |
| both three | \((a/p)(a/q)\) |

In the first row the diagonal element is itself a double, so the quotient has two independent coordinates modulo doubles. In the second row the relation removes the order-two coordinate at \(q\); eliminating it shifts a generator exponent at \(p\) by a multiple of \(2^{v_2(p-1)-1}\), which is even. In the third row the parity of the two generator exponents adds in the quotient.

Let \(m\) count the primes three modulo four. The exponent of each local sign \((a/p)\) in the sign of the full permutation is \(1+m\) for \(p\equiv1\bmod4\), and \(m-1\) for \(p\equiv3\bmod4\). These have the same parity. Therefore
\[
 \operatorname{sgn}(F_a)=
 \begin{cases}
 (a/N),&N\equiv1\bmod4,\\
 1,&N\equiv3\bmod4.
 \end{cases}                                                     \tag{1}
\]
This full sign takes polynomial bit work by the ordinary Jacobi algorithm.

On the set of vertices having a null-conic neighbor, the supports consist of nonempty sets of primes one modulo four. The same calculation gives \(\operatorname{sgn}(F_2)=(-1)^{s(N)}\) on that set, since all its multiple-prime strata have positive sign and \((2/p)\) is negative exactly for \(p\equiv5\bmod8\) among its singleton supports.

There is also an address test independent of conic membership. The set
\[
   S_1=\{1\le x\le H: N/\gcd(x,N)\text{ is prime}\}
\]
contains all and only the singleton supports. It is invariant under \(F_a\). Define a permutation of the full half range by applying \(F_2\) on \(S_1\) and fixing the other addresses. Its sign is \((-1)^{s(N)}\) for every odd squarefree \(N>1\). Evaluating the map or its inverse at a specified address uses a gcd, a primality test and a modular multiplication, all at polynomial bit cost in \(\log N\). On distinct-prime semiprimes \(S_1\) consists exactly of the nonunit addresses. Equation (1) uses the full action rather than this restricted action.

## Twisted inversion

For each address put \(d=\gcd(x,N)\), \(b=N/d\), and \(x=dy\). Define the folded twisted inverse by reducing \(a/y\bmod b\) modulo sign and multiplying the representative by \(d\). This is an involution on the full half range and preserves each support. On it, the twisted inverse is the product of \(F_a\) and the untwisted inverse.

Write \(r=\omega(N)\) and let \(r_+\) count the primes one modulo four. On \(G_S\), a fixed class of the untwisted inverse solves \(y^2=1\) or \(y^2=-1\) prior to the sign quotient. There are \(2^{|S|}\) roots for the first equation and \(2^{|S|}\) for the second if every prime in \(S\) is one modulo four. The root sets are disjoint and each pair \(\{y,-y\}\) contributes one class. The total number of fixed classes is therefore
\[
        \sum_{\varnothing\ne S}2^{|S|-1}
                  \bigl(1+{\bf1}_{S\subseteq\{p:p\equiv1\bmod4\}}\bigr)
                      =\frac{3^r+3^{r_+}-2}{2}.
\]
The full untwisted inverse has sign \((-1)^{(N+1-3^r-3^{r_+})/4}\), and twisting multiplies this by (1). The formula reduces the full sign to \(N\bmod8\) and the parities of \(r,r_+\). Their difference modulo two follows from \(N\bmod4\); when \(r=2\) all data for this full sign are public.

In particular, for \(N=pq\equiv5\bmod8\), the full untwisted inverse is odd, full \(F_2\) is odd, and the full inverse twisted by two is even on both branches. Its restriction to the unit classes has no fixed points because \((2/N)=(-2/N)=-1\), so its sign there is \((-1)^{\varphi(N)/4}\). This is positive for prime classes \(\{1,5\}\bmod8\) and negative for \(\{3,7\}\), the opposite of \((-1)^{s(N)}\). The singleton strata supply the compensating sign in the full action. In the four prime classes \(1,3,5,7\bmod8\) their fixed class counts for the twist by two are respectively \(2,1,0,1\) from \(y^2=\pm2\), and their signs are \(-,+,-,-\). If included, the zero address is a fixed point and changes none of these signs.

For squarefree \(N\), the full untwisted sign simplifies to \(\mu(N)(2/N)\) when \(N\equiv1\pmod4\), and to \(-(2/N)\) when \(N\equiv3\pmod4\). In the first case \(r_+\equiv r\pmod2\), giving \(3^r+3^{r_+}\equiv2+4r\pmod8\); in the second these parities differ and the sum is four modulo eight. This is an identity; evaluating the first branch still requires the displayed Möbius sign.

The fixed-point formula extends to every odd \(N=\prod p^{e_p}>1\). Put
\[
 A_N=\prod_{p\mid N}(1+2e_p),\qquad
 B_N=\prod_{p\mid N,\ p\equiv1\pmod4}(1+2e_p).
\]
In the stratum with \(b=N/\gcd(x,N)>1\), the folded unit group is \((\mathbb Z/b\mathbb Z)^\times/\{\pm1\}\). The equations \(y^2=1\) and \(y^2=-1\) have respectively \(2^{\omega(b)}\) roots and that many roots if all primes dividing \(b\) are one modulo four. This follows from the two simple roots at each eligible odd prime and their unique lifts to its powers. Dividing by two and summing over \(b\mid N\), \(b>1\), gives \((A_N+B_N-2)/2\) fixed classes. Consequently the full untwisted inverse has sign \((-1)^{(N+1-A_N-B_N)/4}\). This formula does not provide the factors or their multiplicities.

## The filtered inversion count

Let \(M=\lfloor H/2\rfloor\), and let \(S\subseteq\{1,\ldots,H\}\) be any \(F_2\)-invariant set. The outputs from \(x\le M\) are ascending even integers \(2x\), and those from \(x>M\) are descending odd integers \(N-2x\). Thus the exact inversion count of the restriction \(F_2|S\), in the natural order on \(S\), is
\[
 \binom{|S\cap(M,H]|}{2}
 +\sum_{i\in S\cap[1,M]}
        \#\{j\in S\cap(M,H]: i+j\ge H+1\}.                         \tag{2}
\]
The first term comes from pairs in the descending part, and the cross inequality follows from \(2i>N-2j\). For the full set the sum is \(\binom{M+1}{2}\), giving a direct binary evaluation consistent with (1). For the singleton-support filter the inequality is equally simple, but both addresses must pass the gcd and primality filter. The parity of (2) is the sign of the permutation that acts on \(S_1\) and fixes every other address, since extending a permutation by fixed points preserves its sign.

One direct computation of (2) scans all \(H\) positions for the filter and uses prefix counts for the triangular term. It uses \(O(N\operatorname{poly}(\log N))\) bit work. An alternative visits the cycles of the full pointwise permutation, also using \(O(N)\) addresses. With the primes supplied the sign reduces to their residues modulo eight. Neither computation supplies an efficient aggregate of the filter on unfactored inputs. These statements concern the displayed permutations and computations.

The filter's prefix count has the exact form
\[
 A(t)=\#(S_1\cap[1,t])=\sum_{p\mid N}\left\lfloor\frac{tp}{N}\right\rfloor,
 \qquad 0\le t\le H.                                      \tag{3}
\]
Indeed its stratum for \(p\) consists of \(x=(N/p)y\) with \(1\le y<p\). For distinct primes these sets of multiples first intersect at \(N\), beyond the range. This proves (3) even when \(N\) has repeated prime factors. The filtered \(F_2\) sign also remains \((-1)^{s(N)}\) on arbitrary odd inputs, since each selected stratum is a single prime quotient; the interpretation as the determinant digit here remains restricted to squarefree inputs.

At the endpoint, \(A(H)=(\sum_{p\mid N}p-\omega(N))/2\). On a distinct-prime semiprime, the exact value gives \(p+q=2A(H)+2\) and hence the factorization by the quadratic equation. If also \(N\equiv5\pmod8\), even the residue \(A(H)\bmod4\) gives the bit \(s(N)\): it is two on the prime-class pair \(\{1,5\}\) and zero on \(\{3,7\}\). Thus the floor-sum identity does not by itself price the needed prefix counts. No lower bound for a direct computation of the triangular parity follows.

## Reversible implementations and the sector sign

Efficient evaluation of the permutation at one address does not automatically turn its sign into the sign of an ordinary reversible implementation. For any permutation \(\pi\), the map \((x,b)\mapsto(\pi(x),b)\) on two copies has full sign \((\operatorname{sgn}\pi)^2=1\), whereas its restriction to \(b=0\) retains \(\operatorname{sgn}\pi\). An implementation with a clean auxiliary register therefore needs its complementary action accounted for before full-space gate parity gives the sector sign.

An explicit circuit that acts as \(\pi\) on the chosen sector and as the identity on its complement would have the desired full sign. Multiplying its gate signs would evaluate that sign if the circuit and the full encoded-space signs of its gates were obtainable at the target cost. A gate with an untouched binary spectator coordinate acts in two identical copies and has even full sign. In particular, a circuit consisting only of such gates cannot realize an odd sector-only extension on that fixed space. This concerns that circuit representation, not a lower bound for other parity algorithms or ordinary implementations that use auxiliary registers.

A fixed check used twelve small squarefree moduli. It compared 628 full scalar and inverse signs with the formulas, and 36 full and filtered triangular counts with direct cycle parity. It also checked singleton and conic-support signs.

An independent fixed review compared 3,340 full scalar and 3,340 twisted-inverse signs, 168 exact triangular counts and six semiprime cancellation cases for odd squarefree inputs at most 139. The prefix, prime-power extension and reversible-sector arguments above were independently checked algebraically.
