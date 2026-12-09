# Joint warm banks from thin and Gaussian alias windows

Let \(n>1\) be odd with exactly two distinct prime divisors, allowing arbitrary powers, and suppose every prime divisor exceeds \(2m\). Here \(m\ge1\) is supplied and its numerical value is charged below. Let \(W\) be the unsquared lag in the [globally normalized same-low law](heavy-cofactors-in-globally-normalized-same-low-replicas.md). This note acquires joint measurements of this one \(W\), not separately sampled marginal banks.

Supply a fixed number \(d\) of strides \(s_1,\ldots,s_d\) represented in \([0,n)\), with \((s_1,n)=1\), and positive integer bounds \(B_1,\ldots,B_d\). A supplied sequential policy chooses integer vectors \(v_i\in\mathbb Z^d\) and rational rotations \(\phi_i\), possibly from preceding signs, with a public bound \(R\) on its sign count, bit work and output length and, on every path,
\[
                  \sum_i|v_{ij}|\le B_j-1\qquad(1\le j\le d).
                                                               \tag{1}
\]
The requested signs have conditional probabilities
\[
 \Pr(b_i\mid W,\text{preceding signs})
 =\frac{1+b_i\cos(2\pi((\sum_j s_jv_{ij})W/n+\phi_i))}{2}.     \tag{2}
\]
All instances have the following exact sampler. Write \(\ell=\operatorname{bitlen}(n)\),
\[
 H=\lfloor(\ell-1)/2\rfloor,\qquad
 T=2^{\max(0,\lfloor H^2/\ell\rfloor-3)}\asymp n^{1/4}.
\]
Its expected bit work is
\[
 O\!\left((m+1)\left(1+\frac{B_1}{T}\right)
                   \prod_{j=2}^d(2B_j-1)\right)
             \operatorname{poly}(\ell,R,\text{written bound bits}).       \tag{3}
\]
For a further unconditional structured case take \(d=2\) and suppose the supplied strides obey
\[
        \sigma=s_2s_1^{-1}\pmod n,\qquad \sigma^2\equiv-1\pmod n.
                                                               \tag{4}
\]
This is a directly checkable promise; no all-input algorithm acquiring such a ratio is asserted. Put \(V=\lfloor n^{1/8}/32\rfloor\). For \(V\ge1\), a second exact sampler has work
\[
 O\!\left((m+1)(1+B_1/V)(1+B_2/V)\right)
             \operatorname{poly}(\ell,R,\text{written bound bits}).       \tag{5}
\]
In particular two numerical ranges \(B_1,B_2\asymp n^{1/8}\) cost polynomial work per label \(a\in[-m,m]\), without enumerating either range. If \(V=0\), singleton tests give the same stated type of algorithm with \(V\) replaced by one. One may choose the cheaper public invoice (3) or (5). These are warm sources: the numerical \(m\) inventory does not cover the useful cold power at target cost.

## The common alias certificate

For each whole \(D=p^e\parallel n\), the local characteristic is \(h_{a_D}^2\), where
\[
 h_a=\binom{2m}{m+a}/\binom{2m}{m},\quad |a|\le m,
 \qquad a_D\equiv k\pmod D,
\]
and is zero if that unique label is absent. The [arbitrary-stride alias proof](arbitrary-stride-warm-banks-from-complete-alias-root-lists.md#what-a-non-public-fourier-coefficient-forces) shows the following. If a target coefficient at frequency \(k\) differs from the public two-component cosine surrogate, then it is nonzero and some \(a\in[-m,m]\) satisfies
\[
              g=(n,k-a),\qquad \sqrt n\le g<n,
                       (g,n/g)=1.                            \tag{6}
\]
The gcd is a product of whole prime powers because two different labels differ by less than every prime base. Any proper unitary gcd splits the promised \(n\) into two prime powers, whose bases and exponents are recovered by integer roots and primality tests in polynomial bit work. Nonunitary gcds from incidental roots may be ignored; they are not treated as full factorizations.

At a fixed complete policy path, its probability in (2) is a trigonometric polynomial supported on
\[
             k=\sum_j s_jt_j,\qquad |t_j|<B_j.               \tag{7}
\]
Thus a complete search for the large unitary contacts (6) in (7) suffices. If one is found, sample the actual lag using its now known whole components and perform the entire policy on that single lag. If none is found, every coefficient used by the policy equals the public surrogate's coefficient. Draw one public \(T_2\), a sum of two independent cosine differences on modulus \(n\), and perform the entire policy on it. The [direct public component sampler](direct-public-banks-of-warm-unsquared-replica-lags.md#exact-public-component-sampling) costs polynomial expected work in binary \(m\). One shared \(T_2\), not independent surrogates for different strides, proves the joint output law.

## Thin transverse enumeration

Enumerate each transverse tuple \((t_2,\ldots,t_d)\) with \(|t_j|<B_j\), and set \(c=\sum_{j\ge2}s_jt_j\). Split the entire integer interval \(-B_1<t_1<B_1\), including zero, into consecutive panels of at most \(T\) integers. On a panel write \(t_1=t_0+u\). For each label \(a\), apply the complete monic root-list algorithm to
\[
                  u+s_1^{-1}(s_1t_0+c-a)\pmod n.
\]
It lists every \(0\le u<T\) vanishing modulo any divisor at least \(2^H\); verify the actual panel and (6). The certificate has dimension \(4\ell\), multiplicity \(4H\), and the explicit radius \(T\) from the arbitrary-stride proof. For \(T=1\), test the singleton directly. It finds every contact in (6) since \(\sqrt n\ge2^H\). There are \(O(1+B_1/T)\) panels per transverse tuple and \(2m+1\) labels, proving (3), including unsuccessful searches.

## A Gaussian-integer window with complete roots

Assume (4), and first consider an integer disk \(|t_1+i t_2|\le V\). Work in \(\mathcal O=\mathbb Z[i]\). The map
\[
          \varphi:\mathcal O\longrightarrow\mathbb Z/n,
                   x+i y\longmapsto x+\sigma y
\]
is a surjective ring homomorphism. Its kernel is \((n,i-\sigma)\): subtracting \(y(i-\sigma)\) leaves the integer \(x+\sigma y\). Gaussian Euclidean division computes a generator \(\nu\), with \({\rm N}(\nu)=n\) because the kernel has index \(n\).

For any divisor \(D\mid n\), the analogous kernel \((D,i-\sigma)=(\nu_D)\) has index and norm \(D\). Also \((\nu)\subseteq(\nu_D)\), so \(\nu_D\mid\nu\). None of this requires \(D\) or \(\nu_D\) to be prime or supplied. For a label \(a\), put \(A=-as_1^{-1}\bmod n\) and \(F(Z)=Z+A\). If \(D\mid s_1t_1+s_2t_2-a\), then \(\nu_D\mid F(t_1+i t_2)\).

Take \(\tau=\ell+2\), complex dimension \(d_0=2\tau\), and form the Gaussian polynomial rows
\[
 \nu^{\tau-j}F(Z)^j\quad(0\le j<\tau),\qquad
 Z^jF(Z)^\tau\quad(0\le j<d_0-\tau).
\]
Replace \(Z\) by \(VZ\), embed each coefficient into its real and imaginary integers, and use both each row and its multiple by \(i\). The resulting integer lattice has rank \(2d_0\) and covolume
\[
                    n^{\tau(\tau+1)/2}V^{d_0(d_0-1)}.
\]
LLL supplies a nonzero Gaussian polynomial \(G\), after undoing the scaling, whose values on \(|z|\le V\) obey
\[
 |G(z)|\le\sqrt{d_0}\,2^{(2d_0-1)/4}
                n^{\tau(\tau+1)/(4d_0)}V^{(d_0-1)/2}.       \tag{8}
\]
Every row evaluated at a contact modulo \(D\) belongs to the principal ideal \((\nu_D^\tau)\). A nonzero such value has absolute value at least \(|\nu_D|^\tau=D^{\tau/2}\). For \(D\ge\sqrt n\), the ratio of (8) to this lower bound is at most
\[
       \sqrt{2\tau}\,2^{(4\tau-1)/4}
                     32^{-\tau+1/2}n^{1/16}<1,              \tag{9}
\]
using \(n<2^{\tau-2}\) and \(\tau\ge3\). Thus \(G(z)=0\) at every required contact. The argument uses ideal divisibility and the Gaussian absolute value; it does not import a multivariate algebraic-independence assumption. It is the [Gaussian tile certificate](gaussian-tiles-for-semiprime-contacts-in-two-coordinates.md#one-polynomial-over-the-gaussian-integers), with the unknown prime replaced by any divisor of size at least \(\sqrt n\).

To extract every Gaussian integer root, factor \(G(Z)\overline G(Z)\in\mathbb Z[Z]\) over \(\mathbb Q\), where the bar conjugates coefficients only. A root \(b+i c\) is either a rational integer or has minimal polynomial \(Z^2-2bZ+b^2+c^2\). Examine every linear and quadratic factor, use integer and square tests to recover all possible \(b,c\), and verify \(G(b+i c)=0\), the disk, the frequency box, and the gcd. The product polynomial is nonzero, so this is a complete finite list. Its degree is \(O(\ell)\), and all lattice coefficients, output coefficients, and rational-factorization operations have polynomial bit height and work. In particular no Gaussian factorization of \(\nu\) or \(n\) is used.

For a disk at an integer center \(z_0\), replace \(F(Z)\) by \(Z+A+z_0\) and reconstruct the original coordinates after root extraction. Tile the frequency rectangle by disjoint integer squares of side at most \(\max(1,\lfloor V/2\rfloor)\), recentered at an integer point. Each lies in a radius-\(V\) disk when \(V\ge1\). Their number is \(O((1+B_1/V)(1+B_2/V))\). Run the complete list for every label and tile; all false candidates and empty tiles are charged. This proves (5). In the zero-radius case each singleton is tested directly.

The two directions in (5) may both be numerical: for example \(B_1,B_2\le\max(1,\lfloor V/2\rfloor)\) use constantly many tiles and allow a Fourier rectangle with order \(n^{1/4}\) coordinate addresses. This does not imply that arbitrary pairs of strides obey (4), that \(\sigma\) can be supplied on every input at target cost, or that the useful cold law has been acquired. The promise on two distinct prime bases is also retained when a found unitary gcd is completed into factors. The source and its Gaussian extension were developed and independently checked in the coordinated replica-source discussion.
