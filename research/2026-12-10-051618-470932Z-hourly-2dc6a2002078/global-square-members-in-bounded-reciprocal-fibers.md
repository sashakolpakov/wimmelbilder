# Global-square members of bounded reciprocal fibers

Every balanced semiprime in the stated large-parameter regime has a useful global-square member in a public bounded reciprocal coefficient fiber, for every fixed irreducible binary reciprocal target. A fixed power-of-three padding extends useful-member existence to every composite input after elementary preprocessing. The witness has polynomial height in the radix and a padding parameter \(J=O(m^{3/2})\). This is an existence theorem, not an acquired sampler: the proof constructs its witness using a hidden coprime split. The previously acquired one-parameter selector does not enumerate this whole coefficient fiber.

The existence construction and the stronger reciprocal-congruence support bound are due to the external research root. The parity interpolation, sparse-kernel rounding and size invoices were independently audited by the local source agents. We retain the [reciprocal field and square-to-factor interfaces](reciprocal-radix-fields-and-global-square-factor-tests.md) and distinguish them from the [complete selector on a certified line](complete-square-parameter-searches-on-reciprocal-padding-lines.md). No arithmetic experiments are used.

## 1. Precise public fiber and balanced scope

Fix an integer balance constant \(R\ge1\), a power of two \(s\ge2\), and \(k\ge2\). Put
\[
 m=s^2,\quad M=s^2+1,\quad N=pq,\quad
 p<q\le Rp,\quad N\le s^{4k},\quad
                     N>16R s^4M^2.                     \tag{1}
\]
The factorization in (1) is used in the proof; it is not supplied to a claimed sampler. The last inequality implies
\[
              p,q>4s^2M,\qquad p,q\le R s^{2k}.           \tag{2}
\]
In particular they are units modulo \(4s^2M\). These inequalities hold at the small-degree bitlength-padding scale of the reciprocal source for all sufficiently large balanced inputs.

Fix ANY monic reciprocal irreducible \(h\in\mathbb F_2[Z]\) of degree \(2k\). Let \(G_0\) be its reciprocal monic lift with coefficients zero or one. Define the entirely public bounds
\[
 C_G=8(R+1)s^6,\quad C_F=(2k+1)C_G^2,\quad
 K_{\max}=8s^3M,\quad J_{\max}=4sM.                       \tag{3}
\]
The public fiber consists of monic reciprocal \(F\in\mathbb Z[U]\) of degree \(2k\), with \(F\bmod2=h\), \(\|F\|_\infty\le C_F\), and
\[
                       F(m)=\kappa N,\qquad
                       1\le\kappa\le K_{\max}.           \tag{4}
\]
All of these are exact membership tests without knowing \(p,q\). We prove that the fiber contains a polynomial for which a root \(\alpha\) is a global square in \(\mathbb Q(\alpha)\), and its square witness yields a proper factor of \(N\).

## 2. The exact two-evaluation lattice

Write a general monic reciprocal degree-\(2k\) polynomial as
\[
 G(Z)=Z^{2k}+1+\sum_{1\le j<k}a_j(Z^j+Z^{2k-j})+a_kZ^k.
\]
For evaluation at \(s\), put
\[
 V_j=s^j+s^{2k-j}\quad(j<k),\qquad V_k=s^k.
\]
Evaluation at \(-s\) multiplies the \(j\)-th free coefficient's contribution by \((-1)^j\). Partition \(j=1,\ldots,k\) into the even and odd index groups, and let \(D_{\rm even},D_{\rm odd}\) be the gcds of the corresponding \(V_j\). Both groups are nonempty. Exactly
\[
 (D_{\rm even},D_{\rm odd})=
 \begin{cases}
   (s^2,\ sM),&k\text{ even},\\
   (s^2M,\ s),&k\text{ odd}.
 \end{cases}                                             \tag{5}
\]

For proof, let \(j_0\) be the smallest index in a parity group. In the group of the same parity as \(k\), the middle value \(s^k\) occurs, while the first nonmiddle value divided by \(s^{j_0}\) is coprime to \(s\); the gcd is \(s^{j_0}\). In the opposite parity group, every \(k-j\) is odd, so \(M\) divides \(1+s^{2(k-j)}\), and the last value is \(s^{k-1}M\). The first normalized value is coprime to \(s\), giving gcd exactly \(s^{j_0}M\). A group consisting only of the middle value has the same stated gcd.

Put \(x_0=G_0(s)\), \(y_0=G_0(-s)\). The exact lattice of evaluation pairs of monic reciprocal \(G\) satisfying \(G\bmod2=h\) is
\[
 \begin{split}
 x+y&\equiv x_0+y_0\pmod{4D_{\rm even}},\\
 x-y&\equiv x_0-y_0\pmod{4D_{\rm odd}}.                    \tag{6}
 \end{split}
\]
Necessity follows by changing each free coefficient by an even integer. For sufficiency, the two prescribed parity sums are independent integer linear combinations of their \(V_j\), and their gcds are exactly (5). Bézout's identity supplies integral coefficients in each group. This proves the full lattice assertion, including prime powers and overlaps of the moduli.

## 3. A hidden-factor witness in that lattice

Choose the positive integer \(d_0\le2s\) satisfying
\[
                           p d_0\equiv x_0\pmod{2s},
\]
and put \(x=pd_0\). It is odd because \(x_0\equiv1\pmod s\) and \(s\) is a power of two. Solve
\[
 \begin{split}
 q e_0&\equiv x_0+y_0-x\pmod{4D_{\rm even}},\\
 q e_0&\equiv x-x_0+y_0\pmod{4D_{\rm odd}}.                \tag{7}
 \end{split}
\]
The gcd of the two moduli is \(4s\); their right sides differ by \(2(x_0-x)\), divisible by \(4s\). Also \(q\) is a unit modulo their lcm \(4s^2M\). Hence there is a positive odd solution
\[
                        1\le e_0\le4s^2M.
\]
Put \(y=qe_0\) and \(\kappa=d_0e_0\). Then
\[
 x,y>0,\qquad xy=\kappa N,\qquad
 \kappa\le8s^3M,\qquad x,y<N,                             \tag{8}
\]
where the last two strict bounds use (2). The pair \((x,y)\) satisfies (6). Thus an integral monic reciprocal \(G\equiv h\pmod2\) with these exact evaluations exists. This step visibly uses \(p,q\); it has not acquired their residue classes from \(N\).

The naive Bézout coefficients need not have useful height. The next step gives a bound independent of those coefficients.

## 4. Sparse recurrence relations give small coefficients

In one parity group, list the indices \(j_0,j_0+2,\ldots,j_\ell\). There are \(\ell\) independent integral relations among its \(\ell+1\) evaluation weights. For an interior index \(j>j_0\) with \(j+2<k\), use
\[
 (s^4+1)V_j=s^2(V_{j-2}+V_{j+2}).                        \tag{9}
\]
If \(j=k-2\), the next value is the undoubled middle weight, and the relation is
\[
 (s^4+1)V_{k-2}=s^2(V_{k-4}+2V_k).
\]
The last boundary relation is, respectively,
\[
 s^2V_{k-2}=(s^4+1)V_k,\qquad
 s^2V_{k-3}=(s^4+1-s^2)V_{k-1}.                         \tag{10}
\]
Use (10) for the last index, and the appropriate relation (9) for all other indices greater than \(j_0\). If the group has one index, there are no relations.

Order the relation rows by those indices. Each row's first nonzero coordinate is at \(j-2\), with coefficient \(s^2\). The distinct pivots prove independence. The rows lie in a kernel of real dimension \(\ell\), so they span that entire real kernel. Every entry has absolute value at most \(s^4+1\), and each coordinate occurs in at most three rows.

For a fixed parity group, let \(T\) be its required coefficient-weight sum:
\[
 T_{\rm even}=(x+y)/2-(s^{2k}+1),\qquad
 T_{\rm odd}=(x-y)/2.
\]
There is an integral coefficient vector with the prescribed binary parity by Section 2. Compare it to the real vector supported only at \(j_0\), with value \(T/V_{j_0}\). Their difference lies in the real kernel. Express it in the displayed integral relation basis, round each coordinate to the nearest even integer, and subtract the resulting even integral combination from the integral solution. Values and binary parities remain unchanged. The resulting coefficient vector differs from the one-coordinate real vector by at most
\[
                              3(s^4+1)                  \tag{11}
\]
in each coordinate. This is real-kernel rounding, not an assertion that the rows form the full integral kernel.

By (2), (7), and \(M\le(5/4)s^2\), one has
\[
 |T_{\rm even}|,\ |T_{\rm odd}|\le4(R+1)s^{2k+4}.
\]
The first even weight is at least \(s^{2k-2}\), and the first odd weight is at least \(s^{2k-1}\). Equations (11) and these bounds therefore give a simultaneous solution with
\[
                           \|G\|_\infty\le C_G.          \tag{12}
\]
All its evaluation identities and reduction modulo two are exact. Given the hidden \(p,q\), the CRT, Bézout operations and rational kernel rounding can themselves be carried out in polynomial bit work. Their use here proves existence; it is not a factor-free implementation.

## 5. The resulting field has a true global square

The product \(G(Z)G(-Z)\) is even, monic and integral, so define \(F\in\mathbb Z[U]\) by
\[
                           F(Z^2)=G(Z)G(-Z).             \tag{13}
\]
Reciprocity of \(G\) makes \(F\) reciprocal of degree \(2k\), with constant coefficient one. Moreover
\[
 F(Z^2)\bmod2=h(Z)^2=h(Z^2),
 \qquad F\bmod2=h,\qquad
                  \|F\|_\infty\le(2k+1)C_G^2=C_F.       \tag{14}
\]
Both \(G\) and \(F\) are therefore irreducible over \(\mathbb Q\). If \(\beta\) is a root of \(G\), then \(\alpha=\beta^2\) is a root of \(F\). The two degrees are \(2k\), so
\[
                       \mathbb Q(\alpha)=\mathbb Q(\beta).
\]
Thus \(\alpha\) is a global square in its actual field, not only a square at selected completions. From (8) and (13),
\[
                  F(m)=xy=\kappa N,\qquad
                  \gcd(G(s),N)\text{ is proper}.         \tag{15}
\]
The proper-factor statement follows either from \(d_0<q,e_0<p\), or from the elementary product argument in the reciprocal source.

For the same binary target \(h\), let \(\kappa_0\) be the canonical multiplier below \(2m\) in that source. Monicity, reciprocity and reduction modulo two imply
\[
 \kappa N\equiv1+m[T^{k-1}]\bar P_h\pmod{2m},
 \qquad \kappa\equiv\kappa_0\pmod{2m}.
\]
Consequently the witness is on the same numerical padding progression:
\[
                       \kappa=\kappa_0+2mJ,\qquad
                       0\le J\le4sM.                    \tag{16}
\]
It need not lie on any particular coefficient line with that progression.

This proves nonempty useful support in the PUBLIC fiber (3)–(4) for every \(h\) and every balanced input satisfying (1). Its bounds have
\[
 \log C_F=O_R(\log s+\log(k+1)),\qquad
                 \log J_{\max}=O(\log s).
\]
At the small-degree scale this is the same logarithmic norm-size regime as the reciprocal sources.

## 6. Why the acquired pencil selector does not yet acquire this fiber

The coefficient fiber in (4) has \(k\) free reciprocal coefficients before its evaluation restriction. A direct coefficient-box scan has \((2C_F+1)^k\) tuples, with logarithmic inventory \(O_R(k\log s)=O_R(\log N)\) at the chosen scale. This is an invoice for that naive scan, not a lower bound on every possible fiber algorithm.

The earlier selector writes
\[
 P_J=P_0+J\{2S+2(mT-A)H\}
\]
with a short written slope \(H\), and lists every square parameter on that certified line at quarter cost. The witness above has small coefficients in a much larger full fiber. No step proves that its coefficient difference is \(J\) times one of the acquired short slopes. Exact conditioning on the whole finite short-line pool likewise cannot add a witness absent from that pool.

Accordingly the new result answers the global-support question for the unrestricted bounded fiber, while leaving a concrete acquisition problem: construct a quarter-priced cover or selector of that fiber that is guaranteed to retain at least one useful square witness. An arbitrary coefficient vector or the hidden factors used in Section 3 cannot be supplied for free.

## 7. A stronger support screen for shorter padding intervals

There is a complementary restriction on EVERY sufficiently small global-square witness, not merely on one pencil. In a monic reciprocal field, if \(\beta^2=\alpha\), then
\(\sigma(\beta)=\epsilon/\beta\) for a single \(\epsilon\in\{-1,1\}\). The conjugates of \(\beta\) come in pairs \(z,\epsilon/z\); there are no fixed points because \(\alpha\ne\pm1\). For its monic degree-\(2k\) polynomial \(G\),
\[
 G(0)=\epsilon^k,\qquad
 Z^{2k}G(\epsilon/Z)=\epsilon^kG(Z).
\]
Let \(M_\epsilon=s^2+\epsilon\). Since \(\epsilon/s\equiv-s\pmod{M_\epsilon}\), this gives the literal congruence
\[
                         G(s)\equiv(-1)^kG(-s)
                                      \pmod{M_\epsilon}. \tag{17}
\]
The sign in (17) is independent of \(\epsilon\).

Suppose \(N=pq\) is balanced, \(\kappa<p,q\), and the reciprocal square-to-factor height guard ensures \(|G(\pm s)|<N\). Then, up to a common sign and orientation,
\(G(s)=pd,\ G(-s)=qe,\ de=\kappa\). Thus in addition to \(pd\equiv\pm1\pmod s\),
\[
                         pd\equiv(-1)^kqe\pmod{M_\epsilon}. \tag{18}
\]
This remains necessary if all reciprocal coefficient choices with the same bounded multipliers are allowed.

Here is the precise density consequence for fixed bitlength padding. Put \(Q=2m\), and keep the same separated balanced prime boxes and \(Q=X^{o(1)}\) convention as in the reciprocal source. For each unit residue \(R=N\bmod Q\) and binary trace bit, the canonical \(\kappa_0\) is fixed. Allow every
\[
                    \kappa=\kappa_0+QJ,\qquad 0\le J\le H,
\]
where \(m\le H\le m^C\) for a fixed constant \(C\). All sufficiently large primes in the boxes are units modulo \(Q M_\epsilon\), and \(\kappa<p,q\).

For fixed \(R,J,d\mid\kappa\), the mod-\(s\) constraint permits at most \(4s\) first-prime classes modulo \(Q\), and the second-prime class there is forced by \(pq=R\). Modulo \(M_\epsilon\), each of its \(\varphi(M_\epsilon)\) unit first-prime classes permits at most \(\gcd(e,M_\epsilon)\) second-prime classes. Summing over \(d\mid\kappa\) costs at most
\[
          \tau(\kappa)\gcd(\kappa,M_\epsilon)
\]
times these bounds. Since \(Q\) is a unit modulo \(M_\epsilon\), the progression in \(J\) has period \(M_\epsilon\), and
\[
 \sum_{J=0}^H\gcd(\kappa_0+QJ,M_\epsilon)
 \le(H+1+M_\epsilon)\tau(M_\epsilon).                     \tag{19}
\]
Indeed the sum on one complete period is
\(\sum_{r\bmod M}\gcd(r,M)\le M\tau(M)\).

Apply the original [Montgomery–Vaughan Theorem 2, printed page 121](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) separately to the two prime intervals with modulus \(QM_\epsilon=X^{o(1)}\). Sum over \(R\), the two trace bits, orientations and \(\epsilon\). After division by the \(\Theta(X^2/\log^2X)\) total prime pairs, (18)–(19) bound the supported fraction by
\[
 \frac{H+m}{s\,m}\,m^{o(1)}.                              \tag{20}
\]
Here the uniform divisor bounds and \(M_\epsilon/\varphi(M_\epsilon)=m^{o(1)}\) absorb only subpower factors; the moduli and padding are fixed across the counted prime box.

In particular the entire multiplier range \(J\le m\) still has supported fraction at most \(m^{-1/2+o(1)}\), even after all bounded reciprocal coefficient choices are allowed under the proper-factor guard. For \(H\le m^{3/2-\delta}\), fixed \(\delta>0\), the fraction tends to zero as \(m^{-\delta+o(1)}\). The true-square witness (16) occurs at the boundary scale \(H=O(m^{3/2})\), where this estimate ceases to force sparsity.

These statements concern the specified fixed-padding prime families. They do not give a factoring lower bound, and they do not justify treating a full coefficient fiber as an acquired one-dimensional source. The positive existence theorem and the remaining cover problem are separate.

## 8. Fixed padding gives useful-member existence for every input

The lattice and rounding argument in Sections 2–4 does not require primality or coprimality of the two hidden evaluation factors. It only uses their positive size bounds and their being units modulo \(4s^2M\). This permits a fixed, factor-free padding reduction.

Start with an arbitrary composite input \(N\). Remove factors two and three if present, and handle primality and perfect powers by their exact polynomial-bit tests. A nontrivial perfect-power root already gives a proper divisor. For the remaining input, \(N\) is odd, \(3\nmid N\), and there exists a hidden coprime split
\[
             N=pq,\qquad 1<p\le\sqrt N\le q,\qquad
             \gcd(p,q)=1.                                \tag{21}
\]
For example, partition its distinct prime-power blocks into two nonempty groups and order their products. This is an existence argument; no such partition is supplied to the algorithm.

Let \(a_3\) be the least integer with \(3^{a_3}\ge N\), and set
\[
                       N'=N3^{a_3},\qquad N'\le3N^2.
\]
Choose \(k\ge3\), and take \(s\) to be the FIRST power of two satisfying \(s^{4k}\ge N'\). Thus \(N'>(s/2)^{4k}\). Retain the public guards
\[
 s^2+1<N,\qquad 2s<\sqrt N,\qquad
                  N'>48s^4(s^2+1)^2.                    \tag{22}
\]
They hold for all sufficiently large inputs at the earlier small-degree scale; alternatively \(k=\max(3,\lceil\log_2\log_2N\rceil)\) also satisfies them eventually. The finitely many remaining inputs at either fixed choice of scale may be handled directly. No enlargement of an input's bit length beyond \(2\log N+O(1)\) is used.

Compute \(\gcd(N,M)\), \(M=s^2+1\). If it is nonunit, (22) makes it a proper original factor. Otherwise \(\gcd(N,M)=1\). Since \(s\) is a power of two, \(M\equiv2\pmod3\). Therefore all factors of \(N'\) are units modulo \(4s^2M\).

There is an integer \(j\in[0,a_3]\) such that
\[
 p'=p3^j,\qquad q'=q3^{a_3-j},\qquad
                         1/3\le p'/q'\le3.              \tag{23}
\]
Indeed round \((a_3+\log_3(q/p))/2\) to the nearest integer. That real number lies in \([0,a_3]\); changing \(j\) by one multiplies the ratio by nine, so rounding gives (23). In particular
\[
 \sqrt{N'/3}\le p',q'\le\sqrt{3N'}\le3s^{2k},
 \qquad p',q'>4s^2M.
\]
The last strict bound follows from (22). The padded factors may share a power of three. The CRT only inverts them modulo \(4s^2M\), so this shared factor is harmless.

Apply Sections 2–4 with \(N'\), \(R=3\), and these positive units \(p',q'\). For every fixed binary \(h\) this produces a monic reciprocal \(G\equiv h\pmod2\), with the SAME public bounds (3), and
\[
 G(s)=d_0p3^j,\quad G(-s)=e_0q3^{a_3-j},\quad
 1\le d_0\le2s,\quad 1\le e_0\le4s^2M.
\]
The associated \(F\) from (13) satisfies \(F(m)=\kappa N'\), \(\kappa\le K_{\max}\), and has a genuine global square. Its gcd must be tested against the ORIGINAL input:
\[
                       1<\gcd(G(s),N)<N.                \tag{24}
\]
The left inequality holds because \(p\mid G(s)\). If the gcd were \(N\), then the coprimality in (21) and \(3\nmid N\) would force \(q\mid d_0\). But \(d_0\le2s<\sqrt N\le q\), a contradiction. No assumption on the common divisor of \(p',q'\) is involved.

Consequently, after the stated elementary factor exits, the public bounded fiber for the fixed padded integer \(N'\) has a useful square member for every binary \(h\). Its numerical padding parameter still satisfies \(J\le4sM\), and all coefficient and norm bit bounds remain \(O(\log N)\). An arbitrary square member of this padded fiber can reveal only the already known factor three; therefore the public success predicate is specifically (24), not merely a proper gcd with \(N'\).

This is an all-input useful-support theorem. It does not acquire the hidden split, the balancing exponent \(j\), or a useful coefficient tuple. A quarter-cost selector guaranteed to find such a tuple remains the outstanding operation.

