# Power-input divisor coordinates give a two-prime receiver

LOCAL symbolic discussion, developed in paired discussion with ROOT. No arithmetic experiment or aggregate acquisition is asserted.

For odd M, let w_M in Z[i] have the public phase convention in the written quartic class-number source, and set H(M)=sum_{d|M,d=M mod4} w_d. Conditional on exact H(N^k), 1<=k<=11, this note gives a polynomial-time receiver for a proper factor of an odd composite with at most two distinct prime divisors. Each query has at most eleven times the original input bit length. The existing fixed-degree written-order sign algorithm is used only in a certified odd-class-order-one case. No quarter-cost evaluation of H is supplied.

Pinned inputs, both read in full:

- /tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md: 12359 bytes, SHA256 b503da1f8a8ac15f3d068f490d4b4cc1d89dc690793ac15ddf5b9f5821fb826d.
- /tmp/rumor-quadratic-gauss-replacement-and-divisor-field-corrections-audit.json: 4520 bytes, SHA256 283ae77f8f394628f34c0cb1ea336a912a5f0ca7567821045dd9bf2cd571ac45.

## 1. Exact local law and recurrence

Fix a residue class modulo four and its primitive dyadic character nu modulo16. For squarefree n,

    w_(n f^2) = chi8(f) f w_n product_{p|f,p not|n}(1 - nu(p)(p/n)/p).       (1)

The written L-value has exactly these Euler deletions, the square-root normalization grows by f, and the public phase changes by nu(f)^2=chi8(f). Thus (1) has no unspecified sign. All w_n are nonzero Gaussian integers, |w_M|^2=2|Pic(S_M)|, and in the residue-one class w_1=-1+i.

For p absent from n, put A=chi8(p)p and z=nu(p)^(-1)(p/n). The local sums for even exponents through 2m and odd exponents through 2m+1 are respectively

    E_m(A,z) = ((A-z)A^m+z-1)/(A-1),
    O_m(A)   = (A^(m+1)-1)/(A-1).                                    (2)

They multiply the squarefree coordinate omitting or including p. These are geometric sums of (1).

Let N=p^a q^b with distinct odd primes. Put A=chi8(p)p, B=chi8(q)q, X=A^a, Y=B^b and Z=XY=chi8(N)N, which is public. In N^(2j+1), the local even/odd cutoffs for p are aj+floor(a/2) and aj+floor((a-1)/2). Consequently

    H(N^(2j+1)) = c0+cX X^j+cY Y^j+cZ Z^j.                         (3)

The even subsequence has the same nodes, with local factors E_(aj)(A,z) and (A^(aj)-1)/(A-1). Its dyadic character is the residue-one character. Odd/even coefficients are compared only when N=1 mod4. For N=3 mod4 only odd powers are used.

For either sequence W_j put V_j=W_(j+2)-(1+Z)W_(j+1)+Z W_j. Then

    V_(j+2)=(X+Y)V_(j+1)-Z V_j.                                   (4)

The four nodes are distinct. If V_1!=0, recover X+Y=(V_2+ZV_0)/V_1. If V_1=0!=V_0, then V_2=-ZV_0!=0 and X+Y=V_3/V_2. If V_0=V_1=0, both proper-node coefficients vanish identically. Six sequence terms suffice: odd powers through11; even powers through10 with H(1)=w_1 known. A surviving sequence gives X,Y from T^2-(X+Y)T+Z, and proper factors |X|,|Y| by exact integer-square tests and verification.

## 2. Complete vanishing analysis

First test 3 and5, primality and perfect powers. A prime power is elementary, and a square has an immediate proper integer root. Hence assume p,q>5 and at least one of a,b odd. Write u=nu(p)^(-1), v=nu(q)^(-1) in mu4. All following coefficient numerators suppress the common nonzero denominator (A-1)(B-1).

**Residue three.** Label the odd-exponent residue-three prime as p. If q=1 mod4, the retained squarefree parts are p,pq. The odd-power sequence factors as the odd-p factor times a combination of the even/odd q factors. Set z=nu(q)^(-1)(q/p). The latter has constant coefficient K=(z-1)w_p-w_pq. After removing a nonzero power of B, its growing coefficient is L=(B-z)w_p+B w_pq when b is odd, or L=(B-z)w_p+w_pq when b is even. Both proper nodes disappearing would force K=L=0. But L+BK=z(B-1)w_p!=0 in the odd case, and L+K=(B-1)w_p!=0 in the even case.

If q=3 mod4, b is even and the retained parts are p,q. Put z_q=nu(q)^(-1)(q/p), z_p=nu(p)^(-1)(p/q). The two proper-node equations, after removing powers of A,B, are

    A(z_q-1)w_p-(A-z_p)w_q=0,
    -(B-z_q)w_p+(z_p-1)w_q=0.

They imply (A-z_p)(B-z_q)=A(z_q-1)(z_p-1). The left absolute value is at least (p-1)(q-1)>4p, and the right is at most4p. Thus the odd subsequence always factors the residue-three case.

**Residue one, both prime residues three.** Both a,b are odd; retained parts are1,pq. Vanishing of the odd sequence's X-coefficient gives (A-u)(v-1)w_1=A w_pq. Thus rational p divides u(v-1)w_1 in Z[i], whose norm is at most8. It must vanish, forcing w_pq=0, impossible.

**Residue one, both prime residues one.** All four parts occur. Let epsilon=(p/q)=(q/p). The even sequence's proper-node numerators are

    C_X=(A-u)(v-1)w_1+(v epsilon-1)w_p-(A-u epsilon)w_q-w_pq,
    C_Y=(u-1)(B-v)w_1-(B-v epsilon)w_p+(u epsilon-1)w_q-w_pq.        (5)

Choose a odd. Divide the odd sequence's X-numerator by A^floor(a/2); its difference from C_X is (A-1)((v epsilon-1)w_p-w_pq). Thus simultaneous degeneration of both sequences gives

    w_pq=(v epsilon-1)w_p,
    (A-u)(v-1)w_1=(A-u epsilon)w_q.                                (6)

If epsilon=-1, Gaussian integrality says A+u divides 2u(v-1)w_1. The right absolute value is at most4sqrt2; |A+u|>=p-1>4sqrt2. A zero right side would instead force w_q=0. Therefore epsilon=1. Equation(6), followed by C_Y=0, gives

    w_p=(u-1)w_1,  w_q=(v-1)w_1,  w_pq=(u-1)(v-1)w_1.             (7)

No assumption that b is odd was used. The divisor sum separates: the local even-cutoff combination is A^m, and the odd-cutoff combination is u A^m, by(2). Hence

    H(N)=w_1 u^(a mod2) v^(b mod2) A^floor(a/2) B^floor(b/2).        (8)

**Residue one, one even-exponent residue-three prime.** The last case has p=1 mod4, a odd, q=3 mod4, b even, after relabelling. The retained parts are1,p and epsilon=(p/q)=(q/p). The even proper X-numerator is (A-u)(v-1)w_1+(v epsilon-1)w_p. The odd one, after removing A^floor(a/2), replaces the second term by A(v epsilon-1)w_p. If both vanish, then v epsilon=1, then v=1 and epsilon=1. The even Y-coefficient gives w_p=(u-1)w_1. The q factor is B^(b/2), so(8) holds here too.

## 3. Degenerate readout and invoice

Let n=p^(a mod2)q^(b mod2), used only in the proof. In every remaining degenerate case, (8) gives the acquired integer

    n=2N/|H(N)|^2.                                                 (9)

The initial square exit ensures n>1. If n<N, it is a proper divisor. If n=N, then a=b=1, both primes are residue one, and(7) gives |w_N|^2 in {8,16,32}. Thus the original written class group has order4,8 or16. Its odd part is one, so the pinned positive-L source's fixed-degree invariant-class sign receiver with odd exponent one factors N in expected polynomial time. This property is proved only on this degenerate branch.

All postprocessing has polynomial bit cost. The bound |w_d|<<sqrt(d)log(2d), together with the crude divisor count bound by d, bounds every aggregate used here by a number with O(log N) bits. Numerical input powers are at most11. Gaussian-rational divisions, vanishing tests and factor verification are exact. There is no approximation or evaluation claim for the aggregates. If an aggregate contractor had a uniform L[1/4] invoice, these bounded input powers would preserve that exponent; such a contractor is not supplied here.

## 4. More prime divisors

For N=product p^(a_p), the same local proof gives nodes among the signed unitary divisors product_{p in T}(chi8(p)p)^(a_p). There are at most2^omega(N) distinct nodes. Any recovered node other than1 and chi8(N)N yields a proper unitary divisor by absolute value. Generic exact recurrence recovery has sample count and input-power inflation depending on this node count. Simultaneous disappearance of proper nodes has not been classified here for arbitrary omega(N). In particular growing numerical powers change the input logarithm and may destroy a quarter-cost invoice. The proved all-multiplicity receiver is restricted to at most two distinct primes; no constant-query all-input theorem or aggregate supplier is inferred.
