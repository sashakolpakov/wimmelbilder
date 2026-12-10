# Removing trivial factors from consecutive evaluations of a quadratic norm

For every odd nonsquare composite integer \(n\), we construct a distribution on pairs consisting of a small public prime and a monic irreducible integer polynomial \(F\). It has three properties.

1. Every draw has the exact integer value \(F(-s(s+1))=n\).
2. Whenever \(F(X^2-(2s+1)X)\) splits over the rationals, either of its two monic factors gives a proper divisor of the original \(n\) at \(X=s\).
3. For each nontrivial factorization of \(n\), a polynomial realizing precisely those two integer factors occurs in the support for a proportion \(1-O((\log n)/Y)\) of the eligible public primes in \([Y,2Y]\).

Sampling takes expected polynomial bit work in either of two parameter regimes. The first uses degree of order \((\log n/\log\log n)^{1/4}\) and subpower coefficient height. The second uses evaluation at the fixed integer \(-6\), degree \(O(\log n)\), and coefficient height polynomial in \(\log n\). These statements give support and a deterministic factor readout on every global split. The frequency of global splits requires a further estimate.

The two consecutive sites, binary reduction, and signed-radix interpolation come from the earlier construction. The prime condition below removes the need for a balanced split or an auxiliary multiplier. The independent quadratic and divisor-coverage reviewers contributed checks of local interpolation and the fixed-radix counting argument, respectively. [Consecutive evaluations in a quadratic norm field](consecutive-evaluations-in-an-exact-quadratic-norm-field.md)

## Choice of the integer fiber

Let \(L=\lceil\log_2(2n)\rceil\). Even composites and perfect squares have elementary factor readouts, so assume \(n\) odd and nonsquare. Choose \(d=2k\ge8\) and an even \(s\ge2\) with
\[
 b=s(s+1),\qquad b^k\ge n,\qquad t_0=-b,\qquad C=2s+1,\qquad P(X)=X^2-CX .
\]
Both \(s\) and \(s+1\) map to \(t_0\). Take the binary data of the linked construction. In detail, a monic irreducible \(h\) of degree \(d\) with \(h(X+1)\ne h(X)\) decomposes uniquely as \(\bar A(X^2+X)+X\bar B(X^2+X)\). The binary field polynomial is
\[
 f_h(T)=\bar A(T)^2+\bar A(T)\bar B(T)+T\bar B(T)^2 .
\]
It has degree \(d\) and is irreducible. Indeed the image of a root under \(z\mapsto z^2+z\) can drop degree only if \(z+1\) is a conjugate. Also \(\bar A\) is monic of degree \(k\), \(\deg\bar B\le k-1\), and the two constant terms are 1 and 0. We may take \(k=3^j\ge9\) and \(h=X^{2k}+X^k+1\) in both regimes. Its order and translation checks are given in the linked proof.

Choose \(k\) of that form within a fixed multiplicative factor of the stated native degree scale and take the least eligible even \(s\). For the fixed radix take \(s=2\) and the least eligible \(k=3^j\ge9\) with \(6^k\ge n\). In particular \(d=O(L+1)\) throughout. Small inputs can be treated by trial division.

## A uniform finite-prime condition

Take an integer \(Y=\lceil C_0(L+1)^4\rceil\) with a sufficiently large absolute \(C_0\), and sample a prime \(\ell\) uniformly from \([Y,2Y]\) excluding prime divisors of \(2n\). Enumeration and primality tests already cost polynomial bit work here. The ordinary prime number theorem supplies \(\gg Y/\log Y\) primes, and at most \(O(L/\log Y)\) exclusions lie in this interval.

Over \(\mathbb F_\ell\) call an ordered pair \(u,v\) eligible when
\[
 uv=n,\qquad u\ne v,\qquad u,v\notin\{1,-1\}.
\]
At most six nonzero choices of \(u\) are lost. For each eligible pair, the number of monic irreducibles \(J\) of degree \(d\) with \(J(s)=u,\ J(s+1)=v\) is
\[
 \frac{\ell^{d-2}}{d}\left(1+O(\ell^{-1}+d\ell^{\,2-d/2})\right).
 \tag{1}
\]
To see this, count \(z\in\mathbb F_{\ell^d}\) for which the norms of \(s-z,s+1-z\) are \(u,v\). Multiplicative character orthogonality expresses the count as a sum over two characters modulo \(\ell\), lifted by the surjective norm. Extend even the trivial character by zero at zero. The trivial pair contributes \((\ell^d-2)/(\ell-1)^2\). Each other character sum before the division by \((\ell-1)^2\) has absolute value at most \(\ell^{d/2}\). After the affine change of variable the sum is a Jacobi sum up to a unit-modulus character factor. This includes the one-trivial and inverse-character cases, with absolute value at most one. Removing elements in proper subfields costs at most \(d\ell^{d/2}\). Each remaining conjugacy orbit has \(d\) elements, and its monic polynomial has the two prescribed evaluations. This proves (1) uniformly in the pair. [Finite-field Gauss and Jacobi identities, Theorems 2.4–2.6](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf)

Draw an eligible \(u\) uniformly and put \(v=n/u\). Draw a uniform monic degree-\(d\) interpolant with these two values by sampling its \(d-2\) free coefficients and solving the two remaining linear equations. Test irreducibility over the prime field. On failure redraw the pair as well as the interpolant. There are exactly \(\ell^{d-2}\) candidates per pair, so the retained \(J\) is uniform over their irreducible union. Equation (1) gives expected \(O(d)\) trials. Compute \(F_\ell\) with
\[
 F_\ell(P(X))=J(X)J(C-X).
 \tag{2}
\]
For example, write \(J=A(P)+XB(P)\) and take \(F_\ell=A^2+CAB-TB^2\). Both factors in (2) are monic and irreducible, and they differ at \(s\). They are the only choices of \(J\) in (2) by unique factorization. Thus \(F_\ell\) is uniform over the resulting set of eligible reductions. It satisfies \(F_\ell(t_0)=n\bmod\ell\). This step can also retain one of its two witnesses, uniformly conditional on \(F_\ell\).

## Reading the integer factor and preserving every planted split

Take any monic \(F\) of degree \(d\) reducing to \(f_h\) modulo two and to an eligible \(F_\ell\) modulo \(\ell\), with \(F(t_0)=n\). For a root \(\alpha\) of \(F\), the polynomial \(Z^2-CZ-\alpha\) over \(\mathbb Q(\alpha)\) has either degree two as an irreducible, or two roots in that same field. They are distinct since otherwise \(\alpha=-C^2/4\) would be rational. By degree multiplication a rational split of \(F(P)\) therefore consists of exactly two monic degree-\(d\) integer factors \(G(X),G(C-X)\). Conversely such a split is equivalent to \(C^2+4\alpha\) being a square in \(\mathbb Q(\alpha)\). Rational polynomial factorization computes the factors in polynomial bit work.

The reduction of \(G\) at \(\ell\) is a monic degree-\(d\) divisor of (2). Its evaluations at \(s,s+1\) therefore give \(u,v\) in some order. Neither integer evaluation can be a unit, and
\[
                  G(s)G(s+1)=F(t_0)=n .
\]
Consequently \(1<|G(s)|,|G(s+1)|<n\) for either choice of \(G\). This readout is independent of the coefficient-height guard below.

To prove support, fix any nontrivial split \(UV=n\) with \(U,V>1\). Since \(n\) is nonsquare, \(U\ne V\). The nonzero integer
\[
                   (U-V)(U^2-1)(V^2-1)
\]
has \(O(L)\) bits. All but \(O(L/\log Y)\) primes in the interval avoid its divisors. Thus, with the prime probability asserted above, the ordered pair \(U,V\bmod\ell\) is eligible. Fix one such prime. By (1) there is a monic irreducible \(J\) with exactly those evaluations.

First choose integral lifts \(A,B\) of \(\bar A,\bar B\) with \(A\) monic of degree \(k\), \(\deg B\le k-1\), and
\[
       B(t_0)=V-U,\qquad A(t_0)=(s+1)U-sV.
\]
Both discrepancies from zero-one lifts are even. Expanding half the discrepancy in radix \(-b\) with \(k-1\) centered low digits and one unrestricted top digit gives coefficient heights at most \(4(s+1)b,4b\), respectively. The bound uses \(U,V\le b^k\), including arbitrarily unbalanced splits. Decompose the chosen \(J\) in the same trace basis with coefficients \(A_\ell,B_\ell\). The differences of the two coefficient pairs vanish at \(t_0\bmod\ell\) by evaluation at \(s,s+1\) and subtraction, since these arguments differ by one. The difference in the \(A\) coordinate has degree at most \(k-1\) by monicity. Add to each integral coordinate \(2(T-t_0)\) times a centered coefficient lift of its corresponding local difference divided by \(2(T-t_0)\). This preserves the exact evaluations and binary reductions and produces \(G=A(P)+XB(P)\) reducing to \(J\). Each coefficient height increases by at most \(\ell(b+1)\).

The resulting \(F=A^2+CAB-TB^2\) has \(F(P)=G(X)G(C-X)\) and \(G(s)=U,G(s+1)=V\). A public height accommodating every such patched witness is
\[
 H_{\rm plant}=(k+1)(A_*^2+CA_*B_*+B_*^2),\quad
 A_*=4(s+1)b+2Y(b+1),\quad B_*=4b+2Y(b+1).
\]
This proof uses the hidden split only to establish existence. The sampling algorithm uses the public \(n\).

## Exact uniform law on the full height box for each chosen prime

Construct a feasible monic \(F_0\) with the required binary reduction and exact evaluation, of height \(H_0\le4b+3\), by the same radix interpolation with the highest free digit now at degree \(d-1\). Put \(m=d-1\). Before imposing the height, the fields in the binary and integer fiber correspond bijectively to \(E\in\mathbb Z^m\) via
\[
             F=F_0+2(T+b)E,\qquad \deg E\le d-2 .
\]
For each sampled \(F_\ell\), invert this equation modulo \(\ell\) to get a unique residue vector \(x\) for \(E\). Choose an integer \(H\ge\max(H_{\rm plant},100d(H_0+2Y(b+1)))\). Taking the least such integer gives \(H=n^{o(1)}\) at the native choice and \(H=\operatorname{poly}(L)\) at fixed radix. Keep the selected prime fixed throughout all retries.

At native radix one eventually has \(b\ge100d\). Put
\[
 U_0=\left\lfloor\frac{H+H_0}{2(b-1)}\right\rfloor,\qquad
 V_0=\left\lfloor\frac{H-H_0}{2(b+1)}\right\rfloor .
\]
The height cutoff contains the inner \(E\)-cube of radius \(V_0\) and lies in the outer cube of radius \(U_0\). This follows by inspecting a largest coefficient of \(E\) in \((T+b)E\). Enlarge each outer interval to an integer interval starting at \(-U_0\) of length \(\ell\lceil(2U_0+1)/\ell\rceil\). Choose each coordinate uniformly in its specified class in that interval. Reject if the true height exceeds \(H\), and on rejection redraw both \(F_\ell\) and the coordinates. All class slots have the same size and the reductions were uniform, so every eligible field has equal weight. Each class has at least \(\lfloor(2V_0+1)/\ell\rfloor\) inner ranks per coordinate. The inner-to-outer side ratio is \(1-O(1/d)\) from the stated guards and is bounded away from zero with those constants. Raising to \(m\) gives a constant lower bound on acceptance. All ranks have polynomial binary length.

At fixed radix one can avoid losses exponential in \(d/b\) by using exact lift counts. Write \(C_x(D)\) for the number of fields of height at most the integer \(D\) for which \(E\bmod\ell=x\), and write \(0\) for the zero vector in this notation. Set \(\delta=\ell(b+1)\). Subtracting a centered representative of \(x\) shifts \(F\) by height at most \(\delta\), so \(C_x(H)\le C_0(H+2\delta)\).

These counts, including the reference count, have a polynomial-time radix recurrence. Compute the residue polynomial \(F_0+2(T+b)x\bmod\ell\), combine its prescribed coefficient residues with the binary ones by CRT, and use the carry starting from \(a_0=n\). At level \(i<d\) take each allowed coefficient \(f_i\in[-D,D]\), and continue to \(a_{i+1}=(a_i-f_i)/(-b)\) if integral. Require \(a_d=1\). There are \(O(1+D/(b-1))\) possible carries per level since \(|a_i-n/(-b)^i|\le D/(b-1)\). The counts have \(O(d\log(2D+1))\) bits. Exact suffix counts also give a uniform field by integer unranking.

For a uniform eligible \(F_\ell\), accept its class with probability \(C_x(H)/C_0(H+2\delta)\). On acceptance draw a uniform field in that class by the recurrence. To bound retries, let \(\mathcal B=\{e\in\mathbb R^m:\|2(T+b)e\|_\infty\le1\}\). It is a bounded full-dimensional symmetric body. Tile the space with side-\(\ell\) cubes centered on \(x+\ell\mathbb Z^m\). Within a cell the norm of the displacement under \(2(T+b)\) is at most \(\delta\). The union of cells with eligible centers for height \(D\) therefore contains \((D-H_0-\delta)\mathcal B\) and is contained in \((D+H_0+\delta)\mathcal B\), for \(D>H_0+\delta\). The volume bounds apply for every class, including zero. In particular,
\[
 \frac{C_x(H)}{C_0(H+2\delta)}
 \ \ge\ \left(\frac{H-H_0-\delta}{H+H_0+3\delta}\right)^m .
\]
The public height guard gives an absolute positive lower bound. The resulting integer field is uniform over the same full fiber given \(\ell\). Its expected bit work is polynomial in \(L\) since \(b=6\), \(d=O(L)\) and \(H+2\delta=\operatorname{poly}(L)\).

Both algorithms provide the split test and proper factor readout for any held field. Establishing an adequate rate for that test under a distribution we can sample would turn the support theorem into a factoring algorithm with a quantified running time.
