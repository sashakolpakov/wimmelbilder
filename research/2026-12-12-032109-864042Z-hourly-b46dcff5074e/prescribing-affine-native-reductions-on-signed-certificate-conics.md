# Prescribing affine reductions on signed diagonal conics

Alexander Kolpakov — Thanksgiving 2026

Let \(N>1\) be odd and possibly unfactored. Let \(A,B,T\) be positive odd integers coprime in pairs and coprime to \(N\), with their prime factorizations supplied. Allow \(T=1\). Write \(C=\tau NT\) for \(\tau\in\{1,-1\}\) and \(J=ABNT\). Suppose we have square-unit certificates
\[
 x^2=B/A\pmod {NT},\qquad a^2=-C/B\pmod A,
                    \qquad b^2=C/A\pmod B .
\]
The part of \(x\) modulo \(N\) is the chosen root \(X\). Roots at known prime factors of \(A,B,T\) can be constructed from the indicated residue tests, lifted to their known powers and assembled by CRT in expected polynomial bit time. A choice at any of those factors may be supplied. For unit residues \(U,V,W\bmod N\) with \(U=XV\), the following algorithm produces a primitive integer triple on
\[
             Au^2-Bv^2=Cw^2,\qquad
             u/w=U/W,\quad v/w=V/W\pmod N .
\]
Thus both affine quotients may be specified modulo the full odd modulus, with \(w\) a unit. Once the certificates are given the algorithm is deterministic, has polynomial bit complexity in all written inputs and has no relative size condition on \(A,B,N,T\). No factorization of \(N\) is used.

## The integral lattice and an effective chart

Use the lattice \(\Lambda\subset\mathbb Z^3\) cut out by
\[
              u=xv\pmod {NT},\qquad v=aw\pmod A,
                           \qquad u=bw\pmod B .
\]
Each congruence maps onto its corresponding cyclic scalar range, and the ranges are coprime. The ambient quotient is cyclic of order \(J\). On \(\Lambda\) take the symmetric pairing with diagonal matrix \(\operatorname{diag}(A,-B,-C)/J\). Substitution of the two arguments in the three congruences proves integrality. The index calculation gives determinant of absolute value one. A basis follows from HNF.

For completeness, a rational null direction can be found at this point without any height ordering. Within \(\Lambda\) take the kernel of the pairing's diagonal modulo 2, an additive character. Scale \((u,v,w)\) by the reciprocals of \((\sqrt{B|C|},\sqrt{A|C|},\sqrt{AB})\). The resulting kernel has covolume at most 2, and the form is diagonal with signs \((+, -, -\tau)\). Take a disk of radius \(\sqrt2\) in the equal-sign coordinates times an interval \((-\sqrt2,\sqrt2)\) in the other coordinate. Its volume is \(4\pi\sqrt2>16\), even after multiplying all radii by \(99/100\). Minkowski's theorem gives a nonzero kernel point in this contracted body. Every kernel point in the open original body has even integral form value strictly between \(-2\) and 2, hence is null. A fixed mesh of axis-parallel squares of side \(1/256\), retaining those with all corners strictly inside the original disk, covers the contracted disk. Integer bounds for the unscaled boxes follow by exact squared comparisons. Test each box for integer feasibility in an integral kernel basis, splitting into the six choices of a nonzero signed coordinate. Fixed-dimensional integer programming takes polynomial time in the binary bounds. [Lenstra, *Integer Programming with a Fixed Number of Variables*](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf)

Make the null vector primitive in the lattice basis. Unimodularity gives a vector pairing to one by extended gcd. Subtract a multiple of the null vector to reduce its self-pairing to \(e\in\{0,1\}\). These two vectors span a unimodular plane. Its integral orthogonal complement has rank one, with a primitive generator of self-pairing \(\eta=\pm1\). All basis constructions use integral matrices in dimension three with polynomially many bits. Write \(M\) for the resulting matrix of lattice-basis columns in ambient coordinates. In its coordinates the form is
\[
        2ij+e j^2+\eta z^2 .
\]
The integral parametrization used below is
\[
        q(s,t)=(-e t^2-\eta s^2,\ 2t^2,\ 2st).
\]
For coprime integers \((s,t)\) it has integer content 1 or 2. Any odd prime dividing all three would divide both parameters, and the 2-part is checked by their parities. When \(t\) is odd the middle coordinate has valuation one at 2, and when \(t\) is even the first coordinate is odd. The certificate lattice, parity cylinder and the one-residue primitivity sieve were developed in the earlier prescribed-sheet construction. Here the extra input consists of the specified affine reductions. [Rational globalization and the prescribed-sheet construction](https://github.com/sashakolpakov/wimmelbilder/blob/11fcec02bb5bc76e0dc5e51d1751595e9c1851ae/research/2026-12-12-005414-595659Z-hourly-35516061b3ef/rational-realization-of-liftable-native-isometries-and-isotropic-planes.md)

## Lifting both quotients

Put \(L=ABT\), a unit modulo \(N\), and choose ordinary integer representatives \(u_0,v_0,w_0\) of \(U/L,V/L,W/L\bmod N\). Let \(Q(u,v,w)=Au^2-Bv^2-Cw^2\). Its value on these representatives is divisible by \(N\). Choose \(k\bmod N\) by
\[
           2A u_0 k=-Q(u_0,v_0,w_0)/N\pmod N .
\]
The coefficient on the left is a unit. Then \(P^*=L(u_0+Nk,v_0,w_0)\) lies in \(\Lambda\): the auxiliary congruences vanish at the primes in \(L\), and the chosen native line is preserved. Also \(N^2\mid Q(P^*)\). The integral vector \((i,j,z)=M^{-1}P^*\) consequently satisfies \(2ij+e j^2+\eta z^2=0\bmod N\), since \(J=NL\) with \((L,N)=1\). It is primitive modulo every prime dividing \(N\), because its image has a unit coordinate there.

The following inversion uses no division by a nonunit. Write \(I=i+ej/2\bmod N\) and \(d=(j,N)\). Put \(N_\infty=(N,d^{\operatorname{bitlen}(N)})\) and \(N_0=N/N_\infty\), calculating the power modulo \(N\) if desired. These are coprime blocks consisting of full prime powers. Over \(N_0\), prescribe \((s,t)=(z/j,1)\). The conic identity \(2Ij+\eta z^2=0\) shows that the centered coordinates \((-\eta s^2,2t^2,2st)\) of \(q\) are \(2/j\) times \((I,j,z)\). Over \(N_\infty\), reduction at each underlying prime gives \(j=z=0\) and \(I\) a unit. Prescribe \((s,t)=(1,-\eta z/(2I))\). The centered coordinates are then \((-\eta/I)(I,j,z)\) modulo the entire block, again by the conic identity. This includes nilpotent \(j,z\) at prime powers. Omit either prescription when its modulus is one.

For each known prime \(\ell\mid L\), the matrix \(M\bmod\ell\) has rank two, since the Smith invariants are \((1,1,J)\). Its kernel is one projective point. The points \(q(s,1)\bmod\ell\) are pairwise distinct in the projective plane by their last two coordinates. Hence at least one of \((s,t)=(0,1),(1,1)\) avoids the kernel. Choose one such pair modulo each \(\ell\). Combine both coordinates by CRT with their prescriptions modulo \(N_0,N_\infty\), take integer representatives, and divide their common gcd. The common gcd is coprime to \(J\), so no projective reductions change. Divide \(q(s,t)\) by its intrinsic content before applying \(M\). Primes outside \(J\) cannot divide every ambient coordinate because \(M\) is invertible there. The auxiliary residues and the native target exclude every remaining prime. The result is an ambient primitive triple, projectively equal to \((U,V,W)\) modulo \(N\); its third coordinate is a native unit. This constructs actual rational numbers \(u/w,v/w\) with the stated reductions and exact rational gap \(C\).

## The ordinary conic and a tag-free example of the hypotheses

The same method applies to \(Au^2-Bv^2=w^2\), using only the certificate lines at \(A,B\) and now \(J=AB\). For any supplied native primitive projective point of this ordinary conic modulo \(N\), take \((i,j,z)=M^{-1}(U,V,W)^t\bmod N\) directly, since \(M\) is invertible there. The two conic charts and auxiliary CRT step lift that point. In particular \((X,1,0)\) is admissible. On the ordinary conic the two requirements \(u/w=X, v/w=1\bmod N\) would give \(AX^2-B=1\), whereas the supplied root satisfies \(AX^2=B\). The native degeneracy of the signed equation is precisely what allows both affine quotients in the first assertion.

For the tag-free pattern take \(T=1\), with \(A,B\) products of disjoint known odd primes \(3\bmod8\). Suppose at every prime of \(A\), \(B\) is a quadratic nonresidue, at every prime of \(B\), \(A\) is a quadratic residue, and \(\tau N\) is a square unit at all these primes. Then \(-C/B\) is a square at every prime of \(A\) and \(C/A\) is a square at every prime of \(B\). The ordinary certificates work as well, by taking \(C=1\). If \(X=1\) modulo \(N\), the signed equation consequently has a rational solution with \(u/w=v/w=1\bmod N\). The cost includes the written helper labels and certificate preparation. This conditional construction has no estimate for acquiring a bank having the required Legendre symbols and the prescribed native residue.

## Finite checks

The companion verifier constructs 1,088 signed lifts and eight ordinary lifts at \(N=45,77,225\). It includes both signs, tag 17, and prescribed ratios 1, 2 and 19. In 160 calls the second chart has nonzero nilpotent coordinates on its prime-power block. Every returned triple is checked for its exact equation, ambient gcd and projective reduction. For instance, with \(N=45,\ T=1,\tau=1,\ A=19\cdot131,\ B=11\cdot1699\), the target \((1,1,1)\) returns a primitive solution whose third coordinate is a unit modulo 45. The script uses PARI/GP to obtain its initial null vector only after it has constructed an integral Gram matrix and verified determinant \(\pm1\). The binary complexity proof uses the fixed-dimensional construction above. [Verifier](check_affine_reductions_on_signed_conics.py) · [Recorded output](check_affine_reductions_on_signed_conics.json)
