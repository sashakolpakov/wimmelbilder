# An all-height conic count that reduces to one bit

Let \(N=pq\) with distinct primes \(p<q\), let \(n=\lceil\log_2(24N)\rceil\), and put \(P=n^8\). On this family, factoring and answering the Boolean queries below reduce to each other with deterministic polynomial bit overhead. The reduction uses the single scale \(h=1\). At every auxiliary prime, at least one of at most \((r-1)/2\) queried ordinates gives an affirmative answer.

Trial-divide through \(256P\), returning a proper factor if found. In the remaining case \(256P<p<q\). For each prime \(P\le r\le2P\) with \(r\equiv5\bmod12\), choose \(c\in\{2,6\}\) so that \(-cN\) is a square modulo \(r\), and set \(s=cN\). Exactly one \(c\) works because \((3/r)=-1\). Compute any \(b^2\equiv-s\bmod r^2\) by testing residues modulo \(r\) and lifting. Define
\[
 F(x,y)=r^2x^2+2bxy+\frac{b^2+s}{r^2}y^2 .
\]

## The Boolean query

For \(1\le t\le(r-1)/2\), let \(C(t)\) count the primitive points \((x,2t)\) with \(F(x,2t)=m^2,\ m>0\), at all heights. Write \(V=r^2x+2bt\). Since \((rm)^2=V^2+4st^2\), the positive integers
\[
                  D=(rm+V)/2,\qquad E=(rm-V)/2
\]
satisfy \(DE=st^2,\ D\equiv bt\bmod r\). Conversely, given \(D\mid st^2\) with this residue, \(E=st^2/D\) satisfies \(E\equiv-bt\bmod r\), and
\[
              D(D-E-2bt)=(D-bt)^2-(b^2+s)t^2\equiv0\bmod r^2.
\]
As \(r\nmid D\), this gives integers \(m=(D+E)/r>0\) and \(x=(D-E-2bt)/r^2\). Retaining exactly the divisors with \(\gcd(x,2t)=1\) is a bijection with the points counted by \(C(t)\). In particular the untruncated count is finite. [Fixed-ordinate divisor criterion](small-ordinates-on-scaled-conics-and-prime-residue-lists.md)

Let \(C_0(t)\) count the retained divisors of the two known types \(D=d\) or \(D=Nd\), with \(d\mid ct^2\). This baseline is computable in polynomial bit time by enumerating \(d\) and applying the same residue and primitivity tests. Indeed \(ct^2\le6P^2\) and \(\gcd(ct^2,N)=1\). The query asks whether \(C(t)>C_0(t)\). An affirmative answer means exactly that one retained divisor contains \(p\) and the complementary divisor contains \(q\), in either order. Call such a point mixed.

## A guaranteed affirmative answer at every prime

In the proof choose \(t\) as the absolute value of the centered residue of \(q/b\bmod r\). It is nonzero and at most \((r-1)/2\). Consider the two sides \(q\) and \(cp t^2\). Their product is \(st^2\), and their residues are \(bt,-bt\) in some order. Use the side congruent to \(bt\) as \(D\) and the other as \(E\). The resulting \(x\) is odd since exactly one side is even. For each odd \(\ell\mid t\), the difference \(D-E\) is \(\pm q\bmod\ell\), a unit. Hence \(x\) is coprime to \(2t\) and this is a mixed point. The procedure finds an affirmative ordinate by trying the finite range; the proof's choice uses the unknown prime only to establish existence.

In fact **every mixed point in this range has \(m<N\)**. Its sides can be written \(qw,pu\) with \(wu=ct^2\). Then
\[
       m=\frac{qw+pu}{r}\le\frac{q(ct^2+1)}r
          \le q(3r/2+1/r)<2qr<N .
\]
Thus a query that truncates *both* \(C\) and \(C_0\) at \(m\le N\) gives exactly the same bit. For the literal untruncated version, even defining points have \(m\le(st^2+1)/r=O(Nr)\), so all witness coordinates and heights have \(O(n)\) bits. This size estimate does not give a polynomial-time scan over those heights.

## Decoding and the converse

Stop at the first affirmative \(t\) for each \(r\). Supply the integer CRT decoder with the residue list
\[
                L_r=\{\,\pm bt/w\bmod r:\ w\mid ct^2\,\}.
\]
All denominators are units modulo \(r\). Some \(qw\) is a side of a mixed point and has residue \(\pm bt\), so \(q\bmod r\in L_r\). The number of candidates is at most \(2\tau(ct^2)=P^{o(1)}\) uniformly, by the divisor bound. The divisors are efficiently enumerable since \(ct^2\le6P^2\).

For \(k\) tested primes write \(S=k\lfloor\log_2P\rfloor\) and \(J=k^{-1}\sum_r|L_r|\). The fixed-progression prime number theorem gives \(S\asymp P\). The known integer CRT list decoder recovers \(q\) when its agreement exceeds \(4\sqrt{\lceil\log_2(2N)\rceil J/S}\), which tends to zero here; the agreement is one. It verifies integer candidates by gcd. Finite smaller inputs can be treated directly. There are \(O(P^2)\) Boolean queries and polynomial bit overhead in \(n\). [Integer CRT list proof and implementation bounds](small-ordinates-on-scaled-conics-and-prime-residue-lists.md)

Conversely, given \(p,q\), enumerate the possible \(D=d,pd,qd,Nd\) for \(d\mid ct^2\), applying the displayed tests. This computes the exact full count, its baseline and either height convention in polynomial bit time per query. Consequently a quarter-exponent algorithm for the exact Boolean measurement on these inputs would suffice for quarter-exponent factoring, and factoring at that cost would supply the measurement. The Boolean evaluation itself is the remaining cost.
