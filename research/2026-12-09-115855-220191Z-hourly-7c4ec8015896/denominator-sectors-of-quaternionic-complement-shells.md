# Denominator sectors of a quaternionic complement shell

Let \(N>1\) be odd. Supply a two-column, two-row matrix \(C=(v,w)\) of integer-coordinate quaternions with \(C^*C=NI_2\). Require \(h(v,\mathcal O^2)=\mathcal O\), where \(\mathcal O\) is the Hurwitz order and \(h(v,x)=\sum_i\bar v_i x_i\). In \(\mathbb Z^8\) put
\[
 K=(v,vi,vj)^\perp,\qquad S=\{x\in K:x\cdot x=N\},\qquad t=(vk)\cdot x.
\]
For **each supplied divisor** \(m\mid N\), all points with \(N/\gcd(t,N)=m\) can be listed in time polynomial in \(\log N\). There are at most ten per divisor, including for nonsquarefree \(N\). The scan at \(m=N\) also tests the complete set of ten explicit Hopf points. For \(N=pq\) with \(p<q\) distinct odd primes, its probability of revealing a proper gcd under the uniform primitive physical frame law is between \(q/(q^2-1)\) and \(5/(p-1)+5/(q-1)\). For balanced semiprimes this is of order \(N^{-1/2}\). At least \(2/7\) of the full shell gives a proper gcd for every supplied frame when \(N\) has at least two distinct prime divisors.

## The graph and the denominator

The quaternion frame supplies \(g\bmod N\) with \(|g|^2=-1\bmod N\) and
\[
 (v a+w\beta)/N\in\mathcal O^2\ \Longleftrightarrow\ \beta=g a\bmod N\mathcal O.
\]
For example take \(g=h(w,z_0)\) for a solution \(h(v,z_0)=1\), obtained by integer normal forms. Then \(N z_0=v+w g\) and the Hermitian kernel of \(v\) is \(w\mathcal O\). The convention uses left multiplication by \(g\). Put \(b=gk\) in the four ordinary quaternion coordinates modulo \(N\), well defined since \(N\) is odd. Expansion along the eight orthogonal columns of the real frame gives the bijection
\[
  x\ \longleftrightarrow\ (t,\beta),\qquad
  t^2+\|\beta\|^2=N^2,\quad \beta\equiv tb\bmod N,\qquad
  x=(vk\,t+w\beta)/N .
\]
Here \(\beta=h(w,x)\) has integer coordinates. In the reverse direction the numerator has integer coordinates and odd denominator, so Hurwitz integrality gives ordinary integrality. These graph and shell identities, and the construction of the five Hopf axes used below, are from [Quinary sections and explicit Hopf completions](quinary-sections-and-explicit-hopf-completions.md).

Set \(d=\gcd(t,N)\), taking \(\gcd(0,N)=N\), and \(m=N/d\). Division by \(d\) gives \(t=ds,\ \beta=d\gamma\) and
\[
 y=(s,\gamma)/m,\qquad y\cdot y=1,\qquad
 \gamma\equiv s b\bmod m,\quad \gcd(s,m)=1.                    \tag{1}
\]
The reduced denominator of \(y_0=s/m\) is the common denominator of \(y\). For a named \(m\), construct a lattice \(J_m\) in the ordinary rational five-space. Write \(h=(1,b\bmod m)\) in integer coordinates and choose \(\ell\equiv h\bmod m\) with \(\ell^2\equiv0\bmod m^2\), writing \(u^2=u\cdot u\) for vectors. Take \(\ell=h+m a e_0\) and solve \(2a\equiv-h^2/m\bmod m\). Define
\[
 H_m=\{z\in\mathbb Z^5:z\cdot h=0\bmod m\},\qquad
 J_m=H_m+\mathbb Z\,\ell/m .
\]
Use \(J_1=\mathbb Z^5\). The pairing and norm of the added generator are integral. Both indices \([\mathbb Z^5:H_m]\) and \([J_m:H_m]\) equal \(m\), using \(h_0=1\) and \(\ell\in H_m\). Thus \(J_m\) is integral and unimodular. Two admissible lifts differing by \(m z\) satisfy \(2\ell\cdot z=0\bmod m\) by the norm condition and therefore give the same lattice.

A vector in (1) has the form \(y=s\ell/m+z\) with \(z\) integral. Since \(y^2=1\), the cross term gives \(m\mid 2s(\ell\cdot z)\), so \(z\in H_m\). Conversely every \(y\in J_m\) of norm one has \((my)_{\rm tail}\equiv(my)_0 b\bmod m\). Keeping the axes with first-coordinate denominator exactly \(m\) therefore gives precisely (1), with \(t=Ny_0,\ \beta=Ny_{\rm tail}\). More generally, every norm-one \(y\in J_m\), even with smaller denominator, gives an actual point of \(S\) by this same scaling, since \(m\mid N\).

Every positive integral unimodular lattice of rank \(r\le5\) is isometric to \(\mathbb Z^r\). Indeed take shortest vectors in successive orthogonal projections. Their squared lengths \(B_i\) satisfy \(B_{i+1}\ge3B_i/4\) by lifting a shortest projected vector with its coefficient on the preceding shortest vector in \([-1/2,1/2]\). Since \(\prod B_i=1\), the first vector has squared length at most \((4/3)^{(r-1)/2}<2\). Its unit line splits off integrally, and induction applies. Integer normal forms construct \(J_m\) after scaling by \(m\). Exact fixed-dimensional shortest-vector search followed by integral orthogonal splitting gives the five unit axes and their negatives in polynomial bit work. All input basis heights have \(O(\log N)\) bits and the number of splits is fixed. In particular the whole shell has at most \(10\tau(N)\) points. If the divisors are supplied, concatenating their exact-denominator lists enumerates the shell once.

## Prime sectors and the Hopf axes

Write \(h_m\) for the number of signed axes in \(J_m\) with denominator exactly \(m\). Then \(h_1=10\). For prime \(p\mid N\), \(J_p\cap\mathbb Z^5=H_p\), so the denominator-one axes in \(J_p\) are exactly the signed coordinate axes perpendicular to \(h\bmod p\). Hence
\[
 h_p=10-2\#\{i\in\{1,2,3,4\}:b_i=0\bmod p\}\ \ge 4.            \tag{2}
\]
The first coordinate of \(h\) is one and \(b^2=-1\bmod p\). If \(N\) has two distinct prime divisors, the two corresponding sectors contribute at least eight points with a proper gcd. Only the sectors \(1,N\) can fail and together contain at most twenty points. The full-shell fraction follows.

For the \(m=N\) scan, the five explicit Hopf axes in the referenced construction give norm-one \(y_i=(t_i,\beta_i)/N\) forming an orthonormal basis of the rational five-space. Their graph residues are \(t_i h\bmod N\) and \(\gcd(N,t_1,\ldots,t_5)=1\). To check that they generate this very \(J_N\), write \(y_i=t_i\ell/N+z_i\) with \(z_i\) integral. At \(p^e\parallel N\) choose \(i\) with \(p\nmid t_i\). The integer \(y_i^2\) gives \(p^e\mid\ell\cdot z_i\). The integer \(y_i\cdot y_j\) then gives \(p^e\mid\ell\cdot z_j\) for every \(j\). Applying this at every prime proves \(z_j\in H_N\). Thus scanning \(J_N\) and scanning the five Hopf-coordinate gcds give exactly the same success event.

## An adjacent-prime test under the actual frame law

Use the uniform physical frame with order-primitive first column, including its uniformly drawn physical companion. This law is acquired in expected polynomial bit work. Primitive odd-primary labels of the pulled-back overlattice are precisely the graphs \(\beta=g a\), with \(g\in\mathcal O/N\mathcal O\) of norm \(-1\). Each graph has the same physical multiplicity by the fixed-odd-label count. Physical restriction at two leaves this count independent of \(g\). Right multiplication by \(k\) is a bijection preserving norm. Thus \(b\bmod N\) is uniform on \(b^2=-1\bmod N\). In particular \(b_p,b_q\) are independent uniform sphere points for \(N=pq\). This uses the unconditional uniform primitive law. Conditioning on additional coordinate tests can change it. See [the primitive physical sampler](real-complement-comparisons-for-physical-quaternion-companions.md), [the graph parametrization, Section 3](metacommutation-and-the-real-companion-class-diagonal.md), and [the physical count per odd label, Section 5](uniform-physical-two-row-quaternion-frames.md).

For \(N=pq\), condition on \(b_p\). A denominator-\(p\) unit axis \(y=(t_0,c)\) of \(J_p\) belongs to \(J_N\) exactly when
\[
                         t_0+c\cdot b_q=0\bmod q .                \tag{3}
\]
All denominator-\(p\) axes of \(J_N\) arise this way. Indeed at \(p\) the two neighbor lattices agree because localizing \(J_N\) gives the index-\(p\) hyperplane plus \(\mathbb Z_p\,\ell/p\), since \(q\) is a unit, and lift-independence identifies it with \(J_p\) locally. At \(q\) the axis is integral, so membership is exactly its membership in \(H_q\). At other primes both lattices are ordinary. This also proves the assertion with \(p,q\) interchanged.

There are \(q^3-q\) choices of \(b_q\), by the split quaternion norm (the number of two-by-two matrices of determinant \(-1\)). If \(c^2\ne0\bmod q\), intersect the hyperplane in (3) with this sphere by writing \(b_q=-t_0c/c^2+z,\ z\perp c\). The ternary norm on \(c^\perp\) has determinant \(1/c^2\) up to squares and the prescribed value is \(-1/c^2\), since \(t_0^2+c^2=1\). There are \(q^2+q\) solutions. To see the sign directly, any nondegenerate ternary form over this field splits a hyperbolic plane. After diagonalization two translated nonzero multiples of the set of squares must intersect since each has \((q+1)/2\) elements, giving an isotropic vector with last coordinate one. For \(XY+dZ^2=s\ne0\), counting \(XY=s-dZ^2\) gives \(q^2+q\chi(s/d)\), where \(\chi\) is the quadratic character. Here \(\chi(s/d)=\chi(-s\det(c^\perp))=1\).

If \(c\ne0,\ c^2=0\), then \(t_0=\pm1\bmod q\). Use an isotropic partner of \(c\) pairing to one. The hyperplane fixes the partner's coefficient to \(-t_0\ne0\). After choosing the two perpendicular coordinates, the norm equation determines the coefficient of \(c\) uniquely. This gives \(q^2\) solutions. If \(c=0\), equation (3) is impossible. The exact conditional probabilities are therefore \(1/(q-1),\ q/(q^2-1),\ 0\), respectively.

For \(p<q\), any denominator-\(p\) axis has \(c\ne0\bmod q\). The integral coordinates of \(pc\) have absolute value at most \(p\), and \(c=0\) over the rationals would force \(y=\pm e_0\). Equation (2) supplies at least one such axis. Apply its lower probability bound in (3), and apply a union bound to the at most five unoriented axes in each adjacent lattice for the upper bound. This proves
\[
 \frac{q}{q^2-1}\ \le\ 
 \Pr\{\text{some Hopf-coordinate gcd is proper}\}
 \ \le\ \frac5{p-1}+\frac5{q-1}.                                \tag{4}
\]
For comparison, each particular coordinate of \(b_p\) vanishes with probability \(1/(p-1)\), by the same ternary count with \(c\) a coordinate unit and \(t_0=0\). Except on a set of probability at most \(9/(p-1)+9/(q-1)\), all four coordinates are nonzero at both primes and (4)'s mixed-axis event fails. On this event (2) gives \(h_p=h_q=10\). No integral axis lies in \(J_N\), and there is no axis of intermediate denominator, so \(h_N=10\) as well. The shell then has forty points, exactly twenty giving a proper gcd, while the explicit Hopf scan gives none.
