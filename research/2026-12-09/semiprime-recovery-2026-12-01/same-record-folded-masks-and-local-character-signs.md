# Repeated labeled masks on one arithmetic record

Let \(N=pq\) for distinct odd primes and \(U=(\mathbb Z/N)^\times\). Write
\(J(x)=(x/N)\) and \(\chi_p(x)=(x/p)\), and likewise at \(q\).
On a good spatial table take a uniform unit \(x\) and the two local signs
\((\chi_p(x),\chi_q(x))\) in a fixed order. In a public comparison experiment
draw the same kind of \(x\) and give the two signs \((Z,J(x)Z)\), with \(Z\)
an independent fair sign. Their product agrees with the public Jacobi symbol
in both experiments. Conditioning a uniform spatial record on being a unit
uses a constant expected number of spatial draws and public gcd tests,
with polynomial expected bit cost. The claims below
concern the subsequent unit records. [Spatial table](padding-two-character-spectra-and-reading-their-ratio.md)

The observer receives the two signs. On this **same** \(x\) it can ask up to
\(t\) adaptive questions of two kinds, with dense public integer polynomials
of degree at most \(d\ge1\).

* Ask if the least residue \([P(x)]_N\), reduced further modulo a chosen
  \(m\le N\), belongs to a cyclic interval modulo \(m\).
* Ask for the ternary sign \(J(F(x))\). First remove coefficients zero
  modulo \(N\). If the polynomial is zero, return zero. Otherwise take the
  gcd with \(N\) of its lowest-degree surviving coefficient. If this gives
  a proper factor, return it and stop this record.

Each choice can depend on the input, public table, independent coins,
previous records, the two reported signs and every answer already received.
The transcript exposes \(x\) through the specified answers. In particular,
intermediate residues in a modular exponentiation are private to the
measurement. The earlier one-mask estimate treats a fresh record for each
polynomial. Earlier work also treats packets of polynomial Jacobi scores
in a registered address cell and compares multiplicities at zero. Here the
joint transcript permits adaptive interleaving of folds and Jacobi scores
on one unit. [One-mask estimate](labeled-polynomial-mask-readings-on-a-balanced-semiprime.md) · [Registered address](full-address-polynomial-jacobi-controls.md) · [Polynomial multiplicity test](dilated-conic-correlation-and-character-test.md)

Put
\[
 A=(4+2\log(2N))^2,\qquad
 B=\big[2((2t+1)d+1)+1\big]
       \max_{r\in\{p,q\}}\frac{\sqrt r}{r-1}.
\]
For every fixed good table and independent public history the total variation
between the two transcript laws is at most \(\min(1,(6A)^t B)\). In
particular, for \(p,q\asymp\sqrt N\),
\(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\),
\(t=O(Q_N)\), and \(T,d\le\exp(O(Q_N))\), even \(T\) successive fresh
records have total variation at most \(N^{-1/4+o(1)}\). Equivalently, any
fixed output event has at most this much *additional* probability under the
true local labels. The comparison experiment itself knows \(N\).

## Expansion of a path

An interval indicator on the cyclic group of order \(m\) has normalized
Fourier coefficient absolute sum at most \(4+2\log(2m)\). This follows
from its finite geometric sum, bounding the nonzero coefficient at \(j\)
by \(1/(2\min(j,m-j))\) for \(1\le j<m\). For any real \(\alpha\),
the function \(w\mapsto \exp(2\pi i\alpha[w]_N)\) on the group of order
\(N\) has coefficient absolute sum at most \(4+2\log(2N)\). Its \(k\)-th
coefficient is bounded by \(\min(1,1/(2N\|\alpha-k/N\|))\), with value
at most one at coincidence. Group grid points by their distance from the
closest point to \(\alpha\) and sum the harmonic series on either side.
Expanding both times expresses the answer indicator of any interval test
as a sum of terms \(c_k e_N(kP(x))\) with \(\sum|c_k|\le A\), where
\(e_N(z)=\exp(2\pi i z/N)\). A negative answer uses the complementary
cyclic interval. This covers singleton intervals and folds with \(m\nmid N\).

For \(j\in\{-1,0,1\}\), indicators of its three possible values are
\((j^2+j)/2,\ 1-j^2,\ (j^2-j)/2\) for \(+1,0,-1\), respectively.
Choose a path after fixing the two reported signs and the observer's
coins. Its answer indicator \(W(x)\) is therefore a sum of terms
\[
             c\,J(H(x))\, e_N(G(x)),\qquad
 H=\prod_i F_i^{a_i},\quad a_i\in\{0,1,2\},
 \qquad \deg H\le 2td,\quad \deg G\le d .
\]
Omit exponent-zero factors entirely, take the empty product to be one,
and omit deterministic queries. The sum of absolute coefficients is at
most \((2A)^t\). The sum of additive phases still has degree at most \(d\).
A path ending in a coefficient gcd uses only the answers preceding the
terminating query. Thus no enumeration of the tree is needed to perform
the screen.

## Cancellation in at least one prime field

Each retained \(F_i\) has the same order of vanishing at zero in
\(\mathbb F_p[X]\) and \(\mathbb F_q[X]\), because its first surviving
coefficient is a unit. The same holds for \(H\), including \(H=1\).
In the expansion of \(\mathbb E_U[\chi_p(x)W(x)]\), a single term has
multiplicative polynomials \(XH\) at \(p\) and \(H\) at \(q\).
Their orders at zero have opposite parity. The polynomial with odd order
cannot be a constant times a square over the algebraic closure.

CRT splits the term's average into two prime-field unit averages, with
the additive polynomials obtained by scaling and reducing \(G\). At the
prime \(r\) with odd order, the complete mixed Weil bound is at most
\(2(\deg(XH)+d)\sqrt r\); this same upper bound works if \(H\) is the
odd-order factor or the additive phase is constant. Omitting \(x=0\)
costs at most one, and the unit average divides by \(r-1\). The other
prime-field average has absolute value at most one. Thus the term without
\(c\) is bounded by \(B\). Swapping \(p,q\) proves the identical bound for
\(\chi_q(x)\). The geometric nonsquare condition is sufficient on its own
in the cited mixed character bound. [Mérai, Shparlinski and Winterhof, Lemma 3.1](https://www.ricam.oeaw.ac.at/files/reports/22/rep22-33.pdf#page=9)

Fix reported signs \((u,v)\). The difference of probabilities of a particular
leaf in the two experiments is exactly
\[
 \frac14\mathbb E_U\big[ W(x)\{u\chi_p(x)+v\chi_q(x)\}\big].
\]
Indeed the real pair's indicator is
\((1+u\chi_p)(1+v\chi_q)/4\), whereas the comparison gives
\((1+uvJ)/4\) conditional on \(x\). Each leaf difference is at most
\((2A)^tB/2\). Sum over four tag pairs and at most \(3^t\) leaves per
pair, then divide by two for total variation. The same estimate holds
after averaging the fixed coins. A successive coupling on fresh records
costs at most \(T\) times the single-record bound, even when the next
tree depends on the previous transcript. On balanced inputs the logarithm
of the resulting upper bound is
\(-\tfrac14\log N+O(t\log\log N+\log(T(t+1)d)+1)\).

For interval tests alone no coefficient screen is needed. Even for
\(t\le(1/8-\epsilon)\log N/\log\log N\) with fixed
\(0<\epsilon<1/8\) and quarter-size \(T,d\), the bound is
\(N^{-2\epsilon+o(1)}\), by \(\log A=2\log\log N+O(1)\).
This is a restriction on the masks and the number of questions at each
record. A polynomial number of interval questions can reveal the whole
address by binary search. Its subsequent use, records linked across draws,
and other arithmetic masks require their own analysis.

## Keeping one half of the address in full

There is a direct matrix calculation for a different reader. It can retain
an entire half of the address and apply arbitrary functions to what it
keeps. Choose a public power of two \(L\) with
\(\sqrt N\le L<2\sqrt N\), and write the representative of \(x\) as
\(a+Lb\), \(0\le a<L\). Put \(D=\lfloor N/L\rfloor\). On the full
rectangle \(0\le a<L,\ 0\le b<D\), let a real score \(F(a,b)\)
lie in \([-1,1]\) and have matrix rank at most \(k\). Its values on
the remaining partial column can be arbitrary in \([-1,1]\).
For \(r=p,q\), with \(s=N/r\), define
\[
 E_r(k)=
 \frac{\sqrt{k r\,\lceil L/r\rceil\lceil D/r\rceil LD}
                   +L+N/s}{(p-1)(q-1)} .
\]
Then \(|\mathbb E_U\,\chi_r(x)F(a,b)|\le E_r(k)\).

To see the orthogonality behind the estimate, form the \(r\)-by-\(r\)
matrix \(C_{ij}=\chi_r(i+j)\). Its diagonal row inner product is
\(r-1\); for two distinct rows it is \(-1\), since the fractional
linear map \(z\mapsto(i+z)/(j+z)\) runs once over the field excluding
one as \(z\) runs over the field excluding \(-j\). Hence
\(CC^\mathsf T=rI-\mathbf1\mathbf1^\mathsf T\). The rectangular
address matrix repeats rows using \(a\bmod r\) and columns using
\(Lb\bmod r\). Since \(L\) is a unit modulo \(r\), its operator norm
is at most \(\sqrt{r\lceil L/r\rceil\lceil D/r\rceil}\).
The sum of the singular values of \(F\) is at most
\(\sqrt{k}\|F\|_{\mathrm F}\le\sqrt{kLD}\). Trace duality bounds the
complete rectangle correlation by the product of these two norms.
Omitting the multiples of \(s\) costs at most \(N/s\); the other
nonunits already have \(\chi_r=0\). The last partial column costs at
most \(L\). Division by the number of units proves the claim.

Suppose the observer gets both reported signs, the **exact** \(b\), and
a \(K\)-valued public sketch of \(a\). For each fixed sign pair, the
partition defining that sketch is independent of \(b\). For any event
in this transcript the signed acceptance score (one for acceptance,
minus one for rejection) has matrix rank at most \(K\), since rows with
the same sketch are identical. For each of the four sign pairs, substitute
its acceptance indicator in the leaf-difference formula above. Replacing
that indicator by its signed score contributes a factor \(1/2\), since
both local characters have mean zero on \(U\). Summing gives total
variation at most \((E_p(K)+E_q(K))/2\). The same argument allows the
exact low half and a sketch of the high half. If the retained half can
choose among \(M\) partitions, the rank is at most \(MK\), by writing
the score as the sum of \(M\) matrices on the corresponding disjoint
sets of columns.

On balanced inputs this is \(O(\sqrt{MK}\,N^{-1/4})\). Thus for a
quarter-sized library and quarter-sized sketches, even retaining half
the address verbatim gives only \(N^{-1/4+o(1)}\) additional event
probability over quarter-many fresh draws. A single Walsh sign on any
set of the address bits has rank one as a score, including masks spanning
both halves, because sign parity factors across the split. Conversely,
a bounded score with local sign correlation \(\exp(-O(Q_N))\) must
have address-matrix rank at least \(\sqrt N\exp(-O(Q_N))\) in this
balanced regime. Rank can be large for an easily evaluated function:
even the test \(a=b\) gives an identity submatrix. The inequality
specifies a necessary property of the score; it does not price its
evaluation or produce a score attaining the required correlation.

## What the complete addresses actually distinguish

For a positive sampling result no hidden good-table event is needed.
Select and retain a public unit \(d\) with \(J(d)=-1\); name \(p\)
by \(\chi_p(d)=+1\). For each record draw a uniform unit \(r\) and
a fair bit \(e\) and form \(X=[d^e r^2]_N\). This is the previously
acquired uniform law on \(\ker\chi_p\): squaring samples the subgroup
of squares at both primes and \(d\) switches the other local sign.
Every sample therefore has a true positive label at \(p\), while its
label at \(q\) is fair. [Local square subgroup and earlier positive-example separation for a shift](a-labelled-sample-for-one-mixed-root.md) · [Earlier conic labeled examples](paired-conic-measurements-and-factor-frequencies.md)

Give each address a random integer representative
\[
              W=X+Nj,\qquad j\text{ uniform in }[0,L_0),
 \quad L_0=2^{\lceil\log_2(16N)\rceil}.
\]
The lift preserves all characters of modulus dividing \(N\). It also
makes arithmetic tests using a different, coprime modulus easy to
analyze uniformly. For any \(h\le N\) coprime to \(N\), conditional
on any \(X\), the distribution of \(W\bmod h\) differs from uniform
in total variation by at most \(h/L_0\le1/16\). Each complete block
of \(h\) consecutive choices of \(j\) is a permutation of the residue
classes and the final incomplete block has mass less than \(h/L_0\).

Given \(m\) independent records, score an odd candidate modulus
\(1<h\le N\) by the fraction with Jacobi symbol \((W/h)=+1\). The
score of \(p\) is exactly one. For every *squarefree* \(h\ne p\)
the expected score is at most \(9/16\). Indeed write
\(h=h_0h_1\) with \(h_0=\gcd(h,N)\) and \(\gcd(h_1,N)=1\).
If \(h_1>1\), its Jacobi character is nonprincipal, so on the uniform
residues its probability of either specified sign is at most \(1/2\)
(zero is possible). Conditional on \(X\), the sign modulo \(h_0\)
is fixed, with the factor \(h_0=1\) interpreted as sign one.
Apply the lift bound to \(h_1\). If \(h_1=1\), the only false cases
are \(q\) and \(N\), and both signs are fair on the original subgroup.
The same \(9/16\) bound holds for **every odd nonsquare** \(h\) coprime
to \(N\), since at least one prime in \(h\) occurs to an odd power
and a uniform unit then has a fair Jacobi sign. This assertion about
the law does not require factoring \(h\) to evaluate a sample score.

For \(0<\delta<1\) take \(m=\lceil32\log(N/\delta)\rceil\).
Hoeffding bounds the chance any individual false candidate in these
classes scores at least \(3/4\) by \(\exp[-2m(3/16)^2]\).
A union bound over the at most \(N\) candidates is at most \(\delta\).
Thus, on a single actual transcript, \(p\) is the unique odd squarefree
candidate with score at least \(3/4\). More generally **every odd
nonsquare candidate with that score gives a proper gcd with \(N\)**;
the candidate \(N\) itself was included among the false cases.
This conclusion holds for a candidate chosen after all the data
are seen. The true candidate and each false coprime candidate differ
on more than a quarter of the sampled positive tests, so fewer than
\(m/8\) adversarially corrupted tests preserve their strict ordering.

All \(W\) have \(O(\log N)\) bits. Unit rejection and sampling the
naming unit take constant expected numbers of attempts on distinct
odd semiprimes. Generating the data and scoring any **specified**
candidate by the Euclidean Jacobi algorithm take polynomial bit work
in \(\log N+\log(1/\delta)\), for every factor ratio. An exhaustive
scan of candidate moduli still costs \(O(N)\) such evaluations.
The sample result identifies a constant score gap using actual full
addresses; finding a high-scoring candidate in quarter-exponent work
is the computational question.
