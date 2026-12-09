# Mixed-defect certificates on the actual endpoint-conditioned carry input

This note supplies an exactly computable error certificate for a specified family of representations of the actual factor relation. It does not construct representations with a small certificate on every input, and does not prove the all-input classical L[1/4,O(1)] goal. The construction uses the short-block operator proved in `composing-marked-carry-blocks-and-their-rank-limits.md`. The two-sided correction and cubic count argument are reproduced here from `/Users/sasha/morerumor/PHYSICAL_TENSOR_ERROR_WINDOWS.md`; no arithmetic small-error assertion is imported from that source.

## 1. One physical word, all local tests, true endpoints

Let N>=9 be odd, L its binary length and X=floor(sqrt(N)). Fix 1<=k<=L and partition all L public bits into m=ceil(L/k) blocks of lengths k_j<=k. Write M_j=2^(k_j), w_j for the jth word (least-significant block first), and K_j=k_1+...+k_j. Thus N=sum_j 2^(K_(j-1)) w_j. Higher words may be even or zero.

The physical word consists of the L-bit registers x=(a,z_1,...,z_(m-1)), with z_0=z_m=0. Restrict only a globally to odd addresses 3<=a<=X. Every internal z_i initially ranges over ALL L-bit words. A simultaneous guard 0<=z_i<a for every internal carry is NOT assumed to have a small representation. Read bits in the fixed order

    a_i,z_(1,i),...,z_(m-1,i),        i=0,...,L-1.

There are n=mL bits. The a-range guard is a constant-width comparison automaton in this order. Endpoints are substituted constants, not independently sampled registers.

For each block use the Boolean local relation

    b_j(x)=sum_(0<=q<M_j) 1{q a+z_(j-1)-M_j z_j=w_j}
                            1{0<=z_(j-1),z_j<a}.

For fixed odd a and a legal incoming carry, q is the unique residue [a^(-1)(w_j-z_(j-1))]_(M_j); the corresponding z_j is legal. Equivalently, the block is the permutation z_j=[(z_(j-1)-w_j)M_j^(-1)]_a of the a legal carries. Thus each feasible local word has one selector, including even higher words. The conjunction I=prod_j b_j has exactly ONE accepted full tape for each a|N in the interval, and none for other a. Telescoping gives N=a sum_j 2^(K_(j-1))q_j. Conversely the composite permutation sends zero to [-N 2^(-L)]_a, zero exactly when a divides N.

The earlier construction writes b_j as an integer tensor train of width O(4^k) and length O(n): retain the bounded signed digit state, selector and two local comparison flags. Only current bits of a,z_(j-1),z_j need buffering; other physical positions use identity transitions. The a guard costs a constant factor. This explicitly acquires m local tests with both endpoints fixed, without acquiring a full anchored prefix or suffix table.

## 2. A mixed certificate that is computable here

Supply rational tensor trains A_0,...,A_m and B_0,...,B_m in that SAME order, with A_0=B_m=1. These are candidate functions, not asserted true prefix/suffix products. Put

    e_j=A_j-b_j A_(j-1),       d_r=B_(r-1)-b_r B_r,
    T=A_m-sum_j e_j B_j.

Forward and backward substitution give, pointwise,

    T-I = -sum_(j<r) e_j d_r prod_(j<i<r) b_i.                 (1)

For each j<r let u_jr be a product of any selected subset of intervening Boolean tests, including the empty subset. Then u_jr>=prod_(j<i<r)b_i, and both sides are nonnegative. More general guards require a proved pointwise domination and a charged contraction representation.

For s=binom(m,2) and a physical prefix pi define

    D_pi=s sum_(j<r) sum_(x extending pi, a allowed)
                       e_j(x)^2 d_r(x)^2 u_jr(x).             (2)

For m=1 set D_pi=0; T=I exactly. Equation (1) and Cauchy-Schwarz give

    sum_(x extending pi, a allowed) |T(x)-I(x)|^2 <= D_pi.    (3)

D is nonnegative and additive over physical children. Every term is a SAME-word contraction retaining the same a and shared carries; it is not a product of marginal error masses.

If each u_jr uses at most h intervening tests, expanding a term in (2) uses a bounded number of bank factors and h+O(1) local-test factors. Products use tensor products and sums direct sums. The a guard and literal prefix pins use the same order. Construction and exact contractions therefore cost

    2^O((h+1)k) poly(L, written rational bank size).            (4)

The polynomial charges all dimensions, entries and bit heights. Growing h is allowed with the displayed dependence; constant h gives the simplest short-block price. Common denominators of written entries and the at most 2^n physical paths bound exact arithmetic heights polynomially in the written data. No all-carry range guard is hidden in (4).

## 3. Exact counts, failed prefixes and physical witnesses

If D_pi<=1/64, every individual |T-I| is at most1/8 by (3). For H(t)=3t^2-2t^3 and v in{0,1}, |H(t)-v|<=(3+2|t-v|)|t-v|^2. Hence

    |sum_(x extending pi) H(T(x))-sum_(x extending pi) I(x)|
           <=(3+1/4)D_pi<=13/256<1/2.                       (5)

These sums still include the allowed-a guard. Two and three copies of T compute the first sum exactly; rounding gives the exact integer count, even if large. If D_pi>1/64, split; at a complete word use the original arithmetic checks. At each depth at most64D_empty prefixes exceed the threshold, since their nonnegative budgets sum to at most D_empty. Thus the entire count uses O(n(1+D_empty)) contracted queries or leaf checks, including unsuccessful branches. A positive count yields a full accepted word by descent, and its a is a proper divisor. A zero count is an exact absence answer. No uniqueness or isolation is required. Recursive factorization needs the same resource theorem on the resulting cofactors.

Within written linear bank spaces, fixing all A_j makes (2) a nonnegative quadratic function of the backward coefficients. Exact rational least squares with endpoint constraints and singular Gram matrices allowed finds its minimum; every Gram entry has price (4). The reverse direction also holds. This does not jointly optimize unknown banks or discover useful spaces.

A candidate's full invoice includes construction/search work, dimensions and coefficient heights, the factor2^O((h+1)k), and 1+D_empty. If all charges are exp(O(Q_N)), the procedure supplies the target count/witness work. No constructor or actual-law trial process with that bound for every applicable N has been proved. Computing D and rejecting an expensive candidate does not supply a good-candidate frequency.

## 4. Exact proper moments and the failure of trivial banks

The next statements concern an additional LEGAL-carry subset; they do not authorize inserting its whole indicator cheaply into (2). Fix an allowed a and restrict all internal carries to [0,a). For a PROPER subset J of the m edges, the number of tapes satisfying those checks is exactly

    a^(m-1-|J|).                                               (6)

Deleting at least one edge leaves a path forest. Each endpoint component has one anchored filling; no component has both endpoints. Each other component has a free starting carry with a choices, because all edges are permutations. There are m-1-|J| such components. For all edges, the count is instead 1{a|N}.

For zero banks A_j=0(j>=1), B_j=0(j<m), only e_1=-b_1,d_m=-b_m survive. If u_1m contains h distinct middle tests with h<=m-3, (6) implies the full-cube lower bound

    D_empty>=binom(m,2) sum_(odd 3<=a<=X) a^(m-3-h).           (7)

Even h=m-3 leaves one legal tape PER ADDRESS, including nondivisors. Thus these choices have D_empty=Omega(sqrt(N)) for large N. Allowing illegal carry words can only increase this nonnegative lower bound. This does not bound optimized physical-coordinate banks.

For a prescribed set F of failed checks, f=|F|, inclusion-exclusion in (6) gives exact multiplicity

    ((a-1)^f-(-1)^f)/a+(-1)^f 1{a|N}.                         (8)

For f=0 the first term is zero; for f=1 the count is1-1{a|N}. All proper multilinear success moments equal a^(m-1) times the corresponding moments of independent Bernoulli(1/a) bits. This is a moment identity, not independence of all m checks.

For fixed rational failure marks t_1,...,t_m, summing (8) gives the legal-tape partition sum

    Z_a(t)=[prod_j(1+(a-1)t_j)-prod_j(1-t_j)]/a
                      +1{a|N} prod_j(1-t_j).                 (9)

The bracket's numerator vanishes at a=0, so its quotient is a polynomial of degree<=m-1. Its sum over a written odd interval is paid by integer power sums in polynomial bit work in m,L and the marks' heights; binomial-difference recurrences suffice. All these lower-order parts are exactly priced. The remaining coefficient is precisely the divisor count times beta=prod_j(1-t_j). Any t_j=1 erases it. When beta!=0, an approximate aggregate recovers the count by rounding if its COMBINED absolute error is strictly less than |beta|/2. Equation (9) supplies neither that aggregate nor its accuracy.

For a spectral interpretation, let P_j be the a-by-a carry permutation matrix and E the all-ones matrix divided by a. Then P_j E=E P_j=E and

    P_1...P_m=E+prod_j(P_j-E).

The (0,0) entry is1{a|N}; the uniform term contributes1/a. On the zero-sum subspace every P_j-E is an isometry, not a contraction. Removing the known uniform component supplies no decay of the residual. This is not a lower bound for the remaining scalar or other representations.

The next structural question is specific: acquire small physical-coordinate banks whose same-word mixed defect (2) is small on the full endpoint-conditioned inputs, or construct a different paid joint contraction. Large ranks of separately acquired anchors do not refute that possibility; sparse final support and lower-order local moments do not establish it.

## 5. An acquired full-length projection beyond the uniform mode

For a public budget B>=1 and a written odd address interval I, the following PROJECTED, weighted full-length scalar has a direct exact supplier. It is not the divisor count. For each odd a, take the Fourier projector Pi_(a,d) onto characters of exact order d, for each d|a. Each affine carry permutation preserves that character subspace: translation multiplies a character by a phase and multiplication by a unit permutes the characters of the same order. Thus every Pi_(a,d) commutes with every block permutation. No intermediate carry table need be written to evaluate the projected zero-to-zero entry.

The full composite is z->2^(-L)(z-N) modulo a. Therefore

    (P_1...P_m Pi_(a,d))(0,0)=c_d(N)/a,
    c_d(N)=sum_(1<=r<=d, gcd(r,d)=1) exp(2 pi i r N/d).

The sign and the invertible power-of-two scale do not change this character sum. This identity includes d=1. Multiplying by a and summing the modes d<=B and all odd a in I gives exactly

    V_B(I)=sum_(odd d<=B) c_d(N) #{odd a in I: d|a}.          (10)

The right side is computable in B poly(log N,log(B+2),endpoint bit lengths) bit work: sieve the Mobius function, use

    c_d(N)=sum_(e|gcd(d,N)) e mu(d/e),

and evaluate the multiple counts by two floors. The divisor-pair sum costs O(B log(B+2)) integer contributions. All quantities are integers; the complex characters are only a proof device. Weighting by a avoids acquiring a sum of rational terms with many distinct denominators. The input endpoints determine the exact finite domain; no factoring oracle is required.

For example, if trial division finds no prime divisor of N through B, then c_d(N)=mu(d) for every d<=B. On any prime address p>B the only retained order is1, so its projected weighted value is1 whether or not p divides N. The FULL weighted value at that address is p if p|N, and zero otherwise. Indeed sum_(d|a)c_d(N)=a 1{a|N}. Thus the projection is an actual priced joint contraction, but the omitted address-dependent orders contain the remaining target contribution. Taking B=exp(O(Q_N)) prices (10) on the target scale and does NOT by itself price that remainder. No scalar lower bound is claimed.
