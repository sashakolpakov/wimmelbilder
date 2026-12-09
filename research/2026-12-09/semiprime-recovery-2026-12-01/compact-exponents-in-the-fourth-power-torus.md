# Compact exponents in the fourth-power torus

This examines large exponents supplied compactly, which were outside
the low-degree expansion bound in
[the arithmetic torus test](arithmetic-tests-on-the-fourth-power-torus.md).
The target remains complete classical expected `L_N[1/4,O(1)]`
factoring. The result below replaces the numerical exponent by its
actual local kernel size in the character-mean bound, and gives exact
identities for the natural public exponents N+1 and N-1. No general
target-cost acquisition of the selected prime's bit is established.

Let `N=rs`, `(2/r)=+1`, `(2/s)=-1`. Write

    a=(-1/r),  b=(-1/s),  eta=(-1/N)=ab,
    m_r=(r-a)/4,   m_s=(s-b)/4.

For the norm-one torus T in `(Z/NZ)[i]`, its fourth-power image C
has cyclic local groups of orders m_r and m_s. Here m_r is even and
m_s is odd. Exact uniform c in C is supplied by the existing sampler.

## The image size, rather than the written exponent

First choose any public positive integer E in binary, before drawing
the current independent c. Put `v=c^E` and

    g_r=gcd(E,m_r),   g_s=gcd(E,m_s).

These gcds are used only in the analysis. On each cyclic local group,
the maps c to c^E and c to c^(g_ell) have exactly the same image and
give its uniform law. Its size is `m_ell/g_ell`. Exponentiation costs
polynomial work in log N and log E; there is no need to expand a
degree-E expression.

Also choose a polynomial f(X,Y) of total degree at most d>=1 before
drawing the current c. Both E and f may depend on N and previous
transcripts, but neither may depend on this current sample. Consider
only the output

    J=Jacobi(f(Re(v),Im(v)),N).

Apply the public polynomial square classification from the linked
note to the *original* fourth-power pullback `f(u^4)`. Its cost is
polynomial in d and log N, independent of E. It either returns a
proper factor or classifies the original pullback as zero, scalar
times a square, or nonsquare over both prime fields. The zero case
still gives zero after exponentiation. The scalar-square case still
has the same public scalar character outside its zeros.

For the nonsquare case, define

    z_ell = min(1,(8d g_ell+1)/(ell-1)),
    b_ell = min(1,((8d g_ell-1)sqrt(ell)+3)/(ell-1)).

The output is within total variation

    z_r+z_s+b_r*b_s/2                                      (1)

of a fair sign. In the scalar-square case it is within z_r+z_s of
the known scalar Jacobi symbol. Thus on balanced inputs, away from
the trivial cap at one, the error is

    O(d(g_r/r+g_s/s) + d^2 g_r g_s/sqrt(N)).                 (2)

In particular large written E does not by itself produce an
informative mean: if d,g_r,g_s are target-size, (1) is negligible
even over target-size many fresh calls. When the local gcds are
larger, this bound can become uninformative; no small-bias claim is
made in that range.

### Why nonsquareness persists

Over an algebraic closure of F_ell, identify T with the multiplicative
group using a coordinate z. The rational function `f(u^4)` is a
Laurent polynomial in z^4. Hence its valuations at the two boundary
points z=0 and infinity are multiples of four. If this function is
not a scalar times a square, an odd valuation must therefore occur
at a point of the multiplicative group itself.

Since `g_ell|m_ell<ell`, the map `z -> z^(g_ell)` is unramified on
that group. It preserves the odd multiplicity at each preimage of
this point. Consequently `f(u^(4g_ell))` is still not a scalar times
a square. Its coordinate degree is at most d*g_ell.

The same rational parameter as in the linked proof now has a
numerator polynomial of degree at most `8d*g_ell`, with an even
denominator power. The ordinary quadratic Weil bound and its at
most three exceptional parameter terms give b_ell; its zero count
gives z_ell. CRT independence multiplies the two local means, and
the {-1,0,+1} total-variation calculation gives (1). This invokes the
same [Weil bound, Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14)
as the earlier proof. The exponent g_ell is a proof device, not an
integer the algorithm is assumed to know.

## Exact behavior of (N-eta)/4

The public integer

    E_0=(N-eta)/4

is odd on these inputs. Expanding the known product through the
local group orders gives

    E_0=4m_r*m_s+b*m_r+a*m_s.

Therefore, with `g=gcd(m_r,m_s)` (necessarily odd),

    gcd(E_0,m_r)=gcd(E_0,m_s)=g.                            (3)

This compact exponent removes exactly the common odd divisor of
the local orders. The resulting local image orders are m_r/g and
m_s/g; they are coprime, and the first remains even. The direct
coordinate-gcd receiver has exact success probability

    g/m_r + g/m_s - 2g^2/(m_r*m_s).                         (4)

If g=1, exponentiation merely permutes C and changes none of its
uniform coordinate-reading distributions. If g is large, it shrinks
the image and increases (4). Formula (1) quantifies the remaining
coordinate-character bound in terms of the same g. Equation (3)
does not compute g from N or prove that it is large.

The undivided exponent `N-eta=4E_0` has local gcds

    gcd(N-eta,m_r)=g*gcd(4,m_r/g),
    gcd(N-eta,m_s)=g.

The first additional multiplier is 2 when v_2(m_r)=1, and 4 when
v_2(m_r)>=2. This kernel-size distinction is the selected prime's
modulus-sixteen bit, but knowing that distinction exists does not
provide a way to count the kernel from its samples.

More generally, for j>=1 set

    S_j=sum_{t=0}^{j-1} N^(j-1-t)*eta^t,
    E_j=(N^j-eta^j)/4=E_0*S_j.

Then exactly

    gcd(E_j,m_r)=g*gcd(S_j,m_r/g),
    gcd(E_j,m_s)=g*gcd(S_j,m_s/g).                           (5)

The complementary odd exponent `(N^j+eta^j)/2` is coprime to g:
each odd prime dividing g sees N=eta, so that numerator reduces
to twice a unit. Equations (3)--(5) describe which part of the
unknown orders these natural choices can remove; there is no
uniform useful lower bound on the removed part here.

## Choosing an exponent after seeing the sample

For arbitrary E chosen from the current coordinates, its conditional
input is no longer uniform in C. The image-uniform argument behind
(1) must not be applied after such selection. This case remains
outside the character-mean theorem.

There is nevertheless a stronger exact restriction on the natural
coordinate-gcd receiver. Let L_r,L_s be odd primes dividing m_r,m_s,
respectively, and suppose every allowed exponent is coprime to
both. For a given sample c, even an exponent chosen after inspecting
all its coordinates can make `c_ell^E=1` only if c_ell already has
trivial L_ell-primary component. A uniform cyclic element has that
property with probability

    L_ell^(-v_(L_ell)(m_ell)) <= 1/L_ell.

Thus any number of these allowed exponent tests on one fresh c,
including adaptive choices using earlier results on that c, has
proper-gcd success probability at most

    1/L_r+1/L_s.                                           (6)

This is a single necessary event on the original sample, so there
is no factor equal to the number of exponent tests in (6).

The two-auxiliary-prime Linnik family in the linked note supplies
precisely this situation for target-size smooth exponents multiplied
by arbitrary products of `N^j-1` and `N^j+1` at target-size indices.
All those exponents avoid both auxiliary primes. Consequently that
family's `O(1/Y)` success bound survives inspecting the current c
before choosing exponents and testing many allowed exponents on it.
Fresh samples still cost separate draws, and the earlier natural
norm-gcd accounting also applies. This extends the receiver claim
only; it does not extend (1) to arbitrary sample-dependent reading
selection or constrain other arithmetic combinations of samples.

The unresolved positive step is a new method that uses this compact
arithmetic to acquire the selected bit on all inputs at the target
cost. Neither the exact image-size formulas nor the tested public
exponent families provide that method.

Verification: an independent analytical review checked the image-law
replacement, nonsquare persistence under the unramified power map,
scalar preservation, all displayed exponent identities, and the
separate sample-dependent receiver argument. Its clarification that
both E and f must precede the current sample is included above.
An exact finite arithmetic check covered all 1,470 ordered
mixed-character prime pairs below 400 and j=1,...,6. A separate
reviewer's check covered 924 such pairs below 300 and j=1,...,12,
with 60,984 identity, parity and gcd checks. Neither found a
violation. The proof, rather than these finite checks, supplies the
all-input statements within their scope.
