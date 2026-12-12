# Multiplicative shift marks in a fixed-ratio Jacobi bank

Alexander Kolpakov — Thanksgiving 2026

A conditional bank of quadratic-character readings has an exact sampler without native factors. Retaining the character of its common physical shift is free for one ratio, even with repeated readings. For two distinct ratios, retaining that same mark supplies precisely one local character of the least native prime. A different, explicitly chosen composite Jacobi arm makes the local character known on every odd input and therefore supplies the entire marked bank in polynomial expected bit time. The prime-arm information and the neutral composite construction have different arithmetic scope.

## The conditional bank

Let \(n\) be odd and composite, \(p\) its least prime, and \(q=n/p\). At a prime \(\ell\equiv3\bmod4\), \(\ell\ge7\), \(\ell\nmid n\), write \(\chi=\chi_\ell\) with \(\chi(0)=0\). Start with independent uniform choices
\[
 a\in\mathbb F_\ell^\times,
 \qquad t\in\{t\ne0:\chi(t)=-\chi(n)\},
\]
then condition on a supplied unit
\[
                   u=t/a^2,\qquad \chi(u)=-\chi(n).
\]
For written nonzero square ratios \(R_i\), let
\[
 F_i=\chi((a+p)(a+R_itq)),                               \tag{1}
\]
replacing each observed zero by a fresh independent fair sign. In particular repeated observations at the same ratio receive independent fills when their common raw value is zero. The numerical \(a,t\) are not returned.

For every possible \(a\), exactly one \(t=ua^2\) lies above this conditioned value of \(u\). Thus \(a\) remains uniform nonzero. Put \(y=a/p\). It too is uniform nonzero, and the raw reading is exactly
\[
           B_i(y)=\chi\big(y(1+y)(1+nuR_i y)\big).        \tag{2}
\]
This proves the unmarked sampler: draw \(y\), compute (2), and fill its zeros independently. It uses \(n,u,R_i\), not \(p\) or \(q\).

The uniform coset prior matters. If the original pad has a nonconstant relative mass \(\nu(t)\), the conditional weight of \(y\) is proportional to \(\nu(up^2y^2)\). The present factor-free sampling claim does not acquire that different, generally hidden weight.

The requested common mark is
\[
               J=\chi(a)=\delta\chi(y),\qquad
               \delta=\chi(p).                         \tag{3}
\]
Knowing \(\delta\) therefore suffices to append this mark to an arbitrary written bank. All multiplicative shift marks \(\chi(c_i a)\), for public units \(c_i\), are then \(\chi(c_i)J\); they do not require separate orientation bits. This statement does not append the numerical shift or an additive mark such as \(\chi(a+b)\), whose proxy contains the unknown translate \(b/p\).

## One ratio is exactly mark-independent

Fix one ratio, and put \(A=nuR\). It is a nonsquare, so \(A\ne1\). The raw sign has the two distinct nonzero zeros \(y=-1,-1/A\), whose characters are respectively \(-1,+1\).

For any nonempty collection of repeated observations at this ratio, its conditional product mean is zero at either zero site. Off those sites it is the raw sign for an odd number of reports and one for an even number. The mixed moment with \(\chi(y)\) vanishes in either case. For an even number this follows from
\[
 \sum_{y\ne0}\chi(y)-\chi(-1)-\chi(-1/A)=0.
\]
For an odd number it follows from the complete quadratic character sum:
\[
 \sum_{y\ne0}\chi(y)B(y)
   =\sum_{y\ne0}\chi((1+y)(1+Ay))
   =-\chi(A)-1=0.                                     \tag{4}
\]
The empty product also has zero mixed moment. Fourier inversion on the finite sign cube proves that \(J\) is a fair sign independent of the entire repeated word.

Consequently one fixed ratio, arbitrarily many independent zero-filled repetitions, and all public multiplicative marks can be sampled exactly without \(\delta\): use the public sampler (2), draw one additional independent fair \(J\), and multiply it by the written \(\chi(c_i)\). This is a statement about the full joint law, not just its individual marginals.

## Two distinct ratios supply the local factor character

Take two distinct square ratios and put \(A=nuR_1\), \(B=nuR_2\). They are distinct nonsquares. The integer
\[
 K(A,B)=\sum_{y\ne0}\chi(y)B_1(y)B_2(y)                 \tag{5}
\]
is public and computable by a field enumeration. There are exactly three distinct excluded unit sites, \(-1,-1/A,-1/B\). At each of the remaining \(\ell-4\) sites the summand is \(+1\) or \(-1\). Since \(\ell-4\) is odd,
\[
                   K(A,B)\text{ is odd and nonzero}.
\]
Independent fills give zero expected product at each excluded site, including the common zero. Hence the literal marked bank has
\[
          \mathbb E[J F_1F_2]
                   =\delta\frac{K(A,B)}{\ell-1}.        \tag{6}
\]
The sign and magnitude of \(K\) are public. Independent exact samples recover \(\delta\) with failure at most \(\alpha\) in
\[
             O\!\left(\frac{(\ell-1)^2}{K(A,B)^2}
                                \log(2/\alpha)\right)
\]
calls, at worst \(O(\ell^2\log(2/\alpha))\). An approximate sampler also suffices if its per-record total variation error is smaller than a sufficiently small constant times \(|K|/(\ell-1)\). No oracle for an exact zero flag is needed.

Conversely, (3) gives an exact sampler of every such bank when this one local character is supplied. Thus at numerical prime arms, producing the joint shift character for a two-ratio bank and determining \(\chi_\ell(p)\) are equivalent up to polynomial overhead and amplification. Distinct ratios and the stated independent-fill convention are essential: (4) proves that repetitions alone cannot supply this character.

A useful check with four readings is to repeat each of two ratios twice and set \(Z_i=F_{i,1}F_{i,2}\). Then
\[
                   \mathbb E[J(1-Z_1)Z_2]
                                  =\frac\delta{\ell-1}.\tag{7}
\]
Only the private zero \(y=-1/A\), of character \(+1\), survives. The common zero is removed by the zero mean of \(Z_2\). Formula (7) is not needed for the two-ratio proof, but fixes the orientation and the treatment of simultaneous zeros.

## What that character says about quadratic residuosity

Quadratic reciprocity gives
\[
                  \chi_\ell(p)=\left(\frac{-\ell}{p}\right).
                                                               \tag{8}
\]
In particular a public unit square root of \(-\ell\bmod n\) certifies \(\delta=+1\), and supplies the whole marked bank without factoring \(n\).

On a distinct-prime semiprime \(n=pq\), the public Jacobi symbol \((-\ell/n)\) is the product of the two local symbols. If it is \(-1\), \(-\ell\) is already known to be a nonsquare modulo \(n\). If it is \(+1\), the marked-bank character distinguishes the two remaining cases: \(-\ell\) is a square modulo \(n\) exactly when \(\delta=+1\). The same conclusion applies to a supplied unit \(b\) with a public relation \(b\equiv-\ell z^2\pmod n\), where \(z\) is a unit.

This prices a particular local character and the corresponding quadratic-residuosity decision. It does not produce such a relation for every \(b\), a prime arm with a prescribed square-root certificate, or a factorization algorithm from quadratic-residuosity decisions. A public Jacobi value \(+1\) alone does not provide the missing orientation.

## A neutral composite arm that works on every odd input

There is an actual all-input marked sampler if the arm is allowed to be a composite Jacobi modulus. Choose
\[
                         D=4n-1.
\]
Then \(D\equiv3\bmod4\), \((D,n)=1\), and \(-D\equiv1\bmod n\). For every native prime \(p\mid n\), Jacobi reciprocity gives
\[
                         \left(\frac pD\right)
                            =\left(\frac{-D}p\right)=1. \tag{9}
\]
No factorization of \(D\) is needed to use this identity.

Define the experiment on units modulo \(D\): choose independent Haar units \(a\) and \(t\), with \(t\) uniform in the global Jacobi coset \((t/D)=-(n/D)\), and condition on \(u=t/a^2\) in the same coset. The coset is nonempty since \((-1/D)=-1\). In fact \((n/D)=1\), as \(4n\equiv1\pmod D\), so \(u=-1\) is one public admissible choice. Each unit \(a\) again has exactly one compatible \(t\). This argument does not assert that the fibers over a fixed \(t\) have size two at composite \(D\).

For any supplied unit-square ratios \(R_i\), draw a Haar unit \(y\bmod D\), compute the Jacobi values
\[
 \left(\frac{y(1+y)(1+nuR_i y)}D\right),
 \qquad J=\left(\frac yD\right),                         \tag{10}
\]
and fill each observed zero independently. The native substitution \(a=py\), \(t=ua^2\) proves the raw reading equality exactly, and (9) proves that \(J=(a/D)\). All scaled marks \((c_i a/D)\) are also returned exactly as \((c_i/D)J\). The law includes every valuation and common-zero effect that contributes to the specified Jacobi signs, including repeated prime factors of \(D\).

Uniform unit rejection, gcd, Jacobi evaluation and the independent fills have polynomial expected bit cost in \(\log n\) and the written bank size. A simple bound for the rejection cost is \(D/\phi(D)\le1+\omega(D)\le1+\log_2D\): order the distinct primes and use \(p_i\ge i+1\). The sampler never factors either modulus. More generally any \(D\equiv3\bmod4\), coprime to \(n\), with a public unit square root of \(-D\bmod n\) works. Choices \(D=4kn-1\) with prescribed positive \(k\) can avoid designated small primes by including them in \(k\).

This composite-arm law is not interchangeable with a requested small-prime arm. Its local least-prime character was forced to be one. Nor does the prime-field odd-count argument (5) extend automatically to composite arms; there can be many zero sites and no nonzero orientation correlation. For example the registered \(n=25,D=99,u=2\) fixture has zero raw readings at every unit for both tested ratios. Exact sampling in such a neutral frame is still a paid operation, but it does not acquire \(\chi_\ell(p)\) at an arbitrary external prime.

## Registered finite controls

The first exact suite used five native inputs, including repeated prime powers and \(1009\cdot1013\), at five prime arms. Its 207 conditioned laws covered 4,542 physical sites and 72,672 literal fill records. It verified the raw change of variables, single-reading mark independence and the four-reading orientation formula (7). Seven neutral composite-arm fixtures, including \(D=99\), checked the exact raw bank and scaled marks on every unit.

A separately registered supplement used six prime arms and all distinct second square ratios. Across 4,164 laws, 139,224 physical sites and 556,896 fill records, the public coefficient (5) was always odd and nonzero. Its observed magnitudes ranged from 1 to 13, with 2,048 positive and 2,116 negative coefficients. Another 1,560 Walsh checks covered single-ratio repeat counts one through five. Ten small semiprime checks agreed with the quadratic-residuosity interpretation (8).

These are exact finite law checks with known native factors used only for grading. The prime-field information receiver does not implement an unfactored-input source of its missing character. The neutral composite construction (10), in contrast, is an explicit factor-free sampler for the precisely specified changed arm.
