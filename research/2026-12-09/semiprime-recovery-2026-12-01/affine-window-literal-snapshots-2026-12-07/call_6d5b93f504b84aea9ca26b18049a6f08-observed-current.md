# Factor recovery from an affine projection outside a bit window

An acquired affine operand image need not be small in all its bits. One contiguous unknown window can instead be handled by the univariate small-root method. This note prices that receiver, including a uniform lattice calculation, and gives a selected-original-product rank criterion. It establishes no all-input theorem acquiring a useful affine chart. No arithmetic target, fixture, or simulation is run.

## 1. A supplied chart and the measured parameter

Let N>1 be odd, L its binary bit length, and 2<=alpha<=L. Supply a written affine chart of size S in original coordinates, with the physical bits x_0,...,x_(alpha-1) of one operand as affine readouts. Require that the chart contains a proper divisor of N of EXACT length alpha. The chart may also contain invalid operand values or wire assignments. Its acquisition and reading are charged separately from the receiver.

Put

    h=alpha-1,    w_alpha=floor(h^2/L).                         (1)

For a contiguous window J={a,...,a+w_alpha-1} inside the alpha physical bits, let e_J be the rank of the linear parts of the operand readouts outside J. Thus the outside affine image has exactly 2^e_J distinct words. An empty window is allowed when w_alpha=0. Gaussian elimination acquires an image basis and computes e_J in poly(S,L) work.

THEOREM. For any such J a verified proper divisor is recoverable in

    2^e_J poly(S,L)                                          (2)

bit work. The bound includes every unsuccessful outside word. Computing the ranks for all alpha-w_alpha+1 windows and choosing a minimum-rank one has polynomial written cost. The claim concerns the optimum among these contiguous windows, not arbitrary subsets of unknown bits.

## 2. The small-root receiver and a uniform proof

Enumerate the distinct outside words by their affine image basis. For each, form the alpha-bit integer r with those outside bits and zeros throughout J. Every completion is exactly

    d=r+2^a t,    0<=t<2^w_alpha.                              (3)

There are no addition carries between these disjoint bit positions. Since N is odd, 2^a is a unit modulo N. If (3) is the promised alpha-bit divisor p, then the monic polynomial

    f(T)=T+r(2^a)^(-1) mod N

has t as a root modulo p. With beta=h/L, one has p>=2^h>=N^beta and

    beta^2 log_2 N >= h^2/L-1,
    2^w_alpha <= 2 N^(beta^2).                               (4)

The unknown-divisor version of the small-root theorem permits the constant factor 2 in (4). It does not require p to be prime. See [May, Theorem 7, printed p. 37](https://digital.ub.uni-paderborn.de/hsmig/download/pdf/3235#page=38), including its interval-cover proof from Theorem 6; also [Cohn--Heninger, Theorem 1.1 and Section 3](https://arxiv.org/pdf/1008.1284#page=2). The following direct parameter choice makes polynomial bit work uniform as alpha varies, without an implicit fixed-beta assumption.

If w_alpha<3, enumerate its at most four completions. Otherwise, branch over z in {0,...,7} and write t=z+8u. Put X=2^(w_alpha-3), so 0<=u<X. After division by the unit 2^(a+3), the polynomial is a monic linear F(U)=U+c modulo N, with c represented in [0,N). Choose

    D=4L,    m=4h,                                           (5)

and use the coefficient vectors, after U is replaced by XU, of

    N^(m-i) F(U)^i               (0<=i<m),
    U^j F(U)^m                  (0<=j<D-m).                  (6)

Here h<=L-1, so D-m>=4. Their degrees are respectively 0,...,D-1, and the integer lattice has determinant

    det Lambda = N^(m(m+1)/2) X^(D(D-1)/2).                   (7)

Every unscaled polynomial in (6) evaluates to a multiple of p^m at each target u. LLL supplies a nonzero integer combination g whose scaled coefficient vector has Euclidean norm at most 2^((D-1)/4)(det Lambda)^(1/D). This is the standard reduced-basis bound; [Lenstra--Lenstra--Lovasz, Proposition 1.6 and equation (1.9)](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=3). By Cauchy--Schwarz, at any target u the logarithm to base two of the resulting upper bound on |g(u)|/p^m is at most

    (1/2)log_2 D + (D-1)/4
      + L m(m+1)/(2D) + (D-1)(w_alpha-3)/2 - hm
    <= (1/2)log_2(4L)-5L+5/4+h/2-h^2/(2L)
    <= (1/2)log_2(4L)-(39/8)L+5/4 < 0.                        (8)

The first line uses log_2 N<=L and p>=2^h; the second uses w_alpha<=h^2/L; the third uses h(L-h)/(2L)<=L/8. The final inequality holds for L>=2. Since p^m divides g(u), (8) forces g(u)=0 as an integer.

The lattice dimension is O(L), and its entries have O(L^2) bits: F has an O(L)-bit constant, all powers have degree O(L), and the scaling exponent is O(L^2). LLL, its output polynomial, and rational polynomial factorization therefore have polynomial bit cost. Divide out the content by a gcd; integer factorization of that content is unnecessary. List the integer roots of the nonzero g, retain 0<=u<X, and reconstruct d via (3). If g is constant, this branch has no target. There are at most D-1 integer roots to test. The usual rational factorization algorithm is given in [Lenstra--Lenstra--Lovasz, Section 3](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=18).

For every candidate test 1<d<N and d divides N. A truthful outside pattern produces its target p in one of the eight branches, proving (2). Other returned roots and all failed outside patterns have the same polynomial per-pattern cap. A divisor accepted by this final check is valid even if it has no extension in the original chart. Original-chart membership is optional for finding a factor; it would be needed for an exact count or a claim about that chart's own solutions.

## 3. Exact lengths, discovery, and existing precedents

The lower bound p>=2^(alpha-1) requires an exact operand length, not merely an alpha-bit storage allocation. If lengths are not already fixed, intersect the original affine chart with the literal leading-zero and leading-one conditions for each possible length. These are affine conditions. Empty slices are rejected by Gaussian elimination, and all readout matrices and ranks are recomputed on each remaining slice. There are O(L) slices for one operand and O(L^2) ordered pairs of lengths for two operands. All these slices and their failed searches are charged; a public cap on e_J may reject them before image enumeration. An actual proper factor-containing slice survives whenever the original chart contains such a pair. Even N is handled directly before invoking this odd-input receiver.

The nearest saved receiver is [the short-interval lattice construction](/Users/sasha/rumor/semiprime-recovery-2026-12-01/factor-recovery-from-one-unmodulated-window-mass.md:27). [Partial quadratic folds](/Users/sasha/rumor/semiprime-recovery-2026-12-01/partial-quadratic-folds-and-small-root-recovery.md) also uses unit scaling on arithmetic progressions, for a different full-modulus quadratic observable. The present parameter is the Gaussian rank of the outside physical operand projection, which may be much smaller than the full operand-image dimension.

## 4. A selected-original-product rank corollary

Suppose both original operands have exact lengths alpha and beta on the supplied affine chart. Choose a window J_x of length w_alpha and a window J_y of length w_beta by (1). Let U_out,V_out be the spans of the linear parts of their respective OUTSIDE physical-bit readouts, with dimensions e_x,e_y and intersection dimension c.

Keep the ORIGINAL rectangular partial-product errors p_ij+x_i y_j as equations during inference, with every p_ij still an affine readout of the original-wire chart. For the criterion in this section measure only the selected subfamily whose i lies outside J_x AND whose j lies outside J_y. Its quadratic coefficient span modulo affine polynomials has rank

    r_out = e_x e_y - c(c+1)/2.                               (9)

This is exactly the [original-product exterior-span lemma](/Users/sasha/rumor/semiprime-recovery-2026-12-01/factor-search-from-affine-operand-projections.md:21) applied to the selected rectangular sets. Explicitly, after C=U_out intersect V_out, choose complements A,B. The independent pieces C wedge C, C wedge A, C wedge B, A wedge B have dimensions c(c-1)/2, c(e_x-c), c(e_y-c), (e_x-c)(e_y-c), whose sum is (9). The affine p_ij and bit offsets contribute no quadratic part.

Consequently, for e=min(e_x,e_y),

    r_out>=e(e-1)/2,
    e<=floor((1+sqrt(1+8r_out))/2)<=sqrt(2r_out)+1.             (10)

Choose the operand with the smaller outside rank and apply (2). A proper pair on the chart gives a factor in 2^O(1+sqrt(r_out)) poly(S,L) work. The full original-product rank can remain large; only this selected subfamily is measured. The selected rank and every window pair are found by Gaussian elimination in polynomial written work. Directly minimizing e over the windows and operands is at least as informative as (10).

Measuring a subset here is NOT permission to replace the original multiplication system by those selected equations during inference. All original equations and required pins remain available, and every inferred chart must retain the genuine assignments claimed for it. Any other measured span must contain every selected original quadratic part to imply an r_out bound. Nonlinear elimination p_ij=x_i y_j violates the affine-readout premise and does not supply this criterion.

## 5. The remaining acquisition question

With Q_N=(log N)^(1/4)(log log N)^(3/4), a paid chart and length slice with some e_J=O(Q_N) suffices for exp(O(Q_N)) recovery; r_out=O(Q_N^2) is a sufficient two-window certificate. For balanced factors the permitted window has roughly L/4 bits, so the required affine information is genuinely weaker than a small full operand image. With no acquired information, however, the outside image can still have Theta(L) dimension.

The cost of chart construction, reading S, inference, every attempted length/window choice, all failed caps and outside patterns, and final verification is part of a complete algorithm. A randomized supplier needs a proved joint per-input cost/success bound, with recursive factorization requirements on every composite cofactor. The receiver does not prove the availability or probability of a useful chart, and does not establish all-input classical L_N[1/4,O(1)] factorization.
