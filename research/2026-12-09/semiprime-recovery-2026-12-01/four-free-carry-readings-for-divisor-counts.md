# Four free-carry readings recover exact divisor counts

This is an exact reduction on the actual integer input. It replaces fixed carry endpoints and rich unary marks by four single-chain contractions with free endpoints, one input parity mark, and one output comparison. The aggregate source at L[1/4,O(1)] cost is still unproved. The result is a narrower theorem to seek, not a factorization bound.

## The four actual readings

Let N>=9 be odd, L=bitlen(N), H=2^L and X=floor(sqrt(N)). For every odd a in a written integer interval I contained in [3,X], consider the full length-(L+1) carry relation for a public word v:

    qa+C-2H D=v,     0<=q<2H,     0<=C,D<a.

For each incoming C there is a unique selector q and terminal D, and

    D_v(C)=[(C-v)(2H)^(-1)]_a.

The bracket is the canonical residue. All inverses here are proof notation at an odd a; the written short-block compiler does not require a factor or enumerated inverse table. Split the public word into any short blocks, share a and successive carries, and retain every local legal-carry test. The composed relation has exactly one internal tape per C. This remains true for even and zero public block words.

Put f(C)=(-1)^C and g_a(D)=1 if 2D<a, and -1 otherwise. The first reads only C's lowest bit; the second is a constant-state comparison of the written a,D registers in synchronized bit order. In particular g_a(D)=f([2D]_a), because reducing 2D across the odd modulus reverses parity exactly once. Define

    Z_a(v)=sum_(0<=C<a) f(C) g_a(D_v(C)),
    Z_I(v)=sum_(odd a in I) Z_a(v).

All four words N,N-1,N+H,N-1+H belong to [0,2H). They have the SAME supplied length L+1, including leading zeros, and use the SAME interval I. Both physical endpoints are free and both marks are explicitly written; there is no inverse-coordinate mark or second trajectory hidden in Z.

## Exact cancellation

For odd a and every canonical x,

    f(x)+f([x-1]_a)=2*1{x=0}.

Also [2D_v(C)]_a=[H^(-1)(C-v)]_a. Replacing v by v+H subtracts one from this residue. Thus

    Z_a(v)+Z_a(v+H)=2 f([v]_a).

Applying the first identity once more at v=N yields

    Z_a(N)+Z_a(N+H)+Z_a(N-1)+Z_a(N-1+H)
                         =4*1{a divides N}.                 (1)

Summing (1) gives the exact divisor count D_I(N) in ANY written odd address interval. Four real approximations each with absolute error strictly less than1/2 give combined count error strictly less than1/2 after division by4. More simply, each Z_I is itself an integer, so the individual readings can be rounded first. These are absolute errors in the unnormalized sum, not relative errors in a large background or errors in separate marginals.

For comparison, ordinary parity autocorrelation C_a(M)=sum_A f(A)f([A-M]_a) satisfies C_a(M-1)+2C_a(M)+C_a(M+1)=4*1{a|M}. It can be written as a forward M-word chain and an equal-length zero-word chain joined at their common free output, with parity on both free inputs. The four-Z version removes that second chain by using the output half-comparison and a public shift by H. Z and C are not generally the same individual correlation.

## Only logarithmically many output bits are needed

Take the fixed odd modulus m=2L+1. Since4 is a unit modulo m, exact Z_I(v) modulo m for the four words gives D_I(N) modulo m. The modulus may be composite; no field or factorization assumption is used.

Scan the O(L) dyadic bands I_e=[2^e,min(2^(e+1)-1,X)], restricted to odd addresses and [3,X]. If N is composite, let p be its least prime divisor. The band containing p has upper endpoint less than2p and therefore less than p^2. Every divisor in this band is a distinct prime: a composite divisor would have two prime factors at least p. Consequently its count satisfies 1<=D_I(N)<=L<m. At least that band has a nonzero residue.

Any band with a nonzero count residue is occupied, even if another band's positive count is a multiple of m. On an occupied parent with nonzero residue, bisect the address interval and read the left residue. If nonzero, keep it; otherwise the right residue equals the known nonzero parent residue by additivity. Continue under the SAME modulus. The singleton reached is an actual divisor and can be checked by division. This uses O(L) aggregate calls for one factor, up to the constant four, including the initial scan. Applying a uniform supplier recursively to cofactors gives complete factorization with polynomially many calls. Even inputs are handled by division by2.

Thus an all-input exp(O(Q_N))-work supplier for just these four free-endpoint readings modulo m, uniformly over the written intervals used above, would achieve the target. It need not supply arbitrary polynomial marks, exact huge integer sums, or endpoint-conditioned tables. No such supplier is established here.

## The genuine fixed-a floor price and the remaining sum

There is a complete elementary supplier for EACH supplied a. Let n_a=(a+1)/2 and Y_d=2H d+v. Since D maps bijectively to C=[2H D+v]_a and sum_C f(C)=1,

    Z_a(v)=2(-1)^v [ n_a
                 -2 sum_(0<=d<n_a) floor(Y_d/a)
                 +4 sum_(0<=d<n_a) floor(Y_d/(2a)) ]-1.      (2)

Indeed f([Y]_a)=(-1)^v(-1)^floor(Y/a), and floor(Y/a) modulo2 equals floor(Y/a)-2floor(Y/(2a)). Two Euclidean affine floor sums evaluate (2) in polynomial bit work in L. Enumeration gives the full interval baseline O((1+|I|)poly(L)), at most O(sqrt(N)poly(L)). The formula supports exact modular outputs as well.

The unresolved operation is summing these TWO variable-denominator floor sums over the actual a interval at quarter cost. A source that aggregates a selector interval with a fixed denominator2^k does not already perform (2). Nor does separate knowledge of either endpoint parity mean: the required reading is their particular joint contraction, with the output half-comparison retained. The short-block compiler prices the written local factors but does not bound the contraction of the full product.
