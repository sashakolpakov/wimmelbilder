# Primitive coordinate selectors after small-prime trials

9 December 2026. Publication manuscript. The full-frame odd-coordinate selector gives an exact ORDER-PRIMITIVE coordinate conditional on certified rough inputs. On every odd input the same procedure either returns a verified proper factor, returns an exact EMPTY answer, or supplies that exact normalized conditional. The factor exit is part of this contract; this is not an unconditional sampler on the original input after silently changing it. Expected bit work is polynomial in the input bit lengths and the numerical external prime ell. No arithmetic experiment was used.

Use [Odd coordinate residues in quaternion frame laws](odd-coordinate-residues-in-quaternion-frame-laws.md),16313 bytes,SHA256 `9c67db9c2db78ed1a2df9741a651444bcdadfed84321da32373c05ada5704bd6`, and its full physical law C=(v,w), C*C=N I_2. Here N is positive and odd, ell is a supplied odd prime coprime to N, and O is the Hurwitz order. Write L=bitlen(N), M_ell=|Sp_4(F_ell)|<ell^10 and K=2^32768. All outputs retain the physical integer-coordinate frame. Order primitivity means h(v,O^2)=O and is tested by exact integer normal forms; scalar gcd primitivity is not substituted.

## 1. Uniform content loss for all prime powers

The frozen [odd full-frame source](full-two-row-hurwitz-frames-with-odd-determinant.md),14743 bytes,SHA256 `7050d7dc4e1b082ff5d06b73b9ed16b75a7df366c94b1c63e063a736e384900c`, gives the local full count

    F_e=sum_(j=0)^e sigma_1(p^j)^2 H(p^(e-j)),
    H(1)=1, H(p^e)=p^(3e)(1-p^-2), e>=1.                (1)

The fraction primitive at p is H(p^e)/F_e. This holds under the full PHYSICAL law too: [the physical source](uniform-physical-two-row-quaternion-frames.md),Section5, proves a constant128-frame fiber over every fixed odd maximal-isotropic label for the Gram N I_2. The first-column content is determined by that label. Thus physical restriction does not change its distribution.

For every odd prime p and every e>=1, sigma_1(p^j)<=p^j/(1-p^-1) and H(p^k)<=p^(3k), including k=0. Consequently

    (F_e-H(p^e))/H(p^e)
      <=1/[(1-p^-1)^2(1-p^-2)] sum_(j>=1)p^-j
      <=4/p.                                           (2)

Multiplication by p bounds the expression by (p/(p-1))^3 p^2/(p^2-1)<=243/64<4, maximized at p=3. The nonprimitive probability is no greater than this ratio. Multiplicativity, or just the union bound, therefore gives

    Pr_full[h(v,O^2)!=O]<=4 sum_(p|N)1/p.               (3)

No squarefree promise, evaluation of F_e, or factorization is used by the algorithm. Factorization is used only to establish this bound.

## 2. Rough-input primitive conditionals

Put

    Y=16 L ell^10.                                      (4)

Suppose trial division certifies that N has no prime factor at most Y, and N>=(2K ell^10)^2. There are at most L distinct prime divisors. Equation(3) gives

    Pr_full[nonprimitive]<=4L/Y=1/(4ell^10).             (5)

For any named R satisfying R*R=N I modulo ell, the odd-coordinate theorem gives full probability at least1/(2M_ell). Subtracting(5) yields

    Pr_full[C=R modulo ell AND h(v,O^2)=O]
       >=1/(2M_ell)-1/(4ell^10)>=1/(4M_ell).             (6)

Repeated independent calls to the acquired full physical sampler, rejecting wrong residues and nonprimitive first columns, give the EXACT uniform primitive conditional. The expected number of calls is at most4M_ell. A call's cost may correlate with its output; renewal still gives expected total cost equal to expected single-call cost divided by the success probability. No uniform per-path runtime is asserted.

A written coordinate-prefix condition is handled in the same way. Enumerate its at most ell^16 full residues and test the finite Gram identity. If none pass, return EMPTY. Otherwise one passing residue supplies(6), and retaining the prefix and primitivity gives the actual uniform conditional, without choosing residue classes uniformly.

More generally let W be a written nonnegative rational weight on full residues, with its bit length charged. Find W_max over compatible residues. If it is zero, return EMPTY. The full expected weight is at least W_max/(2M_ell), while all nonprimitive points contribute at most W_max/(4ell^10). Rejection with probability W(C modulo ell)/W_max, together with primitivity, again succeeds with probability at least1/(4M_ell). Its output law is the actual primitive physical law multiplied by W. No relative normalization or latent divisor oracle is supplied.

## 3. The precise all-input contract

The following finite algorithm removes the roughness and size promises without concealing their cost.

First validate the external prime, coprimality, and finite Gram/prefix/weight data. A supplied ell sharing a proper gcd with N already gives a factor; the stated conditional theorem otherwise assumes gcd(ell,N)=1. Handle N=1 directly. Define

    T=max((2K ell^10)^2,Y^2).                            (7)

If N<=T, enumerate all sixteen integer coordinates in the norm-N box, test C*C=N I_2, order primitivity and the requested residue condition, and use exact uniform or rational-weight sampling on the retained points. Return EMPTY exactly when their total weight is zero. This costs O(N^8 poly(input bits)), polynomial in numerical ell and L on this branch because T itself is such a polynomial with an effective absolute constant.

If N>T, test divisibility by all integers2<=d<=Y. Any divisor found is proper, because Y<sqrt(N), and is returned as a verified factor. If none is found, every prime divisor of N exceeds Y. Apply Section2. Its passing finite residues are all genuinely nonempty in the primitive law by(6). Trial division costs O(Y poly(L)) bit work; no assumption about the density of primes is needed.

Thus EVERY input is covered by one of three honest outcomes: a proper factor; an exact empty fiber; or an exact normalized primitive draw. A factor exit is not reported as an empty fiber and is not replaced by a draw at a changed modulus. In a factoring pipeline the factor may of course be recursively processed. When ell=exp(O(Q)), Q=(log N)^(1/4)(loglog N)^(3/4), and the written condition or weight data have exp(O(Q)) bits, all preprocessing and expected sampling costs are exp(O(Q)).

The operation supplies no useful lower bound on the real complement-class match of its two columns. The full-frame Hecke operator has not been relabeled as a primitive-frame operator: the only transfer here is the explicit absolute-mass subtraction(5). An original-input primitive conditional without the permitted factor exit remains a stronger contract outside this proof.

Review receipt: the structured-frame reviewer derived the all-prime-power loss bound and wrote the factor-or-conditional proof. Author, ROOT and the independent primary-supplier reviewer read the complete6827-byte draft, SHA256 `f0a41f7b9fa2839c04c2645536122e4cc9bca1aa4e0614e775591853c556d4cf`. All whole-file reviews passed. Publication changes only the opening status and this receipt. The complete final bytes were read back and all local links checked. Frozen dependencies remain unchanged.
