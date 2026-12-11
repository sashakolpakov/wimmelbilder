# Polynomial tilts of the entire factored Fermat root set

Local static source, December 11, 2026. The input factorization is supplied or obtained through the factored-neighbor reduction. No all-input factor-producing bias is asserted, and no numerical experiment is used.

Let N>1 be an odd nonsquare, x a positive integer, and R=x^2-N nonzero. Put r=|R|. A proper gcd(r,N) already splits N. Work on the remaining case gcd(r,N)=1, and supply the complete prime factorization of r. If r=1, the sole residue class is treated directly. The known root x of N modulo r is part of the input through the definition of R.

## A common lift of all roots

For each prime power q_i exactly dividing r, let E_i be the CRT idempotent that is one modulo q_i and zero at the other components. List the distinct local roots z of N modulo q_i. At an odd prime they are precisely x and -x modulo q_i, so their construction needs no additional prime-field root algorithm. At the power of two there are at most four. They can be obtained from the known odd root x by multiplying it by the roots of one, with the small exponents handled directly.

Let A_i be the list of least nonnegative integers E_i z modulo r. Every entry lies in [0,r). The independent choice of one a_i in each A_i gives each root of N modulo r exactly once under CRT. Write s for the number of components and M=product_i |A_i|. Neither the list of M global roots nor M separate output records is required below.

Choose the multiple

    A = r ceil(ceil(sqrt(N))/r)

and for each choice vector define the actual integer and helper

    U = A + sum_i a_i,             k = (U^2-N)/R.            (1)

Here k is an integer. Since A is the least multiple of r not below the least integer at least sqrt(N), it satisfies sqrt(N)<=A<sqrt(N)+r. Consequently

    sqrt(N) <= U < sqrt(N)+(s+1)r,
    |k| < 2(s+1)sqrt(N)+(s+1)^2 r.                          (2)

The sign of k is the sign of R. This construction deliberately uses one explicit lift for every root; it does not claim that U is the canonical representative modulo r or the nearest lift for its individual class.

When |x-sqrt(N)|<=H and H=exp(O(Q_N)), one has r=O(sqrt(N)H+H^2). Thus (2) is N^(1/2+o(1)), uniformly in the factorization and in all root choices. Every resulting nonzero helper can therefore be completely factored using the contracted-size query facility of the neighbor reduction, for any fixed alpha>1/2 and sufficiently large N. The unit helper has empty factorization. The nonsquare hypothesis excludes k=0. A target-sized adaptive list of such outputs has the charged target-sized number of factorization queries. This does not grant simultaneous factorization of all M helpers when M is larger than that budget.

## Exact whole-root polynomial sums

Supply a rational polynomial F of numerical degree d, in ordinary coefficient representation. There is a deterministic exact algorithm computing

    Z = sum over all root-choice vectors F(k)               (3)

in work polynomial in d, the input bit length, and the written factorization length. The running time has no factor M.

To prove this, expand P(T)=F((T^2-N)/R), a rational polynomial of degree at most 2d. For a partial set of components let B_t be the unnormalized sum of the t-th powers of A plus the chosen entries. Initially B_t=A^t. On adjoining a component A_i, use

    B'_t = sum_{j=0}^t binom(t,j) B_j
                         sum_{a in A_i} a^(t-j),
                       0<=t<=2d.                           (4)

There are at most four choices in each local list, so each update uses polynomially many integer operations in d. All operands have bit length polynomial in the written data and d: the root count has at most O(s) bits, each lift U has O(log N+log r+log(s+1)) bits, and the common denominator of P has polynomial bit length. Combining the final B_t with the coefficients of P proves (3). The same calculation permits signed F; no positivity is used in evaluation.

Conditional sums with an arbitrary supplied prefix of local choices are computed by replacing A with A plus that prefix sum and retaining the unfixed components in (4). Repeating this calculation along at most s prefixes remains polynomial work. One can instead store truncated suffix products, but this is not needed for the bound.

## Exact normalized sampling without a rejection loss

Assume additionally that F(k)>=0 at every root-choice vector. This is a hypothesis on the supplied polynomial and finite set; the algorithm is not claimed to decide that global positivity promise. Formula (3) decides Z=0 exactly. If Z>0, the algorithm samples the root-choice vector with probability F(k)/Z in expected polynomial bit work, even if Z is extremely small compared with a uniform-root rejection envelope.

At a fixed prefix, compute the at most four exact nonnegative child masses by the conditional version of (4). They sum to the parent mass. Choose a child with probability equal to its mass divided by that sum and continue. The telescoping product gives the stated law. A common denominator for P makes all these masses nonnegative integers after one known scaling. Their bit lengths are polynomial in the data and d. Uniform integer sampling by rejection from binary strings gives exact branch choices with expected polynomial random-bit and arithmetic cost. Zero-mass children are simply omitted. Thus no inverse-normalizer factor is hidden in the invoice.

The algorithm outputs the actual integers U,k and their root residue, together with the known local choices. Its complexity is polynomial in numerical degree d, rather than in the bit length of a binary degree. In particular d=exp(O(Q_N)) and target-sized coefficient descriptions preserve the quarter budget. A high-degree arithmetic indicator, such as a test selecting only helpers with a prescribed squarefree kernel, is not supplied by this theorem.

## What the root comparisons require

For a selected helper k=Delta h^2, with the displayed denominator a unit modulo N, the identity in (1) gives

    (U/(h x))^2 = Delta mod N.                              (5)

A nonunit denominator gives a gcd test first. Two independently acquired equations with the same Delta yield a factor when their roots in (5) have different CRT signs. A common global reversal does not suffice. Factoring the two helpers identifies their squarefree parts, but does not guarantee that they agree or that any resulting comparison is mixed.

There is also a useful exact limit on a familiar way to generate more equations. At fixed x,R and Delta, suppose U+h sqrt(Delta R) is multiplied by an integral unit a+b sqrt(Delta R) of norm one. Put U'=aU+Delta R b h and h'=bU+a h. Modulo N, R=x^2. If h,x,h' are units and z=U/(hx), then

    U'/(h'x) = (a z+Delta x b)/(a+x b z) = z,

because z^2=Delta. Such a Pell-unit move preserves the root in (5), unless a failed inverse itself exposes a factor. It therefore does not by itself supply the new mixed sign needed for that comparison.

The complete norm-R continued-fraction catalogue is a different operation. It lists generators of a^2-N b^2=R up to a supplied bit-height bound. This note instead prices exact averages and normalized polynomial tilts over all roots modulo the supplied factored r. Neither operation presently provides an all-input successful root or parity relation at the quarter target.
