# Hashed rectangle moment filters: an exhaustive-count limitation

This is a symbolic statement about a specified counting certificate, not a lower bound for factoring or for early witness search. It allows arbitrary reoptimization of a univariate polynomial on every leaf. No numerical arithmetic instances are used.

## Model and theorem

Fix an odd positive integer N and a positive integer root box B0. Its relevant reciprocal arc has T odd abscissae a, with x and y=N/x between fixed positive constant multiples of sqrt(N). Let kappa>0 be a fixed lower bound on N/x^2 throughout this balanced x-range. The real completion of an inclusive integer interval [l,u] is [l,u+1).

The allowed integer pairs are the odd pairs in B0 satisfying one fixed binary affine hash

    A bits(x) + B bits(y) = t  over F2.

Positions 1,...,r of y (position 0 is the fixed odd bit) are independent physical bits, and the corresponding b-by-r submatrix of B has row rank b. These are consecutive low positions, not merely r scattered free coordinates. Put G=2^(r+1). For every fixed x and every choice of the higher y bits, every aligned block of G consecutive physical y-values contains an allowed odd y. Thus, for any real interval J inside the root y-completion, its row contains at least |J|/G-2 allowed sites. A negative lower bound means nothing. A virtual y=N/a buffered by G from both root y-boundaries has an allowed anchor y_tilde with |y_tilde-N/a|<=G.

Assume initially that the T virtual points have this G buffer. Starting instead with a balanced arc, one may discard the O(G) abscissae whose ordinates are within G of the root horizontal boundaries. Hence T remains Theta(sqrt(N)) if the original arc has that size and G=o(sqrt(N)). Keeping T explicit accounts for this boundary loss.

Partition the allowed pairs exhaustively among disjoint contiguous axis-box leaves, each a subbox of B0. The boxes need only cover the allowed points; their real completions need not cover the virtual curve. A leaf is either directly counted and contains at most one odd x-value, or uses a real polynomial p_B of degree at most m_B such that

    p_B(0)>=1,
    p_B(xy-N)>=0 at every false allowed pair in B,
    U_B = sum over allowed (x,y) in B of p_B(xy-N).

The normalization p_B(0)>=1 is mandatory even on an actually empty leaf. The polynomial may depend on the full leaf and hash. For a polynomial leaf, stopping must certify its integer count Z_B through a valid closed interval containing exactly one integer and having upper endpoint U_B, or an upper estimate at least U_B. A single final unique-integer bracket using the sum of these U_B and the exact direct-leaf counts also suffices. Mere validity of a loose bracket does not.

Then

    sum over polynomial leaves G(m_B^2+1)
      + number of direct singleton-x leaves  >= c_kappa T.

In particular, if m_B<=m, the number of leaves is

    Omega_kappa( T / [G(m^2+1)] ).

For q_B(0)=1 and degree(q_B)<=d, the upper U_B=sum q_B(xy-N)^2 is the case p_B=q_B^2 and m_B<=2d. It therefore requires Omega(sqrt(N)/[G(d^2+1)]) leaves on a buffered balanced arc of Theta(sqrt(N)) odd abscissae. These conclusions grant exact acquisition of the polynomials and their sums for free; they bound the leaf invoice of the stated certificate itself.

## Proof with anchors and endpoint effects

All summands at allowed pairs are nonnegative, including true pairs. Write

    U_B-Z_B = (p_B(0)-1) Z_B + F_B,
    F_B = sum over false allowed (x,y) in B of p_B(xy-N) >= 0.

The stated unique-integer bracket forces U_B-Z_B<1, hence F_B<1. A final bracket for the summed upper estimates forces the sum of these nonnegative excesses below one, so the same conclusion holds on every polynomial leaf. A different certificate that stops while U_B is still loose is outside this model.

Choose one allowed anchor (a,y_tilde(a)) within G of each of the T virtual points (a,N/a), and assign it to its unique leaf. A direct singleton-x leaf receives at most one anchor. Consider a polynomial leaf receiving an anchor, and write its y-completion as [v,w+1), of height W=w+1-v. On row a set

    P(y)=p_B(ay-N),  I=[v-G,w+1+G],  L=|I|=W+2G.

The anchor puts N/a in I, so M=max_I |P|>=1. Set D=m_B^2+1. The rescaled Markov inequality gives

    max_I |P'| <= 2m_B^2 M/L <= 2D M/L.

This also covers degree zero. From an absolute maximizer there is a one-sided interval of length L/(4D) inside I on which P has a fixed sign and |P|>=M/2>=1/2. Intersecting it with the leaf y-completion removes at most 2G of length. If W>=40GD, the intersection has length at least 8G and therefore contains at least six allowed row sites.

A negative plateau is impossible, since P is nonnegative at every allowed site. On a positive plateau, at most one site has ay=N; the other at least five sites contribute at least 5/2 to F_B. This contradicts F_B<1. Therefore every polynomial leaf receiving an anchor satisfies

    W < 40G(m_B^2+1).

All virtual ordinates assigned to this leaf lie in its G-expanded y-interval, of length W+2G. The map x -> N/x is monotone with derivative magnitude at least kappa on the balanced arc. Consequently their abscissae lie in an interval of length at most (W+2G)/kappa, which contains at most (W+2G)/(2kappa)+1 odd integers. Thus a polynomial leaf receives O_kappa(G(m_B^2+1)) anchors. Charging all T anchors gives the theorem, including its variable-degree form.

No genuine factor point was required: P(N/a)>=1 holds at a real virtual point. Isolation of the actual zero set does not remove this certificate limitation if the allowed row net survives.

For the net estimate, each complete aligned G-block inside J supplies a different allowed point; at least |J|/G-2 complete blocks are contained in J. The block containing a buffered virtual ordinate lies inside the root range and supplies its anchor. This accounts for odd parity, arbitrary interval endpoints, and a partition covering only the hashed integer domain. The derivative estimate is Markov's inequality on [-1,1] followed by affine rescaling; see Lawrence A. Harris, [Markov's Inequality for Polynomials on Normed Linear Spaces](https://www.ms.uky.edu/~larry/paper.dir/markov.baks/markov.pdf), Theorem 1, p. 1, in particular T_m'(1)=m^2.

## Explicit full-moment work corollary

Suppose, additionally, the implementation explicitly acquires the complete moment list of residual powers 0,...,m_B for each polynomial leaf, costing at least m_B+1 operations or outputs, and charges at least one for each direct leaf. Let s be the number of direct leaves and Wtot the total such work. Then

    Wtot^2 >= [sum_poly (m_B+1)+s]^2
             >= sum_poly (m_B^2+1)+s >= c_kappa T/G,

where the last inequality uses G>=1 and the theorem. Hence

    Wtot = Omega_kappa( sqrt(T/G) ).

For T=Theta(sqrt(N)) and G=exp(O(Q)) with Q=o(log N), this is N^(1/4-o(1)), a numerical power. With all degrees bounded by exp(O(Q)), the leaf bound itself is N^(1/2-o(1)). The work corollary is only for an implementation that actually acquires those full lists. Sparse high-degree polynomials, compact polynomial circuits, or another way to obtain a sum are not charged degree+1 by this argument.

## Random hashes and conditional isolation

If b hash rows are independent and uniform on the physical bits, their b-by-u submatrix on u available consecutive low free y bits is uniform. A union bound over nonzero left-kernel vectors gives

    Pr(rank<b) <= (2^b-1)2^(-u) < 2^(b-u).

If an event E, possibly isolation and correlated with the hash, has probability at least exp(-A Q), then

    Pr(rank<b | E) <= exp(A Q) 2^(b-u).

For u=b+ceil(C Q), with C log(2)>A, this is at most exp(-(C log(2)-A)Q). No independence from E is assumed. Equivalently Pr(E and full rank)>=Pr(E)-2^(b-u). The u consecutive physical low bits must actually be available; parity fixes position zero, leaving positions 1,...,u. On full rank the deterministic theorem applies with G=2^(u+1), with its endpoint loss charged. This is a statement about the certificate on those draws, not a cost or success theorem for acquiring E or for other randomized search strategies.

## Limits of the statement

The same fixed hash is retained throughout. Contiguous interval clipping is safe. Extra low-bit pins can destroy surjectivity; extra high-bit pins can remove whole aligned blocks despite unchanged low-column rank. Any additional filter needs a new net proof on the actual retained sites or a charged split into contiguous components. A rank statement on an earlier chart does not suffice. A Y-invisible hash, arbitrary bit-affine cells, scattered low coordinates, or an existing chart coupling the allegedly free physical bits does not automatically meet the premise.

The conclusion is about exact exhaustive counting stopped through these polynomial upper sums. It does not apply to early verified-factor stopping, another exact-count certificate that bypasses a loose U_B, signed cancellation between leaves, normalized moment sums, or a general factoring algorithm. Polynomial acquisition, moment evaluation, leaf construction, and unsuccessful attempts are additional work; none is supplied by this lower bound.
