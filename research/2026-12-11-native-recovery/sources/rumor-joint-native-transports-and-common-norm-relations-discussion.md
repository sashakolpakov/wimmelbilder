# Joint native transports and common-norm relations

LOCAL symbolic discussion, 10 December 2026. This note gives a paid joint transport operation and distinguishes it from acquiring a new relation in the odd class image. It uses no arithmetic experiment, factorization of the input, maximal-order basis or new class-number value. The joint sampler was developed with ROOT; the fresh reviewer independently checked its exceptional-character correction.

Let N>1 be odd and nonsquare, F=Q(sqrt2), R=Z[sqrt2], K=F(w), w^2=-N(2-sqrt2), and S=R[w]. Squares have an elementary input exit. Write C=Pic(S), let sigma generate Gal(K/Q), and put tau=sigma^2. Explicitly sigma(sqrt2)=-sqrt2 and sigma(w)=(1+sqrt2)w. The original order is stable, tau acts by -1 on C, and

    S^times=R^times={+-epsilon^j:j in Z}, epsilon=1+sqrt2.       (1)

Pinned inputs:

- `/tmp/rumor-native-quartic-prime-transport-and-exact-unit-sector-discussion.md`, 18298 bytes, SHA256 `a3c8fe9bdd6a9199d9cd4d67f14c7e2e60aeeb8dd7335423286c40589d631f65`.
- `/tmp/rumor-cyclic-quartic-class-keys-and-odd-image-birthdays-discussion.md`, 11016 bytes, SHA256 `2e8ccc4ec1468861b266e10db24e6e1bc07426e5d31044a8788904286e1a7825`.
- `/tmp/rumor-transport-principalizers-and-odd-kummer-input-audit.json`, 9116 bytes, SHA256 `5877f00669775bca5d03fa55580720f8f98b494b5230fa63ccc5f67843dc4394`.
- `/tmp/maximal-norm-one-principality-from-an-arbitrary-cm-order-discussion.md`, 15010 bytes, SHA256 `1111d7130148f57947a2879b9ec0acf0177073c92ae8dc029870522bfcbb1bc5`.

The first three were read in full for this composition; the fourth's stated norm-prescribed input and construction were reread for Section 4. All class identities below are in the written original order.

## 1. Independent transports of the same class

Fix an invertible ideal B and suppose B A_i=(alpha_i), where A_i is either a returned prime or the returned two-prime product. The ordinary key gives a common ideal J_0 and explicit scalars gamma_i with A_i=gamma_i J_0. Consequently

    t_i=alpha_i/gamma_i,   (t_i)=B J_0,
    t_i/t_j in S^times subset F,
    (alpha_i/tau(alpha_i))/(gamma_i/tau(gamma_i))
        =t_i/tau(t_i)=t_j/tau(t_j).                            (2)

Thus canonical ideal normalization already makes the anti-principalizer exactly independent of the sampled prime support. It does not require computing a unit exponent. If a literal normalized generator is wanted, put t_i*tau(t_i)=a+b sqrt2, multiply by a power of epsilon to reach 0<=3b<2a, then choose the sign by the first nonzero rational coordinate in the fixed field basis. Every t_i has the same result. This is the exact half-open sector from the transport source, followed by a fixed sign convention. For dense polynomial-bit inputs, its unit exponent and intermediate dense heights are polynomially bounded by those input bits, so exact comparisons and binary powering implement it in polynomial work.

Before normalization the relations on A_i and A_j are useful certificates of their known equality of class, but their class difference is zero. In particular repeated transports of one fixed B do not provide independent Haar noises in a class-map fiber. The primitive-row birthday law for independent incoming class samples cannot be applied to those repeated outputs merely because their prime supports differ. This is a statement about this source law; it does not exclude other operations on the written elements.

## 2. A paid shared-buffer sampler for B and B^e

Supply a positive odd integer e in binary and an integral invertible ideal B. There is a polynomial-expected-bit algorithm that returns a common buffer J, a product of one or two explicit prime ideals away from 2N, and prime ideals Q,R' in one common rational-prime window, with certificates

    B J Q=(alpha),             B^e J R'=(beta).                 (3)

All returned primes avoid 2N and supplied forbidden support. The buffer primes have distinct rational norms, and Q,R' avoid the buffer norms. Q and R' are allowed to have the same rational norm, since that is a separate event under investigation. No numerical exponent e is expanded in the claimed cost.

Here is the actual joint sampling argument. Reduce B and B^e by binary ideal powering with reduction at every step, retaining every scalar correction as a multiplicative circuit. Use the source's common window (X,2X] and fixed norm cap O(N) for every sector input. If a nontrivial exceptional real class character xi exists, its good classes have xi=-1. Because e is odd,

    xi([B^e])=xi([B]).

Choose the one-buffer or two-buffer branch with equal probability. Each buffer prime is proposed by a uniform rational integer in the window, followed by primality, full splitting, and a uniform choice of one of the four degree-one primes. Favorable buffer primes have xi=-1 and occur with probability at least c/log X per raw proposal. One such prime gives xi(J)=-1, and two give xi(J)=+1. One of the two branches therefore makes BOTH inverse target classes in (3) good, regardless of the unknown xi([B]). If there is no nontrivial exceptional character, every class is good and either branch works. The existing fixed quadratic zero gap handles the trivial exceptional character as in the source.

After making the buffer, reduce BJ and the reduced representative of B^eJ separately, and make ONE exact-sector trial on each. If either fails, restart the entire round. Do not hold an adverse buffer and retry forever. Each good sector trial succeeds with probability at least c/(log^2(2N) log X). Removing the at most two buffer rational norms preserves the lower bounds after increasing the same window constant. Hence the worst, two-buffer branch has round success at least

    c / (log^4(2N) (log X)^4).                               (4)

All per-round operations have polynomial expected bit cost. The window has polynomial bit length in the held input, log N and log e. This proves the asserted polynomial expected invoice without identifying xi, computing a class number, or treating half the classes as half the raw primes. For even e, the two input signs can differ, so this particular simultaneous-single-prime guarantee is not claimed.

Conditional on a fixed accepted buffer and both sector successes, Q and R' are independent and uniform within their respective eligible inverse-class prime sets. This follows from the two independent equal-cell trials. The unconditional buffer distribution is biased by the product of those two prime counts, and is not asserted Haar. The rejection procedure does not replace that distribution by a uniform class law.

The dense output promise needs a precise convention. Binary powering supplies B_e=delta B^e with a bounded ideal B_e and a compact correction delta. The sampler returns dense generators for BJQ and B_eJR'; beta is the circuit obtained by dividing the latter generator by delta. Expanding beta for a binary exponent e can require a number of bits proportional to e and is not part of the polynomial(log e) claim. All exact ideal certificates, the residual class key, and the source law use the bounded representatives and the tracked circuits. For e of polynomial numerical size the ordinary dense correction is also affordable, but it is not assumed.

## 3. The residual class is a known power image

Put b=[B] and j=[J]. Every successful output (3), independently of all its probabilities, satisfies

    [Q]=-b-j,   [R']=-e b-j,
    [R' Q^-1]=-(e-1)b,
    B^(e-1) R' Q^-1=(beta/alpha).                            (5)

The last displayed equality is a principal-ideal identity. Thus the common buffer cancels in the residual class, but does not add a new class relation on b. If B is sampled Haar and then held until this uniformly bounded algorithm succeeds, the residual is Haar on (e-1)C. That same image is already acquired by ordinary reduced ideal powering. For an approximate incoming law, its total-variation error is preserved by this completed randomized map; no conditional-Haar assertion about unsuccessful rounds is used.

For e=1 the residual class is always zero. For e=3 mod4, e-1=2f with odd f, giving exactly an existing odd-multiplied anti-image. Other odd e may additionally kill known powers of two. None of these identities bounds the remaining odd image. In particular they do not reduce the established (1+sqrt(R)) birthday invoice merely by using two transported representatives. No lower bound on arbitrary computations with the output certificates is asserted.

## 4. A common rational norm requires an oriented class relation

Suppose the two returned degree-one prime ideals Q,R' have the same rational prime norm ell. Since ell avoids 2N, it splits completely in this cyclic quartic field and

    R'=sigma^k Q for some k in {0,1,2,3}.

Equal rational norms are not equality of ideals. Substituting (5) gives the necessary exact condition

    (e-sigma^k)b+(1-sigma^k)j=0 in C.                         (6)

The buffer term cancels only when j is fixed by sigma^k. Tau-stability suffices for k=2, not generally for k=1 or3. A base-extended buffer has zero class because R is a PID. With a principal buffer, the four possibilities imply respectively

    (e-1)b=0,  (e+1)b=0, or (e^2+1)b=0,                    (7)

where the last alternative covers k=1,3 and uses sigma^2=-1 on C. With a nonprincipal buffer the full equation (6) must be retained.

Conversely, when (6) is already certified and one suitable prime Q in class -b-j has been acquired, putting R'=sigma^k Q makes B^eJR' principal. The ordinary key and its witness then return a principalizer for the reduced ideal. This constructs the second record from the supplied relation; it does not acquire (6). The four conditions can themselves be tested by the available class keys, with reduced powering throughout. Neither that test nor the transport theorem supplies a positive probability that a fresh b,j satisfies one of them.

There is a second, separate source-law issue even on eligible classes. Under the independent-sector law of Section 2, a fixed Q has at most four possible R' with its rational norm. If the second eligible class set has size M_R, the conditional coincidence probability is at most 4/M_R. In the analytically good branch M_R>=c X/(h_S log X). This bound concerns that independent law; a different correlated supplier is not ruled out.

The existing norm-prescribed maximal PIP theorem takes a fully written invertible ideal I and a supplied totally positive w_0, and decides whether ID=xD with x*tau(x)=w_0. The original-order polarized test likewise takes the ideal and polarization as inputs. Neither contract chooses two unknown oriented ideals above an unknown common prime or gives a distribution on such choices. A pair of elements with equal appropriately scaled rational norms need not have integral prime-ideal quotients in the prescribed classes. Imposing those quotient conditions brings back (6).

Thus a useful correlated extension would have to supply a prime ell and the two oriented integral prime quotients in (3), with a certified success rate on the chosen input-class law, or acquire a support-closing relation such as (6) by another priced operation. Merely supplying one solution to a rational or relative norm equation, or parametrizing a positive-dimensional set of such solutions, is not this interface. This is the exact missing joint operation in the tested route, not a general impossibility statement about norm algorithms.

The paid contribution here is the odd-e shared-buffer sampler with its explicit law and bit invoice. The common-norm class relation and a useful frequency for it remain additional inputs. The all-input classical L_N[1/4,O(1)] target is not established by this composition.

## 5. A deliberately chosen buffer gives a paid correlated law

The preceding paragraph concerns a fresh shared-buffer law. If the buffer may instead be designed from B, its class can enforce (6) identically. This supplies an additional concrete coupled operation, without a simultaneous norm-equation solver.

Let k=(e-1)/2. The native ordinary-key operation computes a totally positive q in F with B*tau(B)=qS, using the determinant ideal over the fixed Euclidean ring R. Form the invertible fractional ideals

    H=B*sigma(B),   J_0=B^-1*H^-k,   A=B J_0=H^-k.

Since tau(B)=q B^-1, there is the literal ideal identity

    B^e J_0 = (B/sigma(B))^k = q^k sigma(A).                  (8)

Reduce J_0 by binary powering and lattice reduction, obtaining an integral bounded representative J=gamma J_0 with the correction gamma retained as a multiplicative circuit. Set A'=BJ. The already paid native transport gives

    A' Q_*=(alpha),

where Q_* is one prime or the product of two primes with known distinct rational prime norms. Apply sigma to its explicitly written ideals and principalizer, and put

    R_*=sigma(Q_*),
    beta=(gamma/sigma(gamma))*q^k*sigma(alpha).

Equation (8) then verifies B^e J R_*=(beta). Thus both records have the same rational prime norm, or the same product of two known rational prime norms, component by component. This is a correlated source with polynomial expected cost in the held input, log N and log e. It uses the original-order transport once. Every multiplication and reduction is on bounded written ideals; q and all scalar leaves are explicit, while gamma and beta retain their compact high powers. No dense output polynomial in log e is claimed for beta. The single-prime branch is not guaranteed on every class; the prime-or-pair contract is essential.

In additive class notation the designed buffer is

    j=-b-k(1+sigma)b,
    (e-sigma)b+(1-sigma)j=(e-1-2k)b=0.

So this construction acquires (6) by design, with no new relation on b. Its transported class is k(1+sigma)b, and its residual remains -(e-1)b. On C_odd, the endomorphism 1+sigma is an automorphism: (1-sigma)(1+sigma)=2 and multiplication by 2 is invertible on the finite odd group. Consequently

    |k(1+sigma)C_odd|=|k C_odd|.                              (9)

The literal common-norm output in this designed-buffer construction therefore does not compress the odd image beyond the already chosen multiplier k. It supplies neither an annihilator nor a new Haar fiber noise. It leaves open a different correlated construction that imposes useful conditions on b rather than absorbing them into its buffer. This positive addition changes no earlier bytes and makes no all-input quarter-cost conclusion.
