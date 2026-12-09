# Private prime witnesses in independent opposite-mode records

2026-12-06. This finite algebra and probability application concerns only the frozen source `factored-opposite-angular-modes-from-two-spatial-readings.md`, SHA-256 74b6a314043f70ab62baf507112a095450f79138903f1616c6df4fdfdf9744c5. It does not change that source or infer independent modular-root signs.

## 1. Literal source and finite guards

Let N be an odd composite, n=ceil(log_2(2N)), T=ceil(sqrt(N)), T/3<=H<=T, X=3JN. Use exactly one of the source regimes: balanced N=pq with odd primes p<q<2p and J=1; or general odd composite with J=n^2, after trial division through 100J has returned no proper factor. Factors returned during preprocessing are outside this note.

As in the source, asymptotic assertions concern sufficiently large N. For explicit elementary counts assume T>4, T^2<=256N/243, every prime dividing N exceeds 12J+1, and omega(N)<=2J. Both regimes satisfy these finite guards eventually. Balanced p>13 suffices for its prime guard; the general regime has primes exceeding 100J and omega(N)<=n<=2J.

Define the actual eligible prime set

    A={ell prime: T/2<=ell<=9T/16, gcd(ell,N)=1,
                        ||N/ell||>=1/32},       a=|A|>=2.

The completed source proves a asymp T/log T for every sufficiently large input. This fixed-input prime count is inherited, not a fresh primary-proof audit. The present argument does not enumerate A.

An eligible ordered record is (ell_+,ell_-,D), with distinct ell_+,ell_- in A, integer X<=D<2X, gcd(D,N)=1, and

    ell_+ divides D-N,              ell_- divides D+N.             (1)

Write R for this set. The actual source law is proportional to

    v=w_(ell_+,D) w_(ell_-,-D),
    w_(h,k)=A_0(h/H)^2 c_h(N-k)^2 sin^2(pi k/h)/(pi^2 k^2),
    A_0(y)=sqrt(y)(1+y) exp[-pi(y+1/y)].

On (1), each Ramanujan sum is ell-1 and the sine magnitude is |sin(pi N/ell)|. The ratios ell/H belong to [1/2,27/16], (ell-1)/H to [1/4,2], and D/X to [1,2]. The sine magnitude is at least sin(pi/32). Hence absolute constants c,C>0 give

    c H^4/X^4 <= v <= C H^4/X^4.                                 (2)

Let kappa=max_R(v)/min_R(v), so kappa<=C/c. For every subset E of records,

    Pr(E) <= kappa |E|/|R|.                                      (3)

This is a comparison on ordered records, not a uniform-D assumption.

Each ordered prime pair has CRT stride P=ell_+ell_- in [N/4,N/3]. It has between 9J and 12J+1 lifts in [X,2X). The stride is coprime to N, and each prime dividing N removes at most one lift by the guards. Thus

    |R| >= 7J a(a-1).                                            (4)

The source supplies complete factorizations of both positive offsets D-N,D+N<7JN, but does not assert a factorization of D.

## 2. Self and cross-record witness counts

Put M=(D-N)(D+N)=D^2-N^2>0 and B=floor(log(7JN)/log(T/2)). Every positive integer below 7JN has at most B distinct prime divisors from A. At a specified D there are therefore at most B choices for each sign's eligible witness, hence at most B^2 ordered witness pairs. No residual-factor oracle is needed for this counting statement.

The distinguished odd prime ell_+ cannot divide D+N, since it would then divide 2N. Thus v_(ell_+)(M)=v_(ell_+)(D-N), and this valuation is one unless ell_+^2 divides D-N. Repeated factors in the supplied cofactor are retained.

For each fixed ell in A, at most X/ell^2+1 window integers D have ell^2|D-N, with at most B opposite witnesses each. Summing over ell and using ell>=T/2, X=3JN, N<=T^2 and (3)--(4) gives

    Pr(ell_+^2 divides D-N)
       <= kappa B(12J+1)/(7J(a-1)) =: epsilon_self.               (5)

This bounds all valuations at least two, safely including the even ones.

Now fix ANY ell in A before an independent record is drawn. The event ell|M is exactly the union of D=+N and -N modulo ell, since ell is odd and coprime to N. These classes contain at most 2(X/ell+1) window integers, each admitting at most B^2 witness pairs. Therefore

    Pr(ell|M) <= 2 kappa B^2(X/ell+1)/(7J a(a-1))
              <= 2 kappa B^2 T/(a(a-1)) =: epsilon_cross.        (6)

The last step uses X/ell<=6JT and 6JT+1<=7JT. The prime need not be one of the new record's distinguished witnesses. Every occurrence in either offset, including within a cofactor, is counted.

## 3. The FULL offset square kernel of an independent bank

Draw m>=1 independent records from this SAME frozen source at fixed N,H,J. Write L_j^+=D_j-N, L_j^-=D_j+N, M_j=L_j^+ L_j^-, and let ell_j^+,ell_j^- be their respective distinguished witnesses. The minus version of (5) is identical: count D=-N modulo ell^2, with at most B plus witnesses. Each distinguished prime cannot divide its own opposite offset, since it is odd and coprime to N.

On the event that, for every j and both signs,

    (ell_j^sign)^2 does not divide L_j^sign,
    ell_j^sign does not divide M_i for every i!=j,                 (7)

each of the 2m offsets has a prime of valuation one occurring in no OTHER offset. These witnesses are necessarily distinct. Therefore EVERY nonempty product of the 2m individual offsets has an odd prime valuation. In particular the complete binary kernel

    K_offsets={e in F_2^(2m): product_(j,sign)(L_j^sign)^e
                                      is an integer square}

is zero. This conclusion retains all individual offsets, not only whole M_j products.

Conditioning on record j fixes either of its distinguished primes. Independence of record i then permits (6), without any uniformity assumption on witnesses or D. There are 2m self events and 2m(m-1) ordered cross events. Thus

    Pr(K_offsets!={0}) <= min(1, 2m epsilon_self
                                 +2m(m-1) epsilon_cross).        (8)

The kernel K_M of square products of M_j embeds into K_offsets by giving the same exponent to the two offsets of each record. Consequently (8) also bounds Pr(K_M!={0}).

For J=1 or n^2 the explicit guard (T/2)^3>7JN holds eventually, giving B<=2. The inherited a asymp T/log T now yields

    Pr(K_offsets!={0})
              <= O((m log T+m(m-1)log^2 T)/T).                   (9)

The constant is absolute within the literal source's regimes. For Q=n^(1/4)(log n)^(3/4), m<=exp(CQ) and any fixed C,

    Pr(K_offsets!={0}) <= N^(-1/2+o(1)).                         (10)

This is the FULL kernel, covering every subset chosen after observing the bank. It asserts no random squareclass independence and covers neither added calibrated-prime rows nor different acquisition laws.

## 4. The paid finite receiver and its exact sign criterion

Both offsets are factored by the source, so the complete prime-parity matrix of the positive M_j is available. Its binary kernel is exactly K_M. This uses supplied factors; it is also a special case of the completed rational squareclass kernel and of the earlier same-modulus square receiver. There is no new kernel algorithm here.

For e in K_M define positive integers

    Y_e=sqrt(product_j M_j^(e_j)),       X_e=product_j D_j^(e_j).

Every D_j and M_j is a unit modulo N, and M_j=D_j^2 modulo N. Thus epsilon(e)=Y_e/X_e modulo N belongs to mu_2(Z/N). This is an EXACT homomorphism: for two supports S,T and their overlap J, the XOR correction is

    epsilon(S symmetric_difference T)
       =epsilon(S)epsilon(T) product_(j in J)(D_j^2/M_j)
       =epsilon(S)epsilon(T) mod N.

No sign correction is needed, since all these integers are positive. At each full odd prime power dividing N, a root of one is either +1 or -1. A proper gcd from Y_e plus or minus X_e occurs exactly when the local signs are not all the same. Testing an acquired basis of K_M is complete after quotienting mu_2 by the two global signs. A nonzero K_M alone does not imply useful signs. Repeated D pairs map to +1, because their comparison is M/D^2 modulo N.

All outputs have deterministic O(n+log J) bit length. Their factor lists, the merged parity matrix, basis products and square roots therefore require polynomial work in m,n+log J. D need not be factored. Independent acquisition of m records costs m times the source's polynomial expected bit work; all rejected proposals remain charged. Hence m<=exp(O(Q)) and J in the stated regimes give exp(O(Q)) expected acquisition and receiver cost. This prices the list and receiver, not a positive success rate. By (10) even a nonempty square kernel is rare for that bank.

## 5. Scope and provenance

This is a bound on the original accepted 74b record law and independent banks drawn from it, in its two stated input regimes and with the explicit large-input guards above. It is not a claim about a uniform modulus, an alternative largest-prime witness source, selected records from a changed population, or records acquired at different heights. The factorization information is genuine, but does not supply independent signs for square roots of products.

The probability of a useful M-relation is at most that of a nonzero K_M, hence is bounded by (8)--(10). More strongly, the entire list of individual offsets has no nonempty square product on the private-witness event. This does NOT cover adding new calibrated rows (including supplied prime factors as separate marked atoms), arbitrary integer combinations, other functions of the factored offsets, or changes to the acquisition law. It is not a general factoring lower bound. Factors discovered during preprocessing, rejected proposals, acquisition diagnostics or other subsequent routines are outside this probability claim. Existing positive acquisition and conditional-refresh results remain intact.

The finite sign receiver is a direct application of existing rational squareclass and basis-completeness results; the new application here is the actual-law private-prime count. The source's fixed-input eligible-prime abundance and full expected work are inherited from the completed source, not newly proved or executed. Its entire text was read. No broader primary-proof audit is claimed.

Contributions are disclosed: ROOT proposed the distinguished-prime count and the extension from M_j to all 2m offsets; `shared_coefficient_joint_yield` independently derived the exact finite receiver and checked the count; `expected_lattice_transfer` checked the literal source measure, unit-lift constants and weight comparability. The present author integrated and checked the finite statements. Later whole reviews must not be described as independent of all these preliminary contributions.

Exact completed input pins:

* `/Users/sasha/rumor/semiprime-recovery-2026-12-01/factored-opposite-angular-modes-from-two-spatial-readings.md`, 10,137 bytes, SHA-256 `74b6a314043f70ab62baf507112a095450f79138903f1616c6df4fdfdf9744c5`; read ENTIRE for this application.
* `/Users/sasha/rumor/semiprime-recovery-2026-12-01/same-modulus-fourier-square-relation-receiver.md`, 11,875 bytes, SHA-256 `7d6af51583d850de8d75d9578eaebc7cdba825139b5c44be6e7723ce7d0d06dc`; read ENTIRE in the immediately preceding review. The current product receiver's overlap identity is reproved in Section 4, rather than transferring a sign law by analogy.
* `/Users/sasha/rumor/wimmelbilder/notes/quadratic-squareclass-kernel.md`, 13,407 bytes, SHA-256 `6a1e429f7bab3584c645f42a53498317c978d593d75bf910a0c02d0dfe5fe300`; Sections 2 and 5 were read in that preceding review. The present bank already supplies its prime factorizations and needs only ordinary binary elimination.

No source or factoring instance, numerical experiment, build, Git operation, or historical stopped-task input was used. This note is an ordinary proof, not a formal verification or a new factoring algorithm.
