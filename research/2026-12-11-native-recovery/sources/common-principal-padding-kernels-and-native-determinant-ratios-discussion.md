# Common principal-padding kernels and native determinant ratios

LOCAL static continuation of [the radical-Pfaffian reader](/tmp/radical-short-vectors-and-small-corrections-for-a-native-determinant-discussion.md), 16709 bytes, SHA256 4bb2d0762c4409caef3e65c1aa95923d76964284e908b79036d0a4fdae6098a8. Bounded principal padding was deliberately outside that note's independent-line census. This note acquires its entire finite radical kernel and tests two inputs jointly. A common vector of unit norm gives two certificates with the SAME scalar correction; that scalar cancels even when it is too large to factor. No lower bound for obtaining such a common vector is asserted.

## 1. The actual common coordinate space

Hold one original native label, K=Q(theta), O=Z[theta], theta^2=-n, n=cN with c=2 or 34 and N odd prime to 34. The two public original positive selfdual projective lattices are

    Lambda_i = Lambda_i,unknown direct-sum P_i,
    P_i = O e_i1 direct-sum ... direct-sum O e_is.

Their metrics on the displayed principal summands are exactly the identity. The written correspondence e_1j to e_2j identifies their REAL residue coordinates and their norm polynomials. The two unknown parts may contain different independent original private-half rows. No isometry between these unknown parts is supplied or assumed.

Let m_i=k_i+s=2r_i+1 be the full K-ranks, and choose m_i congruent to 1 modulo 4. The already acquired partial-glue source supplies free isotropic native summands U_i of rank r_i, with written lifts u_i1,...,u_ir_i in Lambda_i, and the resulting lattices L_i. The original determinant ideals D_i are good at N, and the native bases, metrics and scalar conventions are those of the radical reader. All choices and subsequent calculations see only public data and public randomness.

For the actual sampler integration, this is the label retained from the original random primitive paired call, followed by matching independent source rows. Its matching-label cost keeps the original averaged renewal invoice. The algebra below is valid for any written pair, but does not claim free polynomial sampling on an arbitrarily prescribed rare label. Partial gluing and all public tests retain their existing polynomial or quarter-budget source costs.

Put R=Z/N. Form the r_i-by-s matrix

    (B_i)_(a,j) = h_i(e_ij,u_ia) mod (N,theta).

Its entries are in R, since the original metric is O-valued. For a real integer vector x=(x_1,...,x_s) and w_i=sum_j x_j e_ij, the rows from original Lambda_i vanish in theta h_i modulo theta. On a gluing generator u_ia/theta the value is h_i(w_i,u_ia). Therefore

    w_i is radical in L_i at N  iff  B_i x=0 mod N.  (1)

The same vector has the same actual norm in both lattices:

    t = h_i(w_i,w_i) = sum_j x_j^2.                 (2)

No unknown ideal coordinates occur in (2).

## 2. A fully priced finite joint test

Compute K_0=ker([B_1;B_2]) inside R^s by integer Smith normal form, retaining all transformation matrices. A proper gcd between a Smith coefficient and N is an immediate verified factor. Otherwise each Smith coefficient is either a unit or zero modulo N; the kernel is then a free R-module with an acquired generator matrix. The following norm test works even if one simply keeps a redundant finite generating set.

For each generator g of K_0 and each pair g,h, test the gcd with N of

    q(g)=sum_j g_j^2,     q(g+h)=sum_j(g_j+h_j)^2.

A proper gcd is a factor. A unit value supplies a written x in K_0 with q(x) a unit. If all tested values are zero modulo N, polarization, with two invertible in R, proves that every bilinear pairing of generators is zero. Hence q vanishes identically on K_0; there is no common vector with norm a unit modulo N. This is an exact finite certificate, not a test of a few randomly selected vectors.

On the unit branch choose integer representatives 0<=x_j<N and lift to w_i in the two actual lattices. Equations (1) and (2) hold, t is a positive integer prime to N, and its bit length is O(log N+log(2s)). Apply the radical-Pfaffian calculation independently, retaining each original determinant volume. It returns public units R_i with

    R_1^2 t = Norm D_1 mod N,
    R_2^2 t = Norm D_2 mod N.                       (3)

The norm bound used for small-integer factoring in the earlier source is unnecessary for this calculation: its native-basis and Pfaffian proof only needs t to be a unit modulo N. In particular t is NOT factored here. Dividing the two certificates gives

    (R_1/R_2)^2 = Norm D_1 / Norm D_2 mod N.         (4)

Thus the algorithm returns a factor, a public square root in (4), or a certificate that the entire current common padding kernel is totally isotropic for q. The additional HNF/SNF, gcd, lifting and Pfaffian work is polynomial in the written ranks, heights and log N. All native prime powers are included.

## 3. Original incidence and a single-input short-vector variant

If D_1 and D_2 have different parity incidences in the original independent canonical private-half rows, (4) is a useful public root for that nonzero parity word. The existing [private-root receiver](/tmp/private-native-square-roots-and-rational-norm-relations-discussion.md) compares it to the retained private product. Conditional on the whole public transcript, the original private signs remain uniform; for an input with at least two distinct prime factors it gives the stated constant probability of a verified split. Equal original incidences provide no such assertion. Two constructions from the same determinant do not create fresh private rows.

Equivalently, in the [native correction compiler](/tmp/pr4-pairing-and-incidence-aware-native-carrier-relations-discussion.md), the two records in (3) have the identical correction t. Their product is the explicitly known rational square t^2, so their prime-parity columns cancel without a prime list for t. Their original-incidence columns must still be different. This is the actual common-correction operation; it is not an assertion that separate carrier calls happen to reuse primes.

For one input there is also a joint search of all short directions supported in its known padding. Compute L_P=L intersection K P, then impose the radical congruences against all of L by HNF/SNF. The result Gamma_P is a positive integral real lattice of rank 2s. LLL in that dimension returns a vector whose squared norm is at most 2^(2s-1) times the minimum squared norm. Thus for bounded s, existence of any padded radical vector of norm at most T yields an acquired one of norm at most a constant times T. More generally s=O(sqrt(log N)) preserves the logarithmic O(sqrt(log N)) bound whenever the minimum has that bound. Its norm can then be factored and used in the single-input radical reader. This searches the actual whole padded subspace, rather than assuming the original high-rank LLL or norm-one routine selects a favorable direction.

For T<n/c^2, helper clearing c w in P shows that any such short vector has zero theta coefficient: the identity metric gives sum_j(x_j^2+n y_j^2)<=c^2 T<n. The remaining search can therefore also be expressed as a real integer congruence lattice. None of these procedures guarantees that the attained norm is small.

## 4. The precise remaining correlation

The finite common-kernel test is complete for real principal coordinates. Theta components of a native-integral padding vector vanish modulo theta and contribute zero to its norm modulo N. Rational coordinates with native-unit denominators can likewise be cleared modulo N. Thus they do not enlarge the set of possible unit-norm residue vectors tested above.

Dimension alone gives no overlap guarantee. There are r_i=(k_i+s-1)/2 available constraints from each input. If each unknown part has positive rank, then

    r_1+r_2 = s+(k_1+k_2-2)/2 >= s.

Increasing the padding therefore does not force a nonzero intersection, much less a vector on which q is a unit. This is a count of available constraints, not an assumed generic rank or a probability estimate.

Nor does prescribing the common vector after the first construction supply the second glue for free. For a fixed native-unit vector in the ORIGINAL second lattice, forcing its maximal partial glue to be orthogonal to that vector is equivalent to supplying the determinant discriminant root proved in Section 5 of the radical reader. In the present notation this is precisely the missing second certificate in (3). The jointly tested kernels, however, come from actual already-acquired glues, and may be examined without any such supplied root.

The next required source statement is quantitative: actual public correlated glues must produce a unit norm in this finite intersection, or an earlier gcd factor, with adequate probability while retaining the original private-row law and paid source cost. Independent uniformity of LLL vectors, local norm-solver outputs, or accepted glues is not assumed. The theorem supplies the finite contractor and its exact success certificate, not that missing rate. No mathematical experiments, executable tests, archive edits or Git operations were used.
