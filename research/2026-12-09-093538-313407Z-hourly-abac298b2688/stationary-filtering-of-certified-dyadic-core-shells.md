# Stationary filtering of certified dyadic core shells

9 December 2026. Reviewed source. The good-core predicate in the acquired large-dyadic joint law has a paid average rejection cost IF an unrestricted reverse sampler with a uniform per-state work bound is supplied. This note proves that transfer and its exact stationary scope. It does not supply the unrestricted affine-sphere sampler, a pointwise acceptance bound, or mixing. No arithmetic experiment was used.

Use [Certified large dyadic core grids](certified-large-dyadic-core-grids.md), 11959 bytes, SHA256 `952d18e2af188bf0c286e595e8e5f677b59360df862c7445651184bc36ed1294`, including all its finite hypotheses. In its notation

    Gamma_D={z in Z^r:|z|^2=3D^2},
    L_z={U:H(z,U)=0 modD}, j_z=[Z^r:L_z],
    rho=256r^2/sqrt(N)<1,
    B=D^10(2^15r^3)^r/N^(r/2)<=1/2,
    Good={z in Gamma_D:lambda_1(L_z*)>=rho}.

Put L=ceil(log_2(N+1))+1 and C_N=vol B_r(sqrt(N)(1+1/(128r))). Let F_z be the exact number of physical long completions

    (U,x), U in L_z, x in Z^4,
    |U|^2+|H(z,U)/D|^2+|x|^2=N.

Define Z_good=sum_(z in Good)F_z, Z_bad=sum_(z not in Good)F_z, and Z_all=Z_good+Z_bad. These counts and volumes are used only in the proof, not evaluated by the algorithm. The cited source acquires exactly the uniform Good joint law.

## 1. A common upper bound and the acquired lower bound

For every z, the prefix energy is at least |U|^2. Each residual m between1 and N has at most

    r4(m)<=8sigma(m)<=8m(1+ln m)<=8NL

signed ordered four-square completions, and r4(0)=1<=NL. The integer points U in the radius-sqrt(N) ball have disjoint unit cubes contained in the ball of radius sqrt(N)+sqrt(r)/2. Because rho<1 implies sqrt(N)>256r^2, this last radius is at most sqrt(N)(1+1/(128r)). Therefore

    F_z<=9 L N C_N                                    (1)

for EVERY z, without imposing its congruence or geometric certificate.

For z in Good, the exact thick long ticket gives every completion probability16j_z/(24LNC_N) and has total success at least1/(96Lr). Dividing the success lower bound by the common point probability gives

    F_z>=N C_N/(64r j_z).                              (2)

This is an actual integer-count lower bound from an acquired operation, not a real-volume approximation.

The predecessor proves both

    #{bad z}/|Gamma_D| <= B/D^4,
    nu(bad)<=B,
    nu(z)=(1/j_z)/sum_(w in Gamma_D)(1/j_w).

Consequently

    sum_(Good)1/j_z >=(1-B)|Gamma_D|/D^4.

Summing (1)–(2) now yields the fully explicit comparison

    Z_bad/Z_good <=576rL B/(1-B),
    Z_all/Z_good <=1+576rL B/(1-B).                    (3)

No distribution of an unknown discriminant factor enters. For any fixed D<=N^C at growing quarter rank, the predecessor's bound B<=N^(-r/8) eventually applies, so the right side of(3) is1+o(1). The exact finite expression(3) can instead be retained at all certified parameters.

## 2. The actual reverse conditional and average rejection

Write a physical long vector as alpha=(a0,U,x). Let R_all(alpha) be the number of z in Gamma_D satisfying

    H(z,U)=-D a0,

and let R_good(alpha) restrict these z to Good. Only physical alpha of norm N are considered. Since the cited joint law is uniform, its physical marginal is precisely

    pi_good(alpha)=R_good(alpha)/Z_good.                (4)

Supply, conditionally for this section, an exact uniform sampler on the UNRESTRICTED finite reverse set counted by R_all(alpha), whenever R_good(alpha)>0. It is nonempty there, with the current state as a witness. Independently repeat that draw and the acquired exact Good test until the test succeeds. For fixed alpha the eventual law is uniform on the Good reverse fiber. The expected number of trials is exactly R_all(alpha)/R_good(alpha), which need not be uniformly bounded in alpha.

Averaging under(4), however, gives

    E_(pi_good) trials
     =sum_(alpha:R_good>0) R_all(alpha)/Z_good
     <=Z_all/Z_good
     <=1+576rL B/(1-B).                                (5)

This is the stationary filtering gain. It uses the physical marginal of the actual acquired law, not a uniform long-sphere proxy or an independent input distribution.

If the supplied unrestricted sampler has expected work at most T0 at EVERY state in that support, then one attempted draw plus the exact dual-SVP test has expected cost at most T0+T_test, where T_test=(r+1)^(O(r+1)) poly(log N,log D). For a fixed alpha, the renewal identity bounds total expected cost by (T0+T_test)R_all/R_good, even if the cost of one attempt correlates with its success. Hence the stationary mean cost is at most

    (T0+T_test)[1+576rL B/(1-B)].                       (6)

More generally the exact averaged invoice uses the per-state expected cost multiplied by R_all/R_good. An unweighted average cost bound for the unrestricted sampler cannot simply be multiplied by(5); the two quantities may correlate.

## 3. What is and is not acquired

Once an exact unrestricted reverse supplier with the stated cost is given, the filtering construction is an exact Gibbs conditional for the certified joint law. Combined with its acquired initialization and physical-long conditional, a fixed schedule of such conditionals preserves that law. Equations(5)–(6) then price each reverse step at stationarity and any predetermined finite sum of those step costs.

No uniform bound for adversarially selected states or histories follows. An adaptive stopping rule needs its own work accounting. Most importantly, the unrestricted integer affine sphere has not been sampled by this argument. A singular-series value, a real-radius margin, or an approximate theta coefficient alone is not that sampler. This result removes the additional certificate-rejection obstacle only in the explicitly stated stationary setting; all-input factoring remains unproved.

Review receipt: author, ROOT, and primary-supplier independent whole reads passed the 5872-byte predecessor, SHA256 `2371e18a48385ee9735972f8849d6dfe69e0c671c89dffe572c13b26a23247d6`. Final publication changes only status and this receipt.
