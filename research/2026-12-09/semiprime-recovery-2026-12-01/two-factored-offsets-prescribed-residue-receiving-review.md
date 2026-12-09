# Receiving review: factored offsets in a prescribed residue class

2026-12-06. **PASS, no correction requested.** Ordinary mathematical review, not formal verification or a new factoring result. The subject was not edited.

Read ENTIRE:

* `/Users/sasha/rumor/semiprime-recovery-2026-12-01/two-factored-offsets-in-a-prescribed-residue-class.md`, 9,667 bytes, SHA-256 `baf55c3e6514431916c390b14c886ad7ff4402bf9f9b028420b465ac3c39c97c`.
* `/Users/sasha/rumor/semiprime-recovery-2026-12-01/high-angular-spatial-refresh-from-factored-offsets.md`, 10,674 bytes, SHA-256 `d311e74ffc7f32ec0b525cc7c08380685e2e0057701d9e27ccbc92c61d2d0c72`.

Contribution disclosure: ROOT communicated a precheck of the inverse measure, envelope and primary inequalities while this review was active. The reviewer independently checked these steps and the rational constant below. This is not independent invention. The source and adaptive private-prime argument belong to their existing author.

The progression count is literal. A prime above L is unique and has valuation one because its square exceeds either offset. Its residue count differs from M/ell by at most one; these events can be added. General uncovered input primes are charged separately. At s=N and unit r there are none, and M=3N^19 exactly. The reciprocal-prime lower minus upper and the prime-count upper give the stated marginal lower. Each term increases with log N, so the N=4 boundary suffices.

The finite boundary was checked with exact rational arithmetic, not a sampled source instance or floating-point optimization. For x>1 set q=(x-1)/(x+1),

    L20(x)=2 sum_(j=0..19) q^(2j+1)/(2j+1),
    U20(x)=L20(x)+2q^41/(41(1-q^2)).

Then L20(x)<log x<=U20(x). Define l2=L20(2), u2=U20(2), l87=L20(8/7), u87=U20(8/7), and

    l4=2l2, u4=2u2, l7=3l2-u87, u7=3u2-l87,
    aL=(21l4+l7)/2, aU=(21u4+u7)/2, bL=19l4,
    E=L20(bL/aU)-1/(2aL^2)-1/(2bL^2)
                         -(62753/50000)/(3bL).

Every quantity here is rational, and E is a valid lower bound for the subject's boundary expression. Exact Fraction comparisons gave E>0.5096 and 2E-1>0.019; floor(10^8 E)=50968389. Thus the claimed finite density follows without a prime-table experiment. This recipe specifies the term count, all interval choices and the geometric remainder bound.

Primary reading was bounded: the web tool could not open the full linked PDF, but returned indexed literal primary text on printed pages 69–70 for Rosser–Schoenfeld (3.6), (3.17), (3.18), including domains x>1 and x>=286. These match the subject. No fresh whole audit of their proof or numerical tables is claimed. Reference: https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf . Kalai's algorithm and deterministic primality testing retain their existing import scope, not a new full-primary-proof audit here.

For the inverse sampler, gcd(m_pm,s)=g_pm proves the cofactor coprimality, so each t congruence has its asserted unique residue. General g_pm factorizations are explicitly supplied inputs; both are one in the main specialization. The unique large primes determine exactly one cofactor pair for each eligible D. The bin law is a subprobability after the cutoff, with nu(c)>=1/(Fc). The CRT population and gcd(c_+,c_-)<=2 give

    B0/(nu(c_+)nu(c_-)) <= F^2(c_+c_-+6Y/s)
                              <=13YF^2/s.

Every eligible output therefore has exactly submass s/(13YF^2). This proves the uniform conditional measure without a free normalizer. At the main specialization, success exceeds 0.019*3/(13F^2). All rational coins, interval draws, primality tests and failed attempts have polynomial expected bit cost; no numerical-length s interval is scanned.

The refresh composition is an averaged-record statement. Every fixed cofactor divisor moment is polynomial under the actual proposal, and the O(log^2 N) acceptance loss keeps that bound polynomial. With g_pm=1, tau(m_pm)<=2tau(c_pm). The entire high-angular note was checked, including the positive expansion, large-J count, finite/tail envelopes and failed-work accounting. Its external PNT and central-sampler dependencies were not newly proved. A uniform polynomial bound for every retained record's divisor count is neither needed nor asserted.

Private-root preservation is exact conditional independence: at fixed released r, all sampler randomness and tests use only r and public data. Revealing the complete output therefore does not change the original law of z given r. This does not supply a second independent root or a useful relation. The adaptive collision bound also checks: each future prescribed class retains the same density floor; a past prime above L is coprime to N, so its two residue counts give the stated bound. A later large prime occurs in an earlier offset only if it equals that offset's unique large prime. The source-specific squareclass conclusion follows; no general acquisition or factoring lower bound is inferred.

Both subject hashes were rechecked unchanged. No sampler/factoring instance, build, Git operation, stopped-task material, or subject edit was used. The sole finite computation was the expressly permitted rational log-series constant certificate.
