# Coverage amendment, before the amended run

The initial registered checker completed all exact-law comparisons but stopped at its final coverage assertion: its fixed-t fixtures contained no modulus with two admissible witnesses. No mass or witness-completeness assertion failed. The initial code and summary remain as `check-initial.py` and `initial-results.json`.

Add only three fixed-t fixtures, each with B=1 and the same M/unit-class list: (t,W,h)=(321,101745,1296), (397,156009,1600), (573,326025,2304). These are obtained from odd m=15,17,21 by W=m(m+2)(m+4)(m+6), t=m²+6m+6 and h=4(m+3)². The two explicitly predicted pairs m(m+6),(m+2)(m+4) and m(m+4),(m+2)(m+6) have product W and half-sums t-2 and t. Each fixture satisfies 1<=h<=W/64. They exercise the 1/C correction, including repeated native factors. The original fixtures and all previous assertions remain unchanged.

Before freezing the final implementation, the parent requested matching the written early guard m<=T=floor(H/M). This removes only proposals that cannot be canonical (canonical m<=H/(4M)); it does not change any accepted law or fixture. The pre-guard code, output and byte-identical replay are retained with `before-early-guard` names. The final checker includes this guard before the gcd test.
