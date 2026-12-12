# Class-separated collision receiver: research evidence

This is the existing research-only receiver experiment, now public-clear for the parent-authorized discussion supplement. It is not a separate factoring theorem or a new manuscript.

Replay with `python3 -B check.py > replay.json` and compare it with `results.json`. The frozen registration preceded the code and first run. A fresh replay matches byte for byte.

For two native classes with the same p-pattern and different q-patterns, every cross gcd is1 orp and its split probability is exactly1/C_p. For T independent points in each list, the number Z of cross-matches has expectation T^2/C_p and variance T^2(C_p-1)/C_p^2. Therefore

    T^2/(T^2+C_p-1) <= Pr(Z>0) <= min(1,T^2/C_p).

The product of all cross-differences is efficiently evaluated by polynomial product and remainder trees, followed by one gcd. The demonstrated constant-success record requirement is numerical order sqrt(p), not L_n[1/4] on balanced inputs. The finite code uses elementary polynomial arithmetic only.

The alternative direct conic-denominator event, when split at p and inert at q, has exact probability2/(p+1). Solving a nontrivial zero of that split/inert binary homogeneous form would already give a factor through its coordinates. This is a cost statement for these concrete attempts, not a lower bound for arbitrary decoders or group algorithms.

Exact controls cover96 class pairs,7,098 cross-pairs,5,271 exhaustive occupancy words and14,112 projective directions on64 pole seeds. All384 fixed pseudorandom batch trials are retained, including313 successes and71 misses; those observed trial counts are not used to estimate the theorem's success probability. Native factors appear only in fixture generation and grading. The batch receiver takes n and numerical lists only. The public inventory is `protocol.md`, `check.py`, `results.json`, this README and `manifest.json`; the local replay is excluded.
