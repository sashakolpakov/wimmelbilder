"""Population grade for a frozen critical reciprocal-sum score on odd semiprimes.

Each lower endpoint is independently 0 or 1/n. Each upper endpoint is
1/2. A slow sign is +1 inside the half-open interval, -1 outside. The
public arm is the largest odd prime <= isqrt(n)//4. The caller supplies
that arm as D; public_hypotheses can also be used before acquiring a row.
"""
from functools import lru_cache
from math import gcd

from flint import arb, ctx, fmpq, fmpz


@lru_cache(maxsize=16)
def public_hypotheses(n, D):
    """Return the public (m,H) pairs, with H the smaller square root."""
    if D < 3 or D % 2 == 0:
        raise ValueError("Expected an odd prime arm")
    if gcd(n,D) != 1:
        return ()
    hypotheses = []
    for m in range(1,32,2):
        rhs = fmpz((m*n) % D)
        if rhs.jacobi(D) != 1:
            continue
        root = int(rhs.sqrtmod(D))
        H = min(root, D-root)
        assert 0 < H < D-H and (H*H-m*n) % D == 0
        hypotheses.append((m,H))
    return tuple(hypotheses)


def _center(k, D):
    return k-D if 2*k > D else k


def score_observation(n, D, S, sign_p, sign_q, hypothesis=None):
    """Score one actual three-field report with public n,D only.

    Pass a public (m,H) to use one chosen harmonic. With hypothesis=None
    average the same prewritten scores on this record.
    """
    if sign_p not in (-1, 1) or sign_q not in (-1, 1):
        raise ValueError("Both interval reports must be signs")
    menu = public_hypotheses(n, D)
    if hypothesis is not None:
        if hypothesis not in menu:
            raise ValueError("The selected pair is outside the written menu")
        menu = (hypothesis,)
    if not menu:
        return arb(fmpq(1, 2))
    total = arb(0)
    for _, H in menu:
        residue = (H*(S+1)) % D
        total += arb(fmpq(2*residue, D)).cos_pi()
    return (1-sign_p*sign_q*total/len(menu))/2


def _sine_quotient(r, h, D):
    # sum_{j=1}^{(r-1)/2} sin((2j-1) pi h/D);
    # a reduced rational argument avoids losing a tiny phase at huge grids.
    j = (h*((r-1)//2)) % D
    top = arb(fmpq(min(j,D-j),D)).sin_pi()**2
    return top / arb(fmpq(h,D)).sin_pi()


def _gain(p,q,D,H):
    u = _center(H*pow(p,-1,D) % D,D)
    v = _center(H*pow(q,-1,D) % D,D)
    # The paired axis Fourier terms each contribute 2i exp(-pi i h r/D).
    # The +1 displacement in the written score leaves the real phase (-1)^e.
    phase, remainder = divmod(2*H-u*p-v*q,D)
    assert remainder == 0
    gain = (_sine_quotient(p,u,D)*_sine_quotient(q,v,D)) * fmpq(2,p*q)
    if phase % 2:
        gain = -gain
    return gain,u,v


def _ball(x):
    # Encloses the quantity even when its magnitude is far below 2^-100.
    return x.str(24, radius=True)


def score_grade(p,q,D):
    """Return JSON-safe population scores against reference 1/2.

    Supply grading factors p,q and their predeclared (odd prime) arm D.
    'aligned' requires the centered integer product u*v=m. The maximum is
    separately identified as a grading statistic; the policy averages its
    public hypotheses uniformly, irrespective of their graded scores.
    """
    if p == q or p % 2 == 0 or q % 2 == 0 or min(p,q)<3:
        raise ValueError("Expected distinct odd prime grading factors")
    n = p*q
    hs = public_hypotheses(n,D)
    with ctx.workprec(max(224,n.bit_length()+96)):
        half = arb(fmpq(1,2))
        gains = []
        rows = []
        for m,H in hs:
            gain,u,v = _gain(p,q,D,H)
            gains.append(gain)
            rows.append(dict(m=m,H=str(H),u=str(u),v=str(v),
                aligned=(u*v==m),gain=_ball(gain),score=_ball(half+gain)))
        mean = sum(gains,arb(0))/len(gains) if gains else arb(0)
        best = gains[0] if gains else arb(0)
        for gain in gains[1:]:
            best = best.max(gain)
        return dict(D=str(D),hypothesis_count=len(hs),
            mean_gain=_ball(mean),mean_score=_ball(half+mean),
            max_gain=_ball(best),max_score=_ball(half+best),
            aligned_pairs=sum(row['aligned'] for row in rows),hypotheses=rows)


def _direct(p,q,D,H):
    """Literal double rank sum after averaging both independent endpoint coins."""
    ip,iq=pow(p,-1,D),pow(q,-1,D)
    mult = [0]*D
    for i in range(p):
        s_p = 0 if i == 0 else (1 if 2*i<p else -1)
        for j in range(q):
            s_q = 0 if j == 0 else (1 if 2*j<q else -1)
            mult[(1-i*ip-j*iq)%D] += s_p*s_q
    raw = sum((a*arb(fmpq((2*H*k)%(2*D),D)).cos_pi()
        for k,a in enumerate(mult)),arb(0))
    return -raw/(2*p*q)


def self_check():
    # The three independent sizes exercise wrap signs, alignment and either
    # orientation of the native role. The grid of extra arms omits divisors.
    tested=aligned=0
    for p,q in [(11,19),(31,53),(59,83)]:
        for D in (3,5,7,11,13,17,19,23):
            if gcd(D,p*q)!=1:
                continue
            with ctx.workprec(192):
                for H in range(1,(D+1)//2):
                    gain,u,v = _gain(p,q,D,H)
                    direct = _direct(p,q,D,H)
                    assert gain.overlaps(direct) and (gain-direct).abs_upper() < arb(2)**-160
                    tested+=1
                    if u*v in range(1,32,2) and (u*v,H) in public_hypotheses(p*q,D):
                        aligned+=1
        # Direct membership counts for lower endpoints also verify sign-zero fill.
        for r in (p,q):
            for i in range(r):
                signs=[2*int((i*p*q>=t*r) and 2*i<r)-1 for t in (0,1)]
                assert sum(signs)==(0 if i==0 else (2 if 2*i<r else -2))
    print(f'{tested} harmonic sums checked, including {aligned} aligned portfolio pairs')


if __name__=='__main__':
    self_check()
