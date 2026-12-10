"""Minor circular-segment spectra, with same-gap permutation controls."""
import argparse
import math
import time
import numpy as np
from .common import window_primes, empirical_p,write_json

FREQUENCIES=(1/30,1/210,math.sqrt(2)-1)
INTERVALS=((10000,30000),(100000,120000),(1000000,1020000),(10000000,10020000))
HOLDOUT_INTERVALS=((100000000,100020000),(1000000000,1000020000),(10000000000,10000020000))


def area(gaps,f):
    # Keep rational phase classes exactly identical before floating conversion;
    # otherwise roundoff spuriously breaks the modulo-30 conditioned control.
    raw=np.asarray(gaps,dtype=np.int64)
    if f==1/30:phase=np.remainder(raw,30).astype(float)/30
    elif f==1/210:phase=np.remainder(raw,210).astype(float)/210
    else:phase=np.remainder(f*raw.astype(float),1.0)
    theta=2*np.pi*np.minimum(phase,1-phase)
    return (theta-np.sin(theta))/2  # minor segment of unit circle


def peak_stat(values):
    x=np.asarray(values,dtype=float)
    if len(x)<8:raise ValueError('at least eight gaps required')
    x=(x-x.mean())*np.hanning(len(x))
    power=np.abs(np.fft.rfft(x))**2
    power=power[1:]
    total=float(power.sum())
    if total<=1e-30:return 0.0
    return float(power.max()/total)


def analyze(start,stop,permutations=99,seed=101):
    if permutations<1:raise ValueError('permutations must be positive')
    t=time.perf_counter(); primes=window_primes(start,stop); gaps=np.diff(primes)
    if len(gaps)<8:raise ValueError('too few gaps')
    observed=[peak_stat(area(gaps,f)) for f in FREQUENCIES]
    rng=np.random.default_rng(seed); null=np.empty((permutations,len(FREQUENCIES)))
    # Condition on every original modulo-30 residue transition and preserve
    # the complete multiset of gaps inside each transition class.
    transition=(primes[:-1]%30)*30+(primes[1:]%30)
    transition_groups=[np.flatnonzero(transition==k) for k in np.unique(transition)]
    conditional=np.empty_like(null)
    for i in range(permutations):
        shuffled=rng.permutation(gaps)
        for j,f in enumerate(FREQUENCIES):null[i,j]=peak_stat(area(shuffled,f))
        shuffled_conditional=gaps.copy()
        for idx in transition_groups:shuffled_conditional[idx]=rng.permutation(gaps[idx])
        for j,f in enumerate(FREQUENCIES):conditional[i,j]=peak_stat(area(shuffled_conditional,f))
    return {'interval':[start,stop],'gap_count':len(gaps),'frequencies':list(FREQUENCIES),
            'observed_peak_fractions':observed,
            'per_frequency_p_uncorrected':[empirical_p(observed[j],null[:,j]) for j in range(len(observed))],
            'global_max_peak':max(observed),'global_max_permutation_p':empirical_p(max(observed),null.max(axis=1)),
            'transition_conditioned_p_uncorrected':[empirical_p(observed[j],conditional[:,j]) for j in range(len(observed))],
            'transition_conditioned_global_p':empirical_p(max(observed),conditional.max(axis=1)),
            # 1/30 is mathematically fixed by the conditioned transition path;
            # test the other two frequencies separately, correcting their maximum.
            'transition_conditioned_variable_frequencies_p':empirical_p(max(observed[1:]),conditional[:,1:].max(axis=1)),
            'transition_classes':len(transition_groups),
            'permutations':permutations,'seed':seed,'seconds':time.perf_counter()-t,
            'control':'same complete gap multiset shuffled; second control shuffles within fixed adjacent modulo-30 residue transitions',
            'note':'frequencies and max-peak statistic fixed in advance; exploratory across intervals'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--permutations',type=int,default=99)
    ap.add_argument('--holdout',action='store_true',help='use larger, disjoint intervals')
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/segments.json')
    args=ap.parse_args()
    selected=HOLDOUT_INTERVALS if args.holdout else INTERVALS
    base_seed=701 if args.holdout else 101
    r=[analyze(a,b,args.permutations,base_seed+i) for i,(a,b) in enumerate(selected)]
    write_json(r,args.output)
    for x in r:print(x['interval'],'gaps',x['gap_count'],'global p',x['global_max_permutation_p'], 'single',x['per_frequency_p_uncorrected'])


if __name__=='__main__':main()
