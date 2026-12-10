"""Matched-residue/local-density Morlet comparison in two discrete clocks."""
import argparse
import math
import time
import numpy as np
from scipy.signal import fftconvolve
from .common import window_primes, empirical_p,write_json

INTERVALS=((100000,108192),(1000000,1008192),(10000000,10008192),(100000000,100008192))
HOLDOUT_INTERVALS=((1000000000,1000008192),(10000000000,10000008192),(1000000000000,1000000008192))
SCALES=(32,64,128,256)


def wavelet_energy(x,scale):
    radius=int(4*scale)
    if len(x)<=2*radius+1:raise ValueError('window too short for wavelet scale')
    t=np.arange(-radius,radius+1,dtype=float)
    wave=np.exp(-0.5*(t/scale)**2)*np.exp(6j*t/scale)
    wave-=wave.mean()
    wave/=np.sqrt(np.sum(np.abs(wave)**2))
    conv=fftconvolve(x,wave,mode='same')
    return float(np.mean(np.abs(conv[radius:-radius])**2))


def build(start,stop,block=512,residue_modulus=30):
    x=np.arange(start,stop,dtype=np.int64)
    observed=np.zeros(len(x),dtype=float)
    observed[window_primes(start,stop)-start]=1
    baseline=np.zeros(len(x),dtype=float)
    groups=[]
    for first in range(0,len(x),block):
        last=min(first+block,len(x))
        for r in range(residue_modulus):
            if math.gcd(r,residue_modulus)!=1:continue
            idx=np.flatnonzero(x[first:last]%residue_modulus==r)+first
            if len(idx):
                k=int(observed[idx].sum())
                baseline[idx]=k/len(idx)
                groups.append((idx,k))
    # tau is the discrete sum of dn/log n; bins have width one in tau.
    tau=np.cumsum(1/np.log(x.astype(float)))
    tau_bins=np.floor(tau-tau[0]).astype(np.int64)
    tau_scales=[max(2,round(s/math.log((start+stop)/2))) for s in SCALES]
    return observed,baseline,groups,tau_bins,tau_scales


def energies(signal,baseline,tau_bins,tau_scales):
    residual=signal-baseline
    transformed=np.bincount(tau_bins,weights=residual)
    a=[wavelet_energy(residual,s) for s in SCALES]
    b=[wavelet_energy(transformed,s) for s in tau_scales]
    return np.array([a,b])


def sample_matched(groups,length,rng):
    sim=np.zeros(length,dtype=float)
    for idx,k in groups:
        if k:sim[rng.choice(idx,size=k,replace=False)]=1
    return sim


def analyze(start,stop,permutations=99,seed=202,block=512,residue_modulus=30):
    if start<11 or stop<=start or permutations<2 or block<30 or residue_modulus not in (30,210):raise ValueError('invalid input')
    t=time.perf_counter()
    obs,baseline,groups,tau_bins,tau_scales=build(start,stop,block,residue_modulus)
    original=energies(obs,baseline,tau_bins,tau_scales)
    rng=np.random.default_rng(seed)
    null=np.empty((permutations,2,len(SCALES)))
    for i in range(permutations):
        sim=sample_matched(groups,len(obs),rng)
        null[i]=energies(sim,baseline,tau_bins,tau_scales)
    # Symmetric normalization of the observed and all null replicates makes
    # the max statistic permutation-equivariant under the conditional null.
    means=(null.sum(axis=0)+original)/(permutations+1)
    if np.any(means<=1e-30):raise ValueError('degenerate null energies')
    scores=np.min(original/means,axis=0)
    null_scores=np.min(null/means[None,:,:],axis=1)
    return {'interval':[start,stop],'prime_count':int(obs.sum()),'block_size':block,'residue_modulus':residue_modulus,
            'natural_scales':list(SCALES),'tau_scales':tau_scales,
            'observed_natural_energy':original[0].tolist(),'observed_tau_energy':original[1].tolist(),
            'joint_ratios_to_null':scores.tolist(),
            'joint_per_scale_permutation_p_uncorrected':[empirical_p(float(scores[j]),null_scores[:,j]) for j in range(len(SCALES))],
            'joint_max_permutation_p':empirical_p(float(scores.max()),null_scores.max(axis=1)),
            'permutations':permutations,'seed':seed,'seconds':time.perf_counter()-t,
            'null':'within each block and each unit residue of the selected modulus, preserve exact prime count; sample positions uniformly',
            'normalization':'pooled symmetrically across observed sample and all null replicates',
            'interpretation':'paired band widths use local mean log n; wavelet energies in the two clocks are correlated, not independent evidence'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--permutations',type=int,default=99)
    ap.add_argument('--holdout',action='store_true',help='use larger, disjoint intervals')
    ap.add_argument('--residue-modulus',type=int,choices=(30,210),default=30)
    ap.add_argument('--block-size',type=int,default=512)
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/two-clocks.json')
    args=ap.parse_args()
    selected=HOLDOUT_INTERVALS if args.holdout else INTERVALS
    base_seed=802 if args.holdout else 202
    rows=[analyze(a,b,args.permutations,base_seed+i,args.block_size,args.residue_modulus) for i,(a,b) in enumerate(selected)]
    write_json(rows,args.output)
    for r in rows:print(r['interval'],'primes',r['prime_count'],'joint p',r['joint_max_permutation_p'],'joint ratios',[round(x,3) for x in r['joint_ratios_to_null']])


if __name__=='__main__':main()
