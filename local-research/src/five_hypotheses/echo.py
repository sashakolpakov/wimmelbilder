"""Reversible second-order cellular automaton and matched bit-echo controls."""
import argparse
import collections
import time
import numpy as np
from .common import prime_table,empirical_p,write_json

FEATURE_NAMES=('mean_error','time8','time16','time32','time64','power_1_4','power_5_12','power_13_24','power_25_32')


def rule(x,width):
    mask=(1<<width)-1
    left=((x<<1)|(x>>(width-1)))&mask
    right=(x>>1)|((x&1)<<(width-1))
    return (left^(x&right))&mask


def forward(prev,cur,width):return cur,prev^rule(cur,width)
def backward(prev,cur,width):return cur^rule(prev,width),prev


def echo_curve(n,width,max_t=64,bit=None):
    if n<0 or n>=1<<width or width<3 or max_t<1:raise ValueError('invalid input')
    if bit is None:bit=width//2
    if not 0<=bit<width:raise ValueError('invalid bit')
    states=[(0,n)]
    for _ in range(max_t):states.append(forward(*states[-1],width))
    out=[]
    for t in range(1,max_t+1):
        a,b=states[t]; b^=1<<bit
        for _ in range(t):a,b=backward(a,b,width)
        out.append(a.bit_count()+(b^n).bit_count())
    return np.asarray(out,dtype=float)


def features(n,width):
    e=echo_curve(n,width,64)
    power=np.abs(np.fft.rfft((e-e.mean())*np.hanning(64)))**2
    # Fractions normalize the curve energy, not information content.
    denom=float(power[1:].sum())
    fractions=[float(power[a:b+1].sum()/denom) if denom>0 else 0.0 for a,b in ((1,4),(5,12),(13,24),(25,32))]
    return np.array([e.mean(),e[7],e[15],e[31],e[63],*fractions],dtype=float)


def matched_pairs(width=14,max_pairs=250,seed=303):
    if not 6<=width<=20 or max_pairs<4:raise ValueError('width 6..20 and max_pairs >=4')
    lo=1<<(width-1); hi=1<<width; isprime=prime_table(hi-1)
    groups=collections.defaultdict(lambda:[[],[]])
    for n in range(lo,hi):
        if n%2==0 or n%3==0 or n%5==0:continue
        groups[(n.bit_count(),n%30)][0 if isprime[n] else 1].append(n)
    rng=np.random.default_rng(seed); pairs=[]
    for key in sorted(groups):
        a,b=groups[key]; a=rng.permutation(a); b=rng.permutation(b)
        pairs.extend((int(p),int(c)) for p,c in zip(a,b))
    if len(pairs)<4:raise ValueError('not enough matched pairs')
    order=rng.permutation(len(pairs))[:max_pairs]
    return [pairs[int(i)] for i in order]


def analyze(width=14,max_pairs=250,seed=303,permutations=4999):
    start=time.perf_counter(); pairs=matched_pairs(width,max_pairs,seed)
    if permutations<1:raise ValueError('permutations must be positive')
    differences=np.array([features(p,width)-features(c,width) for p,c in pairs])
    split=max(2,int(0.7*len(pairs)))
    train=differences[:split]; hold=differences[split:]
    if len(hold)<2:raise ValueError('holdout too small')
    std=train.std(axis=0,ddof=1)
    scores=np.divide(np.abs(train.mean(axis=0)),std,out=np.zeros_like(std),where=std>1e-12)
    selected=int(np.argmax(scores)); observed=float(hold[:,selected].mean())
    spectral_selected=5+int(np.argmax(scores[5:]))
    spectral_observed=float(hold[:,spectral_selected].mean())
    rng=np.random.default_rng(seed+1)
    signs=rng.choice((-1,1),size=(permutations,len(hold)))
    null=(signs*hold[:,selected]).mean(axis=1)
    spectral_null=(signs*hold[:,spectral_selected]).mean(axis=1)
    bootstrap=rng.integers(0,len(hold),size=(2000,len(hold)))
    ci=np.quantile(hold[bootstrap,selected].mean(axis=1),[0.025,0.975])
    return {'width':width,'pairs_total':len(pairs),'train_pairs':len(train),'holdout_pairs':len(hold),
            'seed':seed,'selected_feature':FEATURE_NAMES[selected],
            'train_effect':float(train[:,selected].mean()),'train_standardized_abs':float(scores[selected]),
            'holdout_effect':observed,'holdout_bootstrap_95_interval':ci.tolist(),
            'holdout_p_paired_signflip_two_sided':empirical_p(observed,null,True),
            'spectral_feature_selected_on_train':FEATURE_NAMES[spectral_selected],
            'spectral_train_effect':float(train[:,spectral_selected].mean()),
            'spectral_holdout_effect':spectral_observed,
            'spectral_holdout_p_paired_signflip_two_sided':empirical_p(spectral_observed,spectral_null,True),
            'two_feature_tests_bonferroni_factor':2,
            'permutations':permutations,'seconds':time.perf_counter()-start,
            'matching':'same bit length, popcount and residue modulo 30; each prime/composite appears in at most one pair',
            'split':'feature selected exclusively on training pairs; test on held-out pairs',
            'control':'paired sign flips; conditional exchangeability assumption, not a primality/factoring algorithm',
            'CA':'second-order reversible binary ring; F(x)=rotate_left(x) XOR (x AND rotate_right(x)); flip middle bit of current register'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--width',type=int,default=14)
    ap.add_argument('--widths',type=int,nargs='+',help='optional multiple bit-width exploration')
    ap.add_argument('--pairs',type=int,default=250)
    ap.add_argument('--permutations',type=int,default=4999)
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/echo.json')
    args=ap.parse_args()
    rows=[analyze(w,args.pairs,303,args.permutations) for w in (args.widths if args.widths else [args.width])]
    write_json(rows if args.widths else rows[0],args.output)
    for r in rows:
        print('width',r['width'],'pairs',r['pairs_total'],'selected',r['selected_feature'],'holdout effect',round(r['holdout_effect'],4),'p',r['holdout_p_paired_signflip_two_sided'],
              'spectral p',r['spectral_holdout_p_paired_signflip_two_sided'])


if __name__=='__main__':main()
