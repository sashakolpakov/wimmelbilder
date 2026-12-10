"""Random walk on addition/doubling graph; matched square vs semiprime controls."""
import argparse
import math
import time
import numpy as np
from .common import prime_table,empirical_p,write_json

TIMES=(4,8,16,32,64)


def affine_word(n,actions):
    if n<3 or n%2==0:raise ValueError('odd N >=3 required')
    a,b=1,0
    inv2=(n+1)//2
    for action in actions:
        if action==0:b=(b+1)%n
        elif action==1:b=(b-1)%n
        elif action==2:a=2*a%n;b=2*b%n
        elif action==3:a=inv2*a%n;b=inv2*b%n
        else:raise ValueError('actions must be 0,1,2,3')
    return a,b


def exact_word_return(n,actions):
    a,b=affine_word(n,actions)
    g=math.gcd(a-1,n)
    return (g if b%g==0 else 0),g


def short_order_probe(n,max_t=64):
    """Probe every possible nonzero net exponent of a length <= max_t word."""
    if n<3 or n%2==0 or max_t<1:raise ValueError('odd N >=3 and positive bound required')
    value=1;found=[]
    for k in range(1,max_t+1):
        value=(2*value)%n
        g=math.gcd(value-1,n)
        if 1<g<n:found.append({'k':k,'factor':g})
    return {'N':n,'max_t':max_t,'gcd_calls':max_t,'modular_doublings':max_t,
            'proper_factors':found}


def walk(n,walkers,seed,steps=64):
    if n<3 or n>1000000000 or n%2==0 or walkers<1 or steps<max(TIMES):
        raise ValueError('odd N in 3..1000000000 and valid caps required')
    rng=np.random.default_rng(seed)
    initial=rng.integers(0,n,size=walkers,dtype=np.int64)
    state=initial.copy(); inverse2=(n+1)//2
    counts=[]
    for t in range(1,steps+1):
        action=rng.integers(0,4,size=walkers,dtype=np.int8)
        plus=action==0; minus=action==1; twice=action==2; half=action==3
        state[plus]=(state[plus]+1)%n
        state[minus]=(state[minus]-1)%n
        state[twice]=(2*state[twice])%n
        state[half]=(inverse2*state[half])%n
        if t in TIMES:counts.append(int(np.count_nonzero(state==initial)))
    return {'counts':counts,'walkers':walkers,'steps':steps}


def affine_word_walk(n,walkers,seed,steps=64):
    """Average exact return probabilities over sampled words, for uniform start."""
    if n<3 or n>1000000000 or n%2==0 or walkers<1 or steps<max(TIMES):
        raise ValueError('odd N in 3..1000000000 and valid caps required')
    rng=np.random.default_rng(seed)
    a=np.ones(walkers,dtype=np.int64); b=np.zeros(walkers,dtype=np.int64)
    inverse2=(n+1)//2
    estimates=[]; errors=[]; proper_factor_hits=[]
    for t in range(1,steps+1):
        action=rng.integers(0,4,size=walkers,dtype=np.int8)
        plus=action==0; minus=action==1; twice=action==2; half=action==3
        b[plus]=(b[plus]+1)%n; b[minus]=(b[minus]-1)%n
        a[twice]=(2*a[twice])%n; b[twice]=(2*b[twice])%n
        a[half]=(inverse2*a[half])%n; b[half]=(inverse2*b[half])%n
        if t in TIMES:
            g=np.gcd(a-1,n)
            values=np.where(b%g==0,g/n,0.0)
            estimates.append(float(values.mean()))
            errors.append(float(values.std(ddof=1)/math.sqrt(walkers)) if walkers>1 else 0.0)
            proper_factor_hits.append(int(np.count_nonzero((g>1)&(g<n))))
    return {'probabilities':estimates,'standard_errors':errors,'proper_gcd_counts':proper_factor_hits,
            'sampled_words':walkers,'steps':steps}


def pairs(seed=404):
    # One square per distinct p; matched product uses nearby q, equal bit length.
    primes=[int(p) for p in np.flatnonzero(prime_table(100)) if p>=17]
    rng=np.random.default_rng(seed); out=[]; used=set()
    for p in primes:
        sq=p*p
        options=[q for q in primes if q!=p and 0.8*p<=q<=1.25*p
                 and (p*q).bit_length()==sq.bit_length() and p*q not in used]
        if not options:continue
        q=int(rng.choice(options)); product=p*q
        used.add(product); out.append((sq,product,p,q))
    order=rng.permutation(len(out))
    return [out[int(i)] for i in order]


def analyze(walkers=20000,seed=404,permutations=4999):
    if permutations<1:raise ValueError('permutations must be positive')
    started=time.perf_counter(); examples=pairs(seed)
    if len(examples)<8:raise ValueError('too few matched cases')
    rows=[]
    for i,(square,product,p,q) in enumerate(examples):
        a=affine_word_walk(square,walkers,seed+1000+2*i)
        b=affine_word_walk(product,walkers,seed+1001+2*i)
        # Subtract exact uniform stationary baseline; no estimated stationary bias.
        fa=np.array(a['probabilities'])-1/square
        fb=np.array(b['probabilities'])-1/product
        rows.append((fa,fb,{'square':square,'semiprime':product,'p_oracle':p,'q_oracle':q,
                            'square_return':a,'semiprime_return':b}))
    split=max(4,int(.7*len(rows)))
    differences=np.array([a-b for a,b,_ in rows])
    train=differences[:split]; hold=differences[split:]
    if len(hold)<2:raise ValueError('holdout too small')
    sd=train.std(axis=0,ddof=1)
    score=np.divide(abs(train.mean(axis=0)),sd,out=np.zeros_like(sd),where=sd>1e-12)
    selected=int(np.argmax(score)); observed=float(hold[:,selected].mean())
    rng=np.random.default_rng(seed+9999)
    signs=rng.choice((-1,1),size=(permutations,len(hold)))
    null=(signs*hold[:,selected]).mean(axis=1)
    bootstrap=rng.integers(0,len(hold),size=(2000,len(hold)))
    ci=np.quantile(hold[bootstrap,selected].mean(axis=1),[0.025,0.975])
    return {'paired_inputs':len(rows),'train_pairs':len(train),'holdout_pairs':len(hold),
            'walkers_per_input':walkers,'steps':64,'times':list(TIMES),
            'selected_time':TIMES[selected], 'holdout_difference_in_stationary_subtracted_return':observed,
            'holdout_p_paired_signflip_two_sided':empirical_p(observed,null,True),
            'holdout_bootstrap_95_interval':ci.tolist(),
            'square_baseline_correct':sum(math.isqrt(r[2]['square'])**2==r[2]['square'] and
                                          math.isqrt(r[2]['semiprime'])**2!=r[2]['semiprime'] for r in rows),
            'cases': [r[2] for r in rows], 'seed':seed,'permutations':permutations,
            'seconds':time.perf_counter()-started,
            'graph':'uniform independent operations +1,-1, multiply by 2, multiply by inverse of 2 modulo odd N; multigraph with multiplicity',
            'sampling':'sample independent move words, average exact conditional return probabilities for uniform initial state; subtract stationary baseline 1/N',
            'word_formula':'word acts as x -> a*x+b modulo N; return probability is gcd(a-1,N)/N if gcd(a-1,N) divides b, otherwise 0',
            'gcd_warning':'a proper gcd(a-1,N) directly reveals a factor and is counted per time',
            'matching':'square p^2 versus p*q with p!=q, q near p and equal bitlength; pairs share p',
            'limitation':'squares only, not all prime powers; perfect-square testing already separates this control exactly',
            'dimension':'return probabilities are measured; a scaling/spectral dimension is not claimed from these finite graphs'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--walkers',type=int,default=20000)
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/diffusion.json')
    args=ap.parse_args()
    r=analyze(args.walkers)
    write_json(r,args.output)
    print('pairs',r['paired_inputs'],'t',r['selected_time'],'holdout p',r['holdout_p_paired_signflip_two_sided'], 'perfect square baseline',r['square_baseline_correct'])


if __name__=='__main__':main()
