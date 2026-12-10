"""Held-out cross-bicoherence versus semiprime factor-ratio labels."""
import argparse
import math
import time
import numpy as np
from .common import prime_table,empirical_p,write_json

BINS=range(1,7)


def datasets(seed=505,train_per_group=20,test_per_group=10):
    rng=np.random.default_rng(seed)
    primes=np.flatnonzero(prime_table(16383)); groups={}
    for bits in range(10,15):
        a=primes[(primes>=1<<(bits-1)) & (primes<1<<bits)];a=a[a>5].copy()
        rng.shuffle(a); cut=int(.7*len(a));groups[bits]=(a[:cut],a[cut:])
    datasets=[]
    for split,count in ((0,train_per_group),(1,test_per_group)):
        out=[]
        used=set()
        for bits in (10,11,12):
            candidates=sorted({(int(p),int(q)) for p in groups[bits][split] for q in groups[24-bits][split]
                               if p<q and (int(p)*int(q)).bit_length()==24})
            if len(candidates)<count:raise ValueError('not enough unique pairs in a factor-size group')
            taken=0
            for i in rng.permutation(len(candidates)):
                p,q=candidates[int(i)]
                if p in used or q in used:continue
                out.append((p,q,bits));used.update((p,q));taken+=1
                if taken==count:break
            if taken<count:raise ValueError('not enough prime-disjoint pairs in a factor-size group')
        rng.shuffle(out); datasets.append(out)
    train,test=datasets
    trainf={v for p,q,_ in train for v in (p,q)}
    testf={v for p,q,_ in test for v in (p,q)}
    assert trainf.isdisjoint(testf)
    return train,test


def transfer_dataset(excluded,seed=506,per_group=10):
    """32-bit inputs, factors disjoint from all existing inputs and each other."""
    rng=np.random.default_rng(seed)
    primes=np.flatnonzero(prime_table((1<<18)-1)); groups={}
    excluded=set(excluded)
    for bits in range(14,19):
        groups[bits]=np.array([int(p) for p in primes if 1<<(bits-1)<=p<1<<bits and int(p) not in excluded])
    used=set();out=[]
    for bits in (14,15,16):
        added=attempts=0
        while added<per_group and attempts<100000:
            attempts+=1
            p=int(rng.choice(groups[bits]));q=int(rng.choice(groups[32-bits]))
            if p>=q or p in used or q in used or (p*q).bit_length()!=32:continue
            used.update((p,q));out.append((p,q,bits));added+=1
        if added<per_group:raise ValueError('could not generate disjoint transfer cases')
    rng.shuffle(out)
    return out


def signal_windows(n,window=64,windows=16,burnin=128,encoding='residue'):
    if n<7 or any(math.gcd(a,n)!=1 for a in (2,3,5)):
        raise ValueError('N must be coprime to 30')
    if window<26 or windows<2 or encoding not in ('residue','unit-circle'):
        raise ValueError('window >=26, windows >=2 and valid encoding required')
    count=burnin+window*windows
    values=np.empty((3,count),dtype=float)
    for i,base in enumerate((2,3,5)):
        x=1
        for t in range(count):
            values[i,t]=x/n; x=x*base%n
    blocks=values[:,burnin:].reshape(3,windows,window)
    if encoding=='unit-circle':blocks=np.exp(2j*np.pi*blocks)
    blocks=(blocks-blocks.mean(axis=2,keepdims=True))*np.hanning(window)
    return (np.fft.rfft(blocks,axis=2) if encoding=='residue'
            else np.fft.fft(blocks,axis=2)[:,:,:window//2+1])


def bicoherence(transforms,random_phases=None):
    t=np.asarray(transforms)
    if random_phases is not None:t=t*np.exp(1j*random_phases)
    values=[]
    for i in BINS:
        for j in BINS:
            a=t[0,:,i]*t[1,:,j];b=t[2,:,i+j]
            den=math.sqrt(float(np.sum(abs(a)**2)*np.sum(abs(b)**2)))
            values.append(float(abs(np.sum(a*np.conj(b)))/den) if den>1e-20 else 0.0)
    return np.array(values)


def correlation(x,y):
    x=np.asarray(x,dtype=float);y=np.asarray(y,dtype=float)
    x=x-x.mean();y=y-y.mean(); den=math.sqrt(float(x@x)*float(y@y))
    return float((x@y)/den) if den>1e-15 else 0.0


def public_baselines(n):
    n=np.asarray(n,dtype=float)
    return np.column_stack((np.log(n),
                            np.cos(2*np.pi*np.remainder(n,30)/30),np.sin(2*np.pi*np.remainder(n,30)/30),
                            np.cos(2*np.pi*np.remainder(n,7)/7),np.sin(2*np.pi*np.remainder(n,7)/7),
                            np.cos(2*np.pi*np.remainder(n,11)/11),np.sin(2*np.pi*np.remainder(n,11)/11)))


def linear_prediction(train_x,train_y,test_x):
    train_x=np.asarray(train_x);train_y=np.asarray(train_y);test_x=np.asarray(test_x)
    centered=train_x-train_x.mean()
    den=float(centered@centered)
    slope=float(centered@(train_y-train_y.mean()))/den if den>1e-15 else 0.0
    return train_y.mean()+slope*(test_x-train_x.mean())


def analyze(seed=505,permutations=4999,encoding='residue'):
    if permutations<1:raise ValueError('permutations must be positive')
    start=time.perf_counter(); train,test=datasets(seed)
    excluded={v for p,q,_ in train+test for v in (p,q)}
    transfer=transfer_dataset(excluded,seed+2)
    rng=np.random.default_rng(seed+1)
    def extract(rows):
        real=[];null=[];labels=[];ns=[]
        for p,q,_ in rows:
            n=p*q; transform=signal_windows(n,encoding=encoding)
            real.append(bicoherence(transform))
            phase=rng.uniform(-np.pi,np.pi,size=transform.shape)
            null.append(bicoherence(transform,phase))
            labels.append(math.log(q/p)); ns.append(n)
        return np.array(real),np.array(null),np.array(labels),np.array(ns)
    x_train,z_train,y_train,n_train=extract(train)
    x_test,z_test,y_test,n_test=extract(test)
    x_transfer,z_transfer,y_transfer,n_transfer=extract(transfer)
    train_r=np.array([correlation(x_train[:,i],y_train) for i in range(x_train.shape[1])])
    selected=int(np.argmax(np.abs(train_r))); hold_r=correlation(x_test[:,selected],y_test)
    baseline_train=public_baselines(n_train);baseline_test=public_baselines(n_test)
    baseline_transfer=public_baselines(n_transfer)
    base_names=('log_N','cos_mod30','sin_mod30','cos_mod7','sin_mod7','cos_mod11','sin_mod11')
    base_r=[correlation(baseline_train[:,i],y_train) for i in range(len(base_names))]
    base_selected=int(np.argmax(np.abs(base_r)))
    baseline_hold=correlation(baseline_test[:,base_selected],y_test)
    predicted=linear_prediction(x_train[:,selected],y_train,x_test[:,selected])
    predicted_public=linear_prediction(baseline_train[:,base_selected],y_train,baseline_test[:,base_selected])
    transfer_predicted=linear_prediction(x_train[:,selected],y_train,x_transfer[:,selected])
    constant=np.full_like(y_test,y_train.mean())
    null=[];base_null=[]
    for _ in range(permutations):
        shuffled=rng.permutation(y_test)
        null.append(correlation(x_test[:,selected],shuffled))
        base_null.append(correlation(baseline_test[:,base_selected],shuffled))
    transfer_r=correlation(x_transfer[:,selected],y_transfer)
    transfer_null=[correlation(x_transfer[:,selected],rng.permutation(y_transfer)) for _ in range(permutations)]
    k1=selected//len(BINS)+1; k2=selected%len(BINS)+1
    return {'train_inputs':len(train),'heldout_inputs':len(test),'bitlength':24,
            'train_per_factor_size_group':20,'holdout_per_factor_size_group':10,
            'all_inputs_have_disjoint_prime_factors':True,'k1':k1,'k2':k2,'k3':k1+k2,
            'train_correlation_selected':float(train_r[selected]),
            'holdout_correlation':hold_r,'holdout_permutation_p_two_sided':empirical_p(hold_r,null,True),
            'holdout_phase_surrogate_same_triplet_correlation':correlation(z_test[:,selected],y_test),
            'holdout_selected_mean_bicoherence':float(x_test[:,selected].mean()),
            'holdout_surrogate_mean_bicoherence':float(z_test[:,selected].mean()),
            'holdout_logN_baseline_correlation':correlation(np.log(n_test),y_test),
            'selected_public_baseline':base_names[base_selected],
            'selected_public_baseline_train_correlation':base_r[base_selected],
            'selected_public_baseline_holdout_correlation':baseline_hold,
            'selected_public_baseline_holdout_p_descriptive':empirical_p(baseline_hold,base_null,True),
            'holdout_mae_selected_bicoherence':float(np.mean(np.abs(predicted-y_test))),
            'holdout_mae_selected_public_baseline':float(np.mean(np.abs(predicted_public-y_test))),
            'holdout_mae_constant_training_mean':float(np.mean(np.abs(constant-y_test))),
            'holdout_mae_constant_training_median':float(np.mean(np.abs(np.median(y_train)-y_test))),
            'transfer_bitlength':32,'transfer_inputs':len(transfer),
            'transfer_correlation':transfer_r,
            'transfer_permutation_p_two_sided':empirical_p(transfer_r,transfer_null,True),
            'transfer_mae_selected_bicoherence':float(np.mean(np.abs(transfer_predicted-y_transfer))),
            'transfer_mae_constant_training_mean':float(np.mean(np.abs(y_train.mean()-y_transfer))),
            'transfer_mae_constant_training_median':float(np.mean(np.abs(np.median(y_train)-y_transfer))),
            'transfer_public_baseline_correlation':correlation(baseline_transfer[:,base_selected],y_transfer),
            'windows':16,'window_size':64,'burnin':128,'frequency_pairs_searched':36,
            'signal_bases':[2,3,5],'signal_encoding':encoding,'permutations':permutations,'seed':seed,
            'seconds':time.perf_counter()-start,
            'control':'independent randomized Fourier phases per channel/window preserve per-window magnitudes; gcd(N,30)=1',
            'split':'36-triplet selection on training inputs only; no prime factor appears in more than one input',
            'limitation':'24-bit semiprimes; one selected feature and one split; labels known only for evaluation; no factor-recovery claim'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--permutations',type=int,default=4999)
    ap.add_argument('--repeats',type=int,default=1,help='fixed seeds 505, 506, ...; runs can overlap')
    ap.add_argument('--encoding',choices=('residue','unit-circle'),default='residue')
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/bispectrum.json')
    args=ap.parse_args()
    if not 1<=args.repeats<=100:ap.error('repeats must be 1..100')
    rows=[analyze(seed=505+i,permutations=args.permutations,encoding=args.encoding) for i in range(args.repeats)]
    write_json(rows[0] if args.repeats==1 else rows,args.output)
    for r in rows:
        print('seed',r['seed'],'train',r['train_inputs'],'test',r['heldout_inputs'],'triplet',(r['k1'],r['k2'],r['k3']),
              'r train',round(r['train_correlation_selected'],3),'r test',round(r['holdout_correlation'],3),'p',r['holdout_permutation_p_two_sided'])


if __name__=='__main__':main()
