"""Grade every saved normalized section against independent native product counts."""
import csv,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
from runpy import run_path
from time import process_time
here=Path(__file__).resolve().parent
source=run_path(str(here/'elliptic-twenty-normalized.py'))
native=run_path(str(here/'elliptic-hessian-grade.py'))['local']

def products(lanes,r):
    a=[1]
    for xs in lanes:a=[(u*v)%r for u in a for v in xs]
    return Counter(a)

def matching(vals,r):
    a,b=[products(x,r) for x in (vals[:10],vals[10:])]
    return sum(v*b.get(k,0) for k,v in a.items())

def wide_targets(vals,lengths,r):
    left=products([v for i,v in enumerate(vals[:10]) if lengths[i]>2],r)
    right=products([v for i,v in enumerate(vals[10:]) if lengths[10+i]>2],r)
    return len({u*pow(v,-1,r)%r for u in left for v in right})

def zstep(z,r):return pow(6912-z,3,r)*pow(27*z*z,-1,r)%r

def odds(n,r,lens,mode,samples):
    vals=[];roots=[]
    for i,l in enumerate(lens):
        if l==0:vals.append([]);roots.append([]);continue
        if mode in ('raw','normalized'):
            zz=native(n,i,r,1,4)[:l]
            assert all(z for z in zz)
            if mode=='raw':vals.append(zz);roots.append(zz);continue
            x=[1]
            for z in zz[:-1]:x.append(x[-1]*(6912-z)*pow(3*z,-1,r)%r)
            p=[z*pow(zz[0],-1,r)%r for z in zz]
            assert p==[pow(a,3,r) for a in x]
        elif mode=='recurrence':
            u=samples[i]%r;z=6912*pow(3*u+1,-1,r)%r
            x=[1]
            for _ in range(1,l):
                x.append(x[-1]*(6912-z)*pow(3*z,-1,r)%r);z=zstep(z,r)
            p=[pow(a,3,r) for a in x]
        else:
            u=samples[i]%r;x=[pow(u,j,r) for j in range(l)];p=[pow(a,3,r) for a in x]
        vals.append(p);roots.append(x)
    return vals,roots

def clean(w):return {k:v for k,v in w.items() if k!='nonzero_indices'} if w else None

def paired(c):
    a,b=int(c['norm_only']),int(c['raw_only']);k=a+b
    return min(1.,2*sum(math.comb(k,j) for j in range(min(a,b)+1))/2**k) if k else 1.

def main():
    cpu=process_time()
    data=[json.loads(l) for f in sorted(here.glob('elliptic-twenty-normalized-*of*.jsonl')) for l in f.read_text().splitlines()]
    assert len(data)==244
    grouped={g:{(r['id'],int(r['n'])) for r in data if r['cohort']==g} for g in ('holdout','hard','known','matched')}
    assert all(gset==set(source['inputs'](g)[0]) for g,gset in grouped.items())
    old={(g,r['id']):r['scans']['20'] for g in grouped for f in sorted(here.glob(f'elliptic-higher-arity-{g}-[0-9].jsonl')) for l in f.read_text().splitlines() if (r:=json.loads(l))}
    key=json.loads((here/'elliptic-higher-arity-key.json').read_text());H=hashlib.sha256((here/'elliptic-twenty-normalized-protocol.md').read_bytes()).hexdigest()
    tallies=defaultdict(Counter);rows=[];ncheck=oldcheck=localw=0
    for r in data:
        label,group,n=r['id'],r['cohort'],int(r['n']);assert H==r['protocol_sha256']
        prev=old[(group,label)];assert prev['witness']==clean(r['raw']['section']) and prev['lengths']==r['lengths'] and prev['widths']==r['widths'] and prev['guards']==r['true_guards'] and prev['global_common']==r['raw']['whole_values'];oldcheck+=1
        modes={'raw':r['raw'],'normalized':r['normalized'],**r['synthetic']}
        if r['powers_alias_recurrence']:modes['powers']=modes['recurrence']
        out=dict(cohort=group,id=label,n=r['n'],bits=r['bits']);c=Counter(n=1,positions=r['scalar_identity_positions'],source_prep=r['true_prep_cpu'],old_raw_cpu=prev['cpu_s'])
        tags={k:bool(z['section']) for k,z in modes.items()}
        for v,b in tags.items():c[v+'_split']+=b
        c.update(norm_only=tags['normalized'] and not tags['raw'],raw_only=tags['raw'] and not tags['normalized'],
                 norm_vs_rec_win=tags['normalized'] and not tags['recurrence'],norm_vs_rec_loss=tags['recurrence'] and not tags['normalized'],
                 norm_vs_pow_win=tags['normalized'] and not tags['powers'],norm_vs_pow_loss=tags['powers'] and not tags['normalized'],
                 true_guard=any(1<int(e[2])<n for v in r['true_guards'] for e in v),independent_guard=any(1<int(e[2])<n for v in r['independent_draw_guards'] for e in v))
        if group=='holdout':
            p,q=key[label]['primes'];assert p*q==n;inv=pow(p,-1,q)
            samples=[source['sample_scalar'](n,s)[0] for s in range(20)]
        for mode,z in modes.items():
            witness=z['section'];extra=z['extra_root'];prep=(r['true_prep_cpu'] if mode in ('raw','normalized') else z['prep_cpu'])
            c.update({mode+'_cpu':prep+z['search_cpu'],mode+'_other_whole':z['other_whole_tuples'],mode+'_extra_hit':bool(extra),mode+'_extra_cpu':z['extra_cpu']})
            if witness:
                g=int(witness['divisor']);a,b=map(int,witness['values']);assert 1<g<n and int(witness['cofactor'])*g==n and math.gcd(a-b,n)==g
            if extra:
                a,b=map(int,extra['roots']);assert pow(a,3,n)==pow(b,3,n)==int(extra['cube']);assert source['root_probe'](n,a,b)==[(x,y) for x,y in extra['gcds']]
            out[mode+'_divisor']=witness['divisor'] if witness else '';out[mode+'_weight']=witness['nonzero_indices'] if witness else ''
            out[mode+'_extra']=' '.join(g for _,g in extra['gcds']) if extra else ''
            for t in ['mixed_tuples','wide_p','wide_q']:out[mode+'_'+t]=''
            if group!='holdout':continue
            lens=r['lengths'] if mode in ('raw','normalized') else z['lengths']
            vp,rp=odds(n,p,lens,mode,samples);vq,rq=odds(n,q,lens,mode,samples)
            vv=[[a+p*((b-a)*inv%q) for a,b in zip(lp,lq)] for lp,lq in zip(vp,vq)]
            whole=matching(vv,n);mixed=matching(vp,p)+matching(vq,q)-2*whole
            assert whole==z['whole_tuples'] and bool(mixed)==bool(witness),(label,mode,whole,mixed,z)
            ncheck+=1;out[mode+'_mixed_tuples']=mixed
            if mode!='raw' and all(lens):
                assert z['ignored_empty']==1
                for letter,values,prime in [('p',vp,p),('q',vq,q)]:
                    t=wide_targets(values,r['widths'],prime);out[mode+'_wide_'+letter]=t
                    c[mode+'_wide_targets_total']+=t;c[mode+'_wide_less_256']+=(t!=256)
            if witness:
                for x,ids,val in zip(witness['lanes'],witness['indices'],witness['values']):
                    assert math.prod(vv[i][j] for i,j in zip(x,ids))%n==int(val);localw+=1
            if extra:
                for axes,ids,stored in zip((range(10),range(10,20)),extra['indices'],extra['roots']):
                    for rr,rt in [(p,rp),(q,rq)]:assert math.prod(rt[i][j] for i,j in zip(axes,ids))%rr==int(stored)%rr
        sizes=[group]+(['holdout-'+label.split('-')[1]] if group=='holdout' else [])
        for gname in sizes:tallies[gname].update(c)
        rows.append(out);native.cache_clear()
    for c in tallies.values():c['norm_raw_paired_p']=paired(c)
    with (here/'elliptic-twenty-normalized-by-input.tsv').open('w') as f:
        writer=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(rows)
    receipt=dict(raw_matches=oldcheck,native_counts=ncheck,native_operands=localw,panels=tallies,grade_cpu=process_time()-cpu)
    (here/'elliptic-twenty-normalized-grade.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(oldcheck,ncheck,dict(tallies['holdout']))
if __name__=='__main__':main()
