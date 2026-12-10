"""Deterministic short-order factor probe on disjoint test datasets."""
import argparse
import time
from .bispectrum import datasets,transfer_dataset
from .diffusion import short_order_probe
from .common import write_json


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--seed',type=int,default=505)
    ap.add_argument('--max-t',type=int,default=64)
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/short-order-audit.json')
    args=ap.parse_args()
    started=time.perf_counter(); train,test=datasets(args.seed)
    excluded={v for p,q,_ in train+test for v in (p,q)}
    transfer=transfer_dataset(excluded,args.seed+2)
    groups=[]
    for bits,rows in ((24,test),(32,transfer)):
        outputs=[]
        for p,q,_ in rows:
            r=short_order_probe(p*q,args.max_t)
            if any(not (1<x['factor']<p*q and (p*q)%x['factor']==0) for x in r['proper_factors']):
                raise AssertionError('unverified factor')
            outputs.append(r)
        groups.append({'bits':bits,'inputs':len(rows),'factored':sum(bool(x['proper_factors']) for x in outputs),
                       'total_gcd_calls':sum(x['gcd_calls'] for x in outputs),'per_input':outputs})
    result={'max_t':args.max_t,'seed':args.seed,'groups':groups,'seconds':time.perf_counter()-started,
            'note':'every proper gcd(a-1,N) from a graph word of length <=T equals a gcd from k<=T; other return information is not ruled out'}
    write_json(result,args.output)
    for g in groups:print(g['bits'],'inputs',g['inputs'],'factored',g['factored'],'gcds',g['total_gcd_calls'])


if __name__=='__main__':main()
