"""Freeze a single band on existing training intervals, then inspect fresh intervals."""
import argparse
import json
from pathlib import Path
import numpy as np
from .two_clocks import analyze
from .common import write_json

CONFIRM=((10**11,10**11+8192),(10**13,10**13+8192),(10**14,10**14+8192))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--permutations',type=int,default=999)
    ap.add_argument('--training',default='var/local-research/results/five-hypotheses/two-clocks.json')
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/two-clocks-confirmation.json')
    args=ap.parse_args()
    train=json.loads(Path(args.training).read_text())
    ratios=np.array([r['joint_ratios_to_null'] for r in train])
    k=int(np.argmax(np.mean(np.log(ratios),axis=0)))
    scale=train[0]['natural_scales'][k]
    write_json({'selection_rule':'max mean log joint ratios on four initial intervals','index':k,
                'natural_scale':scale,'confirm_intervals':[list(x) for x in CONFIRM],
                'seed_start':1002,'permutations':args.permutations},
               'var/local-research/results/five-hypotheses/two-clocks-frozen-confirmation.json')
    rows=[analyze(a,b,args.permutations,1002+i) for i,(a,b) in enumerate(CONFIRM)]
    result={'frozen_scale':scale,'selection_rule':'maximum training mean log joint ratio','selection_index':k,
            'training_intervals':[r['interval'] for r in train],
            'fresh_intervals':[r['interval'] for r in rows],
            'confirmations':[{'interval':r['interval'],'selected_ratio':r['joint_ratios_to_null'][k],
                              'one_sided_p':r['joint_per_scale_permutation_p_uncorrected'][k],
                              'per_interval_global_max_p':r['joint_max_permutation_p']} for r in rows],
            'limitations':'three separate tests; no combined independence assumption; training selection exploratory'}
    write_json(result,args.output)
    print('frozen natural scale',scale)
    for r in result['confirmations']:print(r)


if __name__=='__main__':main()
