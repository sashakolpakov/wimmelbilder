"""Freeze a frequency using initial windows and evaluate disjoint larger windows."""
import argparse
import json
from pathlib import Path
import numpy as np
from .segments import analyze
from .common import write_json

CONFIRM=((10**11,10**11+20000),(10**13,10**13+20000),(10**14,10**14+20000))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--permutations',type=int,default=999)
    ap.add_argument('--training',default='var/local-research/results/five-hypotheses/segments.json')
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/segments-confirmation.json')
    args=ap.parse_args()
    train=json.loads(Path(args.training).read_text())
    p=np.array([r['per_frequency_p_uncorrected'] for r in train])
    k=int(np.argmin(p.mean(axis=0)))
    selection={'frequency':train[0]['frequencies'][k],'selection_rule':'smallest mean uncorrected shuffle p on four initial intervals',
               'index':k,'training_intervals':[r['interval'] for r in train],
               'fresh_intervals':[list(x) for x in CONFIRM], 'seed_start':1101,
               'permutations':args.permutations}
    # Record the frozen choice before computing any new-interval results.
    write_json(selection,'var/local-research/results/five-hypotheses/segments-confirmation-frozen.json')
    rows=[analyze(a,b,args.permutations,1101+i) for i,(a,b) in enumerate(CONFIRM)]
    result={'frozen':selection,'confirmations':[{'interval':r['interval'],
              'all_shuffle_p_selected':r['per_frequency_p_uncorrected'][k],
              'transition_conditioned_p_selected':r['transition_conditioned_p_uncorrected'][k],
              'global_frequencies_all_shuffle_p':r['global_max_permutation_p']} for r in rows],
            'limitations':'three separate tests; selected-frequency tests are not corrected across intervals; frequency 1/30 is fixed by transition control'}
    write_json(result,args.output)
    print('frozen frequency',selection['frequency'])
    for r in result['confirmations']:print(r)


if __name__=='__main__':main()
