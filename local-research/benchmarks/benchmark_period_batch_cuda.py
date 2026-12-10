#!/usr/bin/env python3
"""Repeated full-batch CPU/GPU comparison with exact histogram agreement."""
import json
import statistics
import subprocess
from pathlib import Path


BIN=Path(__file__).resolve().parents[2]/'var/local-research/bin/period_batch_cuda'


def run(mode,seed):
    n=10007*10009
    text=subprocess.check_output([str(BIN),mode,str(n),'100','1000000',str(seed)],text=True)
    row=dict(token.split('=',1) for token in text.split())
    for key in ('N','B','samples','seed','factor_hits','collisions','misses','found_factor','verified'):
        row[key]=int(row[key])
    row['seconds']=float(row['seconds'])
    if row['found_factor'] and (not row['verified'] or n%row['found_factor']):
        raise AssertionError('unverified factor')
    return row


def main():
    runs=[]
    for seed in range(5):
        cpu=run('cpu',seed); gpu=run('gpu',seed)
        for k in ('factor_hits','collisions','misses'):
            if cpu[k]!=gpu[k]:raise AssertionError((seed,k,cpu,gpu))
        runs.append({'seed':seed,'cpu':cpu,'gpu':gpu})
    print(json.dumps({'cases':len(runs),'cpu_median_seconds':statistics.median(r['cpu']['seconds'] for r in runs),
                      'gpu_median_seconds':statistics.median(r['gpu']['seconds'] for r in runs),
                      'histograms_match':True,'runs':runs,
                      'note':'forced full batch; GPU factor choice is nondeterministic; single CPU core'},indent=2))


if __name__=='__main__':main()
