"""Search the ordinary and twisted quotient point streams at two public scalar starts."""
import argparse
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time
import json

HERE = Path(__file__).resolve().parent
prescribed = run_path(str(HERE / 'bielliptic-prescribed-row.py'))
moving = run_path(str(HERE / 'bielliptic-moving-multipliers.py'))
compare = moving['theta']['compare']


def keep(n, coeff, raw):
    """Record any nonregular ordinate as its own arithmetic guard."""
    vals, offsets, guards = [], [], []
    for i, x in enumerate(raw, 1):
        g = gcd(prescribed['curve_f'](x, coeff, n), n)
        if g != 1:
            guards.append([i, str(g)])
        else:
            vals.append(x)
            offsets.append(i)
    return vals, offsets, guards


def run(n, cap):
    timer = process_time()
    config = prescribed['setup'](n)
    out = dict(n=str(n), cap=cap, setup=config, runs={})
    if 'factor' in config:
        out['cpu_s'] = process_time() - timer
        return out
    d, h, k = config['D'], int(config['h']), int(config['k'])
    coeff = tuple(map(int,config['e2']))
    twist = tuple(a*pow(d,j,n)%n for j,a in enumerate(coeff,1))
    B = tuple(map(int,config['starts'][1]))
    A = (-d*h*h%n, -k*h*h*d*d%n)
    assert (A[1]**2-prescribed['curve_f'](A[0],twist,n))%n == 0
    dinv = pow(d,-1,n)
    for label, start in [('short',1),('N',n)]:
        lanes = []
        for model, point in [(coeff,B),(twist,A)]:
            walk = moving['walk'](n,model,point,start,cap)
            xs = walk.pop('coords')
            vals, offsets, guards = keep(n,model,xs)
            walk.update(ordinate_guards=guards,seen=len(xs),kept=len(vals))
            lanes.append((vals,offsets,walk))
        record=dict(lanes=[lane[2] for lane in lanes])
        for test, scale in [('registered',dinv),('unscaled',1)]:
            ti=process_time()
            result=compare(n,lanes[0][0],[v*scale%n for v in lanes[1][0]])
            witness=result['witness']
            if witness:
                a,b=(idx-2 for idx in witness.pop('multipliers'))
                witness['offsets']=[lanes[0][1][a],lanes[1][1][b]]
                witness['native_multipliers']=[str(start+i) for i in witness['offsets']]
            result['cpu_s']=round(process_time()-ti,6)
            record[test]=result
        out['runs'][label]=record
    out['cpu_s'] = round(process_time()-timer,6)
    return out


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('group',choices=['holdout','hard','known','matched'])
    parser.add_argument('--shard',type=int,default=0)
    parser.add_argument('--of',type=int,default=1)
    args=parser.parse_args()
    inputs,digest=prescribed['inputs'](args.group)
    cap=2048 if args.group=='holdout' else 256
    for idx,(name,n) in enumerate(inputs):
        if idx % args.of==args.shard:
            print(json.dumps(dict(name=name,input_sha256=digest,**run(n,cap)), separators=(',',':')),flush=True)
