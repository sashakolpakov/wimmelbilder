"""Compare equal-width contiguous tensor-power sweeps at N and a size-matched hash center."""
from hashlib import shake_256
from math import gcd
from pathlib import Path
import argparse
import json
import runpy
import time

HERE=Path(__file__).resolve().parent
k=runpy.run_path(str(HERE/'tensor-power-rank-slices.py'))
WIDTH=512


def move_single(v, coeff, n):
    a,b = coeff
    x,y,z = v
    return [(x-b*z)%n,(x+y-a*z)%n,(y+z)%n]


def exercise(n,center,f,g,modulus,table):
    ctx=k['fmpz_mod_poly_ctx'](n)
    base=ctx([1,1])
    v=k['lift'](base.pow_mod(center,ctx(modulus)),table,n)
    lanes=[]
    for a,b in (f,g):
        single=base.pow_mod(center,ctx([b,a,0,1]))
        lanes.append([int(single[i]) for i in range(3)])
    bank=k['GcdBank'](n)
    for j in range(WIDTH):
        for lane_id,lane in enumerate(lanes):
            for i,value in enumerate(lane):
                bank.add('single coefficients',f'{j}, curve {lane_id}, degree {i}',value)
        for i, value in enumerate(v):
            bank.add('tensor coefficients',f'{j}, coefficient {i}',value)
        for rows in k['PAIRS']:
            for cols in k['PAIRS']:
                i,h=rows
                a,b=cols
                minor=v[3*i+a]*v[3*h+b]-v[3*i+b]*v[3*h+a]
                group='mixed minor' if rows==cols==(1,2) else 'other minors'
                bank.add(group,f'{j}, {rows} x {cols}',minor)
        det=v[0]*(v[4]*v[8]-v[5]*v[7])-v[1]*(v[3]*v[8]-v[5]*v[6])+v[2]*(v[3]*v[7]-v[4]*v[6])
        bank.add('full determinant',str(j),det)
        step=k['times_sum'](v,f,g,n)
        v=[(x+y)%n for x,y in zip(v,step)]
        lanes=[move_single(lanes[0],f,n),move_single(lanes[1],g,n)]
    return bank.finish()


def run(name,n):
    tick=time.process_time()
    ds=k['selections'](n)
    for d in ds:
        denominators=[k['Fraction'](u).denominator for u in k['MODEL_DATA'][str(d)]['coefficients']]
        for guard in [6,abs(d),*denominators]:
            common=gcd(n,guard)
            if 1<common<n:
                return dict(id=name,n=str(n),guard=str(common),cpu_s=round(time.process_time()-tick,6))
    f,g=[k['rational_coefficients'](d,n) for d in ds]
    table,modulus=k['coordinate_table'](f,g,n)
    size=n.bit_length()
    raw=shake_256(f'tensor-power-span-v1/{n}'.encode()).digest((size+7)//8)
    control=(1<<(size-1)) | (int.from_bytes(raw,'big') % (1<<(size-1))) | 1
    return dict(id=name,n=str(n),models=ds,span=WIDTH,public_center=str(n),control_center=str(control),
                native=exercise(n,n,f,g,modulus,table),control=exercise(n,control,f,g,modulus,table),
                cpu_s=round(time.process_time()-tick,6))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('panel',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    with args.out.open('x') as out:
        for line in args.panel.read_text().splitlines():
            label,decimal=line.split()
            out.write(json.dumps(run(label,int(decimal)))+'\n')
            out.flush()
