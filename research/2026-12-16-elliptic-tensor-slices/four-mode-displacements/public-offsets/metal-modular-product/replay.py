"""Run the paired 928-bit canonical multiplication replay with the modulus on stdin."""
import hashlib
import json
import os
import platform
import random
import shlex
import statistics
import subprocess
import sys
import time
from pathlib import Path

import flint

HERE=Path(__file__).resolve().parent
SEED=0xC017A928
COUNT=32768


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    n=int(sys.stdin.readline())
    assert n.bit_length()==928 and n%2
    mask=2**16-1
    R=2**928
    alternating=sum(mask<<(16*j) for j in range(0,58,2))
    edges=[0,1,2,n-1,n-2,n//2,n//2+1,mask,mask+1,(1<<464)-1,alternating,alternating*65536%n]
    pairs=[(a,b) for a in edges for b in edges]
    for j in range(1,58):
        x=1<<(16*j)
        for delta in (-1,0,1):
            a=(x+delta)%n
            pairs.extend([(a,a),(n-1,a),(n-a,a),(a,(R//x-1)%n)])
    edge_count=len(pairs)
    rand=random.Random(SEED)
    pairs.extend((rand.randrange(n),rand.randrange(n)) for _ in range(COUNT-edge_count))
    rand.shuffle(pairs)
    files=[HERE/k for k in ('a.bin','b.bin','expected.bin')]
    with files[0].open('wb') as aa, files[1].open('wb') as bb, files[2].open('wb') as cc:
        for x,y in pairs:
            z=(x*y)%n
            assert z==int((flint.fmpz(x)*flint.fmpz(y))%n)
            for f,num in ((aa,x),(bb,y),(cc,z)):
                f.write(num.to_bytes(120,'little'))
    (HERE/'cfg.bin').write_bytes(n.to_bytes(116,'little') + (R*R%n).to_bytes(116,'little') +
                                 ((-pow(n,-1,1<<16))&mask).to_bytes(2,'little'))
    args=shlex.split(subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True))
    started=time.monotonic()
    subprocess.run(['xcrun','clang','-fobjc-arc','-O3','bench.m','-framework','Metal','-framework','Foundation',
                    *args,'-o','bench'],check=True,cwd=HERE)
    native_build=time.monotonic()-started
    load=os.getloadavg()
    report=json.loads(subprocess.check_output([str(HERE/'bench')],cwd=HERE))
    med=[]
    for count in (128,4096,32768):
        rows=[r for r in report['rows'] if r['count']==count and r['repeat']>0]
        val={key:statistics.median(r[key] for r in rows) for key in
             ('cpu_flint_s','cpu_active_s','gpu_complete_s','gpu_command_s','gpu_allocate_and_write_s','gpu_readback_s')}
        med.append(dict(count=count,**val,cpu_ops_s=count/val['cpu_flint_s'],gpu_ops_s=count/val['gpu_complete_s'],
                        end_to_end_speedup=val['cpu_flint_s']/val['gpu_complete_s'],
                        cpu_active_over_gpu_complete=val['cpu_active_s']/val['gpu_complete_s'],
                        cpu_wall_min_max_s=[min(r['cpu_flint_s'] for r in rows),max(r['cpu_flint_s'] for r in rows)],
                        gpu_wall_min_max_s=[min(r['gpu_complete_s'] for r in rows),max(r['gpu_complete_s'] for r in rows)]))
    report.update(host=platform.platform(),cpu=subprocess.check_output(['sysctl','-n','machdep.cpu.brand_string'],text=True).strip(),
                  sha256_decimal=hashlib.sha256(str(n).encode()).hexdigest(),modulus=str(n),
                  seed=SEED,constructed_edge_rows=edge_count,validation_rows=COUNT,distinct_pairs=len(set(pairs)),
                  python_flint=flint.__version__,flint=flint.__FLINT_VERSION__,native_compile_and_link_s=native_build,
                  loadavg_begin=load,loadavg_end=os.getloadavg(),warm_medians=med,
                  protocol='Canonical little-endian inputs and outputs, 120 bytes each. Two 58-limb Montgomery passes per GPU product. FLINT imports, multiplies, reduces and exports the same product on one CPU thread. Fresh Metal shared buffers and host-side copies, submit, wait, readback inside every GPU complete interval. Same Python/FLINT reference for every byte of every output on all nine rounds. One warmup and eight retained rounds per size, alternating CPU/GPU order. Boundary cases and random pairs shuffled together. Library compilation may use the Metal driver cache. This is an arithmetic microbenchmark.',
                  sha256={p.name:sha(p) for p in [HERE/'bench.m',HERE/'mul.metal',Path(__file__),*files,HERE/'cfg.bin']})
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
