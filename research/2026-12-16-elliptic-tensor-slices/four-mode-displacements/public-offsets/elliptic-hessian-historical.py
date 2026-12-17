"""Apply the same 64- and 2048-iterate protocols to the other 26 historical inputs."""
import json
from pathlib import Path
import runpy
from time import process_time

here = Path(__file__).resolve().parent
suite = runpy.run_path(str(here/'elliptic-hessian-boundary.py'))
original = suite['core']
def main():
    panel = here.parent.parent/'cubic-reproducibility-audit/known-rsa/N.tsv'
    with (here/'elliptic-hessian-historical.jsonl').open('w') as output:
        for line in panel.read_text().splitlines():
            label, raw = line.split()
            if label in ('row03','row25'):
                continue
            n = int(raw)
            short = original['solve_one'](label,'historical RSA extension',n)
            start = process_time()
            deep = {}
            for name,m in [('raw',1),('N2-1',n*n-1),('L256',suite['L']),('L256(N2-1)',suite['L']*(n*n-1))]:
                pair = [suite['affine_prefix'](n,s,m) for s in (0,1)]
                lengths=[len(v) for v,guards in pair]
                deep[name]=dict(regular_lengths=lengths,guards=[g for _,g in pair])
                a,b = (p[0] for p in pair)
                for tag,x,y,same,grade in [
                    ('cross',a,b,False,short['arms'][name]['cross']),
                    ('self0',a,a,True,short['arms'][name]['within'][0]),
                    ('self1',b,b,True,short['arms'][name]['within'][1])]:
                    check=suite['scan'](n,x[:65],y[:65],same)
                    assert [check[k] for k in ('cells','proper','whole')]==[grade[k] for k in ('compared','proper_cells','whole_cells')]
                    deep[name][tag]=suite['scan'](n,x,y,same)
                    for g in deep[name][tag]['factors']:
                        assert 1<int(g)<n and n%int(g)==0
            print(json.dumps(dict(short=short,deep=deep,deep_cpu_seconds=process_time()-start),separators=(',',':')),file=output,flush=True)
if __name__=='__main__':
    main()
