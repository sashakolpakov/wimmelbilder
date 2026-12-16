"""Create the fresh public panel and a separate private grading key."""
import csv,hashlib,json,random
from pathlib import Path
from flint import fmpz
here=Path(__file__).resolve().parent
def prime(rng,bits):
    while True:
        x=rng.getrandbits(bits)|(1<<(bits-1))|1
        if fmpz(x).is_prime():return x
def main():
    rows=[];key={}
    for b in (23,25,26,28,32):
        for i in range(96):
            label=f"new-{b:02d}-{i:03d}"
            seed=hashlib.sha256(f"Hessian section selector ordinary/v1|{b}|{i}".encode()).digest()
            rng=random.Random(int.from_bytes(seed,'big'))
            p=prime(rng,b);q=prime(rng,b)
            while q==p:q=prime(rng,b)
            key[label]=sorted([p,q]);rows.append((label,p*q))
    rows.sort(key=lambda z:hashlib.sha256(("Hessian section selector shuffle/v1|"+z[0]).encode()).digest())
    assert len({v for _,v in rows})==len(key)==480
    with (here/'elliptic-hessian-selector-fresh.tsv').open('w') as f:
        csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)
    (here/'elliptic-hessian-selector-grading-key.json').write_text(json.dumps(key,sort_keys=True)+'\n')
    print(len(rows),hashlib.sha256((here/'elliptic-hessian-selector-fresh.tsv').read_bytes()).hexdigest())
if __name__=='__main__':main()
