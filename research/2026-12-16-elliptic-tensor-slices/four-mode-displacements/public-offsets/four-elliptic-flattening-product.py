"""Apply the complete fixed integer determinant library as one verified gcd."""
from pathlib import Path
from time import process_time
from hashlib import sha256
import json
import runpy
from flint import fmpz

here=Path(__file__).resolve().parent
solver=runpy.run_path(str(here/"four-elliptic-flattening.py"))
start=process_time()
leaves=[fmpz(abs(solver["det"](v))) for m,c,v in solver["powers"](solver["D"])]
tree=leaves
while len(tree)>1:
    tree=[tree[i]*tree[i+1] if i+1<len(tree) else tree[i] for i in range(0,len(tree),2)]
product=tree[0]
build=process_time()-start
datasets=(("hard",here/"user-rsa-28-decimals.tsv"),("balanced",here/"elliptic-large-balanced.tsv"),
          ("known",here.parent.parent/"cubic-reproducibility-audit"/"known-rsa"/"N.tsv"),
          ("planted",here/"four-elliptic-flattening-constructed.tsv"))
records={}
for name,path in datasets:
    vals=[]
    for line in path.read_text().splitlines():
        label,sn=line.split()
        n=fmpz(sn)
        g=product.gcd(n)
        vals.append(dict(id=label,gcd=str(g),proper=1<g<n))
    records[name]=dict(source_sha256=sha256(path.read_bytes()).hexdigest(),rows=vals)
result=dict(leaf_count=len(leaves),bits=product.bit_length(),build_cpu=build,
            total_cpu=process_time()-start,records=records)
(here/"four-elliptic-flattening-product.json").write_text(json.dumps(result,indent=2)+"\n")
print(result["bits"],result["build_cpu"],[(name,sum(r['gcd']=='1' for r in d['rows']),
                                          sum(r['proper'] for r in d['rows'])) for name,d in records.items()])
