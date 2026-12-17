"""Apply the frozen four-curve procedure to the complete 28 matched-size holdouts."""
import argparse,hashlib,json
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
SOURCE=HERE/"elliptic-large-balanced.tsv"
EXPECTED="14ae42ff70c73f979cc847d6df8072a31262162d3a5bfea70f34f133b366040f"

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--parity",type=int,choices=[0,1])
    args=parser.parse_args()
    data=SOURCE.read_bytes()
    assert hashlib.sha256(data).hexdigest()==EXPECTED
    rows=[l.split('\t') for l in data.decode().splitlines()];assert len(rows)==28 and all(len(l)==2 for l in rows)
    solve=run_path(str(HERE/"elliptic-hessian-four.py"))["solve"]
    protocol=hashlib.sha256((HERE/"elliptic-hessian-four-protocol.md").read_bytes()).hexdigest()
    outfile=HERE/("elliptic-hessian-four-holdout"+(str(args.parity) if args.parity is not None else "")+".jsonl")
    with outfile.open("w") as f:
        for i,(label,n) in enumerate(rows):
            if args.parity is not None and i%2!=args.parity:continue
            row=solve(dict(id=label,n=n,cohort="matched large balanced"))
            row.update(protocol_sha256=protocol,input_sha256=EXPECTED)
            print(json.dumps(row,separators=(",",":")),file=f,flush=True)
            if any(any(s["masks"].values()) for s in row["layers"].values()):
                print("positive",label,flush=True)
    print("finished",outfile.name)
if __name__=="__main__":main()
