"""Construct two balanced controls from the fixed determinant library."""
from hashlib import shake_256
import json
from pathlib import Path
from time import process_time
import runpy
import subprocess
from flint import fmpz

here=Path(__file__).resolve().parent
solver=runpy.run_path(str(here/"four-elliptic-flattening.py"))


def generate():
    start=process_time()
    small=fmpz.primorial_ui(200000)
    goals=[470, 850]
    rows=[]
    seen=0
    for m,c,v in solver["powers"](solver["D"]):
        seen+=1
        delta=abs(solver["det"](v))
        remainder=fmpz(delta)
        if delta==0:continue
        while True:
            g=remainder.gcd(small)
            if g==1:break
            remainder//=g
        if remainder.bit_length()<goals[0]:
            continue
        candidates=[remainder]
        if remainder.is_perfect_power():
            for power in range(2,remainder.bit_length()//goals[0]+1):
                root=remainder.root(power)
                if root**power==remainder:
                    candidates.append(root)
        for candidate in candidates:
            if candidate.bit_length()<goals[0] or not candidate.is_probable_prime():
                continue
            p=int(candidate)
            seed=f"balanced-flattening-opposite-v1/{goals[0]}/{p.bit_length()}"
            sample=int.from_bytes(shake_256(seed.encode()).digest((p.bit_length()+127)//8),"big")
            q=(6*p//5+1+sample%(3*p//5)) | 1
            while not fmpz(q).is_probable_prime():
                q+=2
            assert 6*p<5*q<9*p
            command=f"print(isprime({p}),\" \",isprime({q}))\n"
            proof=subprocess.run(["gp","-fq","-s","256M"],input=command,text=True,capture_output=True,check=True)
            assert proof.stdout.strip()=="1 1",proof
            rows.append(dict(id=f"balanced-{goals[0]}",m=m,c=c,scanned=seen,p=str(p),q=str(q),n=str(p*q),
                determinant_bits=delta.bit_length(),certificate="PARI isprime both 1",
                generator_cpu=process_time()-start))
            print(rows[-1]["id"],m,c,(p*q).bit_length(),seen,flush=True)
            goals.pop(0)
            break
        if not goals:
            break
    return dict(residual_goals=goals,rows=rows,settings_checked=seen,cpu=process_time()-start)


if __name__=="__main__":
    data=generate()
    (here/"four-elliptic-flattening-constructed-key.json").write_text(json.dumps(data,indent=2)+"\n")
    (here/"four-elliptic-flattening-constructed.tsv").write_text("".join(r["id"]+"\t"+r["n"]+"\n" for r in data["rows"]))
