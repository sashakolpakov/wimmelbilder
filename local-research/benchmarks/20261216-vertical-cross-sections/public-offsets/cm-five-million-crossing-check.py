"""Verify all addressed pair tests against the tree, including full-modulus collisions."""

from collections import Counter
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

from flint import fmpz, fmpz_mod_poly_ctx


HERE=Path(__file__).resolve().parent
SOLVER=HERE/"cm-five-million-crossing.py"
search=run_path(str(SOLVER))


def exhaustive(n, left, right):
    ctx=fmpz_mod_poly_ctx(n)
    def quad(a,b):
        return ctx([(a*a-5*b*b)%n,(-2*a)%n,1])
    polys=search["tree"]([quad(a,b) for a,b in right])
    visited=Counter()
    digest=sha256()
    first=None
    for i,(a,b) in enumerate(left,1):
        expected=set()
        for j,(c,d) in enumerate(right,1):
            for sign,value in (("same",b-d),("conjugate",b+d)):
                divisor=gcd(n,(a-c)**2-5*value**2)
                if divisor>1:
                    expected.add(j)
                    visited["nonunit_signed_terms"]+=1
                    digest.update(f"{i},{j},{sign},{divisor}\n".encode())
                    if divisor==n:
                        visited["full_modulus_signed_terms"]+=1
                    elif first is None:
                        first={"i":i,"j":j,"orientation":sign,"factor":str(divisor)}
        found=set()
        stack=[(len(polys)-1,0)]
        needle=quad(a,b)
        while stack:
            depth,k=stack.pop()
            value=search["remainder_resultant"](polys[depth][k],needle,(i,a,b),n)
            if gcd(value,n)==1:
                continue
            if depth==0:
                found.add(k+1)
                continue
            stack.append((depth-1,2*k))
            if 2*k+1<len(polys[depth-1]):
                stack.append((depth-1,2*k+1))
        assert found==expected
        visited["nonunit_pair_addresses"]+=len(found)
    receipt=search["tree_scan"](n,left,right)
    assert first==receipt["hit"]
    return {"modulus":str(n),"left":len(left),"right":len(right),"signed_terms":2*len(left)*len(right),
            "direct_sha256":digest.hexdigest(),"first":first,"batch_gcd":receipt["batch_gcd"],**visited}


def main():
    name="cm-five-million-crossing"
    frozen=json.loads((HERE/f"{name}-manifest.json").read_text())
    n=int(frozen["rows"][0][2])
    clock=(n**4-1)*search["SMOOTH"]
    tests={}
    for scale in (1,3):
        arrays=[search["stream"](fmpz(n),c,scale,clock,1024)[0] for c in (6,8)]
        tests[f"small36_scale{scale}"]=exhaustive(n,*arrays)
    tests["complementary_gcds_at_one_address"]=exhaustive(77,[(0,1)],[(0,43)])
    assert tests["complementary_gcds_at_one_address"]["first"]["factor"]=="7"
    tests["all_equal_and_no_factor"]=exhaustive(77,[(3,0)]*4,[(3,0)]*5)
    assert tests["all_equal_and_no_factor"]["first"] is None
    checks=[]
    with TemporaryDirectory() as tmp:
        for modulus,width in ((n,1024),(247,11),(10807,13),(15943,16)):
            out=subprocess.run([sys.executable,str(SOLVER),str(modulus),"--width",str(width),"--literal"],
                               cwd=tmp,capture_output=True,text=True,check=True)
            row=json.loads(out.stdout)
            checks.append({"n":row["n"],"width":row["width"],
                           "hits":{k:v.get("section",{}).get("hit") for k,v in row["scales"].items()}})
    print(json.dumps({"exhaustive":tests,"isolated_cli_replays":checks},indent=2))


if __name__=="__main__":
    main()
