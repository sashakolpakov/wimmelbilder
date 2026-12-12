#!/usr/bin/env python3
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd,prod,lcm
from pathlib import Path
import hashlib,json,time

ROOT=Path(__file__).resolve().parent
CASES=[
 dict(name="one_private_pair",factors=[{5:1,13:1}],pairs=[(5,13)],
      js=[1,2,4,8,5,13,65,25,7,16,520]),
 dict(name="two_private_pairs_shared_3",
      factors=[{3:1,5:1,13:1},{3:1,17:1,29:1}],pairs=[(5,13),(17,29)],
      js=[1,2,4,8,3,5,13,17,29,85,65,493,780,5916,32045,25,7,16,769080])
]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def pack(x):
 x=Fraction(x)
 return dict(numerator=str(x.numerator),denominator=str(x.denominator),decimal=float(x))
def jacobi(a,n):
 assert n>0 and n%2
 a%=n;s=1
 while a:
  while a%2==0:
   a//=2
   if n%8 in (3,5):s=-s
  a,n=n,a
  if a%4==n%4==3:s=-s
  a%=n
 return s if n==1 else 0
def rank(rows):
 piv={}
 for x in rows:
  while x:
   j=x.bit_length()-1
   if j in piv:x^=piv[j]
   else:piv[j]=x;break
 return len(piv)
def tv(counts,total,reference_size):
 assert total==sum(counts.values())
 return (sum((abs(Fraction(c,total)-Fraction(1,reference_size))
              for c in counts.values()),Fraction())+
         Fraction(reference_size-len(counts),reference_size))/2
def phi_from_known(g,primes):
 ans=g
 for p in [2]+primes:
  if g%p==0:ans=ans//p*(p-1)
 return ans
def crt(residues,moduli):
 M=prod(moduli)
 return sum(a*(M//m)*pow(M//m,-1,m) for a,m in zip(residues,moduli))%M

def run(case):
 started=time.perf_counter()
 primes=sorted(set().union(*(set(f) for f in case["factors"])))
 hs=[prod(p**e for p,e in f.items()) for f in case["factors"]]
 P=8*prod(primes)
 coords=["minus1","two"]+primes
 masks=[]
 for f in case["factors"]:
  mask=0
  for p,e in f.items():
   if e%2:
    mask^=1<<coords.index(p)
    if p%4==3:mask^=1
  masks.append(mask)
 assert rank(masks)==len(hs)
 for i,pair in enumerate(case["pairs"]):
  for p in pair:
   assert case["factors"][i].get(p)==1
   assert all(p not in f for j,f in enumerate(case["factors"]) if i!=j)
 groups={s:[] for s in product((-1,1),repeat=len(hs))}
 labels={}
 for r in range(1,P,2):
  if gcd(r,P)!=1:continue
  s=tuple(jacobi(H,r) for H in hs)
  groups[s].append(r);labels[r]=s
  bits=int(r%4==3)|((int(r%8 in (3,5)))<<1)
  for i,p in enumerate(primes,2):
   bits|=int(pow(r%p,(p-1)//2,p)==p-1)<<i
  assert tuple((-1)**((bits&m).bit_count()%2) for m in masks)==s
 count=sum(map(len,groups.values()))
 assert len(set(map(len,groups.values())))==1
 assert count==phi_from_known(P,primes)
 projections=[]
 for J in case["js"]:
  g=gcd(P,J)
  observed=0
  if g%4==0:observed|=1
  if g%8==0:observed|=2
  for i,p in enumerate(primes,2):
   if g%p==0:observed|=1<<i
  unobserved=((1<<len(coords))-1)^observed
  codim=len(hs)-rank([m&unobserved for m in masks])
  expected=1-Fraction(1,1<<codim)
  sizeg=phi_from_known(g,primes)
  result={"J":J,"gcd":g,"codimension":codim,"predicted_TV":pack(expected),"targets":[]}
  for signs,words in groups.items():
   projected=Counter(r%g for r in words)
   actual=tv(projected,len(words),sizeg)
   assert actual==expected
   assert len(set(projected.values()))==1
   assert len(projected)*(1<<codim)==sizeg
   canonical=Counter(r%J for r in words)
   allowed=J//g*sizeg
   lifted=Counter()
   for r in words:
    for t in range(J//g):lifted[(r+P*t)%J]+=1
   lifted_tv=tv(lifted,len(words)*(J//g),allowed)
   assert lifted_tv==expected
   result["targets"].append({"signs":signs,"reduced_TV":pack(actual),
      "periodic_lift_TV":pack(lifted_tv),
      "canonical_representative_TV":pack(tv(canonical,len(words),allowed))})
  projections.append(result)
 # Exact uniform coset correction using the private-prime toggles.
 toggles=[]
 for i,pair in enumerate(case["pairs"]):
  private=pair[0]
  nr=next(x for x in range(1,private) if pow(x,(private-1)//2,private)==private-1)
  z=crt([1]+[nr if p==private else 1 for p in primes],[8]+primes)
  assert tuple(jacobi(H,z) for H in hs)==tuple(-1 if j==i else 1 for j in range(len(hs)))
  toggles.append(z)
 for desired in groups:
  counts=Counter()
  for r,signs in labels.items():
   out=r
   for i,z in enumerate(toggles):
    if signs[i]!=desired[i]:out=out*z%P
   assert labels[out]==desired
   counts[out]+=1
  assert set(counts)==set(groups[desired])
  assert set(counts.values())=={1<<len(hs)}
 return dict(name=case["name"],H=hs,P=P,units=count,words_per_target=len(next(iter(groups.values()))),
             toggles=toggles,coset_correction_passed=True,projections=projections,
             elapsed_seconds=time.perf_counter()-started)

def main():
 started=time.perf_counter()
 results={"plan_sha256":sha(ROOT/"PLAN.md"),"source_sha256":sha(__file__),
          "cases":[run(c) for c in CASES]}
 results["elapsed_seconds"]=time.perf_counter()-started
 (ROOT/"results.json").write_text(json.dumps(results,indent=2)+"\n")
 print(json.dumps({"cases":[{"name":c["name"],"P":c["P"],"units":c["units"],
       "projections":len(c["projections"]),"seconds":c["elapsed_seconds"]} for c in results["cases"]],
       "all_exact_checks":"passed","seconds":results["elapsed_seconds"]},indent=2))
if __name__=="__main__":main()
