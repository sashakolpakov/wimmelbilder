"""Independent direct native-floor LattE counts versus shear arithmetic."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

p=664613997892457936451903530140184963
q=996920996838686904677855295210326351
n=p*q
m=(1<<127)-1
s=(p-1)//2
S=s*(s-1)
T=2*q*S
assert n.bit_length()==239 and m>2*q and m>2*s
executable=Path(sys.argv[1]).resolve()


def native_count(matrix,intervals):
    dim=len(matrix[0])
    assert all(len(row)==dim for row in matrix)
    inequalities=[]
    for row,(lo,hi) in zip(matrix,intervals):
        if lo>hi:
            return 0
        inequalities.append((1-2*lo,*(2*x for x in row)))
        inequalities.append((1+2*hi,*(-2*x for x in row)))
    payload='\n'.join([f'{len(inequalities)} {dim+1}']+
                      [' '.join(map(str,row)) for row in inequalities])+'\n'
    with TemporaryDirectory(prefix='co-rank-native-') as tmp:
        folder=Path(tmp)
        (folder/'box.latte').write_text(payload)
        result=subprocess.run([str(executable),'--count-lattice-points','box.latte'],
                              cwd=folder,capture_output=True,text=True,check=True,timeout=45)
        answer=int((folder/'numOfLatticePoints').read_text().strip())
        assert answer>=0 and result.stdout.strip().split()[-1]==str(answer)
    return answer,sha256(payload.encode()).hexdigest()


def positive_sum(offset,length):
    first=min(length,max(0,1-offset))
    count=length-first
    return count*(offset+first)+count*(count-1)//2


def noise_cdf(stop):
    # Number of (I,B) with 0<=I<s-1, 0<=B<s and I-B<stop.
    length=s-1
    return length*s-positive_sum(1-stop,length)+positive_sum(1-stop-s,length)


def noise_count(lo,hi):
    return noise_cdf(hi)-noise_cdf(lo)


def shear_count(delta_lo,delta_hi,noise_lo,noise_hi):
    interior=max(0,min(delta_hi,2*q)-max(delta_lo,1))
    count=interior*noise_count(noise_lo,noise_hi)
    if delta_lo<=0<delta_hi:
        count+=noise_count(noise_lo,min(noise_hi,0)) if noise_lo<0 else 0
    if delta_lo<=2*q<delta_hi:
        count+=noise_count(max(noise_lo,0),noise_hi) if noise_hi>0 else 0
    return count


cases=[
 dict(name='difference_prefix',frame=[[1,0],[-1,1]],
      angular=[(0,m),(0,m//256)],delta=(0,m//256),noise=(-s,s),model='whole-rank'),
 dict(name='difference_middle',frame=[[1,0],[-1,1]],
      angular=[(0,m),(m//256,m//128-m//256)],delta=(m//256,m//128),noise=(-s,s),model='whole-rank'),
 dict(name='aligned_joint_center',frame=[[1-s,s],[-1,1]],
      angular=[((n-s//3)%m,s//3+s//5),(m//512,m//256-m//512)],
      delta=(m//512,m//256),noise=(-s//3,s//5),model='reduced-rank'),
 dict(name='aligned_joint_negative',frame=[[1-s,s],[-1,1]],
      angular=[((n-(3*s)//4)%m,(3*s)//4-s//4),(m//256,m//128-m//256)],
      delta=(m//256,m//128),noise=(-(3*s)//4,-(s//4)),model='reduced-rank'),
]
# Use explicitly parenthesized integer floors in the registered endpoints.
cases[2]['noise']=(-(s//3),s//5)
cases[3]['noise']=(-((3*s)//4),-(s//4))

records=[]
for case in cases:
    dlo,dhi=case['delta'];wlo,whi=case['noise']
    a,b=case['frame']
    assert (a[0]*b[1]-a[1]*b[0])%m==1
    matrix=[[1,0,0],[1,-(s-1),0],[1,0,-s]]
    if case['model']=='whole-rank':
        matrix.append([0,-1,1])
        intervals=[(0,T-1),(0,s-2),(0,s-1),(dlo-2*q,dhi-1-2*q)]
        multiplicity=1
    else:
        assert 1<=dlo<dhi<=2*q
        matrix.append([0,1-s,s])
        intervals=[(0,S-1),(0,s-2),(0,s-1),(wlo,whi-1)]
        multiplicity=dhi-dlo
    expected=shear_count(dlo,dhi,wlo,whi)
    observed,digest=native_count(matrix,intervals)
    observed*=multiplicity
    assert observed==expected and 0<observed<T
    probability=Fraction(observed,T)
    records.append(dict(name=case['name'],frame=case['frame'],
                        cyclic_axes_start_length=case['angular'],
                        native_count=str(observed),shear_count=str(expected),
                        denominator=str(T),probability_numerator=str(probability.numerator),
                        probability_denominator=str(probability.denominator),
                        native_rank_repetition=str(multiplicity),
                        latte_payload_sha256=digest,native_variables=3))

print(json.dumps(dict(native_bits=n.bit_length(),n=str(n),m=str(m),
                     grading_factors=[str(p),str(q)],rectangles=records,
                     candidate_rectangles=len(cases),latte_calls=len(cases),
                     limitations=['Grading factors supplied native endpoints and the aligned frame.',
                                  'No generic five-variable rectangle count was attempted.',
                                  'No production sampler, factor-return path, or Haar-reference path was run.']),
                 sort_keys=True,indent=2))
