"""Post-seal exact native Kummer probabilities from the two twists' group structures."""

from collections import Counter
from decimal import Decimal,localcontext
from fractions import Fraction
from hashlib import sha256
from math import gcd,isqrt,lcm,prod
from pathlib import Path
from subprocess import run
import json

from flint import fmpz

HERE=Path(__file__).resolve().parent
SEAL="b4e4a347964201eee3195a26b542d44fc864a95d0b1488a5f5872f9396342db7"


def gaussian_prime(q):
    u=int(fmpz(-1).sqrtmod(q))
    for v in (u,q-u):
        a,b=q,v
        while b*b>q:
            a,b=b,a%b
        c=isqrt(q-b*b)
        if c*c==q-b*b:
            return (b,c) if b%2 else (c,b)
    raise ArithmeticError("Cornacchia failed")


def twist_pair(r,s):
    if r%4==3:
        if s==1:
            return [[2,(r+1)//2]]*2
        return [[r+1,r+1],[r-1,r-1]]
    a,b=gaussian_prime(r)
    assert a%2==1 and a*a+b*b==r
    if s==2:
        a,b=a*a-b*b,2*a*b
    groups=[]
    for sign in (1,-1):
        g=gcd(a+sign,b)
        h=(a+sign)**2+b*b
        assert h%g**2==0
        groups.append([g,h//g])
    return groups


def local(r,d,e):
    degree=1 if pow(-d%r,(r-1)//2,r)==1 else 2
    groups=twist_pair(r,degree)
    hits=[]
    for t in groups:
        h0=prod(gcd(e,m) for m in t)
        h5=prod(gcd(5*e,m) for m in t)
        assert (h5-h0)%2==0
        hits.append((h5-h0)//2)
    rate=Fraction(sum(hits),r**degree)**(3-degree)
    return dict(degree=degree,cyclic_invariant_factors=groups,
                nonzero_five_abscissae_per_twist=list(map(str,hits)),actual_native_ring_rate=str(rate)),rate


def decimal(x):
    return Decimal(x.numerator)/Decimal(x.denominator)


def check_small_groups(outputs):
    jobs={}
    for cohort in ('small','sanity'):
        for row in outputs[cohort]['rows']:
            native=(int(row['supersingular']),int(row['ordinary']))
            for d in (1,5):
                for r,axis in zip(native,row[f'minus_{d}']['axes'],strict=True):
                    jobs[r,axis['degree']]=sorted(sorted(t for t in v if t!=1) for v in axis['cyclic_invariant_factors'])
    header="f(r,j)={my(t=ffgen(ffinit(r,j),'a),z=ffprimroot(t),E=ellinit([-1+0*t,0]),T=ellinit([-z^2,0]));return([r,j,ellgroup(E),ellgroup(T)]);}\n"
    source=header+''.join(f'print(f({r},{s}))\n' for r,s in jobs)
    result=run(['gp','-q','-f'],input=source,text=True,capture_output=True,check=True)
    assert not result.stderr and len(result.stdout.splitlines())==len(jobs),result.stderr
    for line in result.stdout.splitlines():
        r,s,E,T=json.loads(line)
        assert sorted(sorted(t for t in v if t!=1) for v in (E,T))==jobs[r,s]
    return len(jobs)


def main():
    sealed=(HERE/"cm-five-quadratic-seal.json").read_bytes()
    assert sha256(sealed).hexdigest()==SEAL
    digests=json.loads(sealed)["sha256"]
    historic=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    generated=json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())
    keys={str(prod(map(int,pq))):list(map(int,pq)) for pq in [*historic.values(),*generated.values()]}
    outputs={}
    small4_local=json.loads((HERE/"cm-five-quadratic-small4-rates.json").read_text())
    for cohort in ("solved","matched","small","sanity"):
        name=f"cm-five-quadratic-{cohort}.jsonl"
        raw=(HERE/name).read_bytes()
        assert sha256(raw).hexdigest()==digests[name]
        rows=[]
        for original in map(json.loads,raw.splitlines()):
            if not original["eligible"]:
                continue
            n=int(original["n"])
            pq=keys[str(n)] if cohort in ("solved","matched") else [int(k) for k,e in fmpz(n).factor()]
            assert len(pq)==2 and prod(pq)==n
            p,q=sorted(pq,key=lambda r:0 if r%4==3 else 1)
            assert p%4==3 and q%4==1
            e=(n**4-1)*lcm(*range(1,257))
            while e%5==0:
                e//=5
            row=dict(label=original["label"],n=str(n),supersingular=str(p),ordinary=str(q))
            for d in (5,1):
                halves=[local(r,d,e) for r in (p,q)]
                rate=halves[0][1]*halves[1][1]
                assert (rate>0)==(p%5 in (1,4))
                if n==3269183:
                    assert str(rate)==small4_local["joint"][f"minus_{d}"]["all_order_five_rate"]
                row[f"minus_{d}"]=dict(axes=[v[0] for v in halves],one_trial_exact=str(rate),
                    four_trial_observed=sum(bool(t[f"minus_{d}"].get("all_order_5")) for t in original["trials"]))
            rows.append(row)
        summ={}
        with localcontext() as ctx:
            ctx.prec=70
            for d in (5,1):
                rates=[Fraction(v[f"minus_{d}"]["one_trial_exact"]) for v in rows]
                distinct=sum(decimal(x*(4-6*x+4*x*x-x**3)) for x in rates)
                summ[f"minus_{d}"]=dict(positive_rate_inputs=sum(bool(x) for x in rates),
                    expected_full_order_trials_in_four_per_input=str(4*sum(map(decimal,rates))),
                    expected_inputs_in_four_per_input=str(distinct),
                    observed_full_order_trials=sum(v[f"minus_{d}"]["four_trial_observed"] for v in rows),
                    observed_inputs_with_full_order=sum(v[f"minus_{d}"]["four_trial_observed"]>0 for v in rows))
        outputs[cohort]=dict(publicly_eligible=len(rows),summary=summ,rows=rows)
    print(json.dumps(dict(seal_sha256=SEAL,small_field_pairs_independently_checked_by_pari=check_small_groups(outputs),model="Each seed uniform in the whole quadratic coefficient ring conditional only on the specified n. Singular seeds are retained as failures. Four independent seeds in each source. Finite deterministic SHAKE schedules have the measured data shown separately.",cohorts=outputs),indent=2))


if __name__=="__main__":
    main()

