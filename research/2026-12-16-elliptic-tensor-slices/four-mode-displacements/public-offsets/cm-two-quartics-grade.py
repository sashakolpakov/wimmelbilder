"""Postgrade of the actual CM-selected quartic covers and the normalized genus-two quotient."""
import json
from collections import Counter
from hashlib import shake_256
from pathlib import Path
from runpy import run_path
from flint import fmpz,nmod_poly

HERE=Path(__file__).resolve().parent
S=run_path(str(HERE/'cm-two-quartics.py'))


def mul(P,k,a,b,r):
    def add(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P;u,v=Q
        if x==u:
            if (y+v)%r==0:return None
            m=(3*x*x+2*a*x+b)*pow(2*y%r,-1,r)%r
        else:m=(y-v)*pow((x-u)%r,-1,r)%r
        X=(m*m-a-x-u)%r
        return X,(m*(x-X)-y)%r
    T=None
    for bit in bin(k)[2:]:
        T=add(T,T)
        if bit=='1':T=add(T,P)
    return T


def certify_ordinary(r,co):
    a,b,c=[fmpz(x%r) for x in co];rp=fmpz(r)
    for j in range(32):
        stream=shake_256(f'cm-quartic-native/v1/{r}/{a}/{b}/{c}/{j}'.encode()).digest((r.bit_length()+71)//8)
        x=fmpz(int.from_bytes(stream,'big')%r)
        rhs=(((x+a)*x+b)*x+c)%rp
        if rhs.jacobi(rp)!=1:continue
        y=rhs.sqrtmod(rp)
        out=mul((x,y),r+1,a,b,rp)
        if out is not None:
            return dict(point=[int(x),int(y)],multiple=list(map(int,out)),trials=j+1)
    return None


def chi(a,r):
    return int(fmpz(a%r).jacobi(fmpz(r)))


def elliptic_trace(coeff,r,degree):
    h=nmod_poly([u%r for u in coeff],r)
    affine=sum(chi(int(h(i)),r) for i in range(r))
    return -affine-(chi(coeff[-1],r) if degree%2==0 else 0)


def invsqrt(f,lim):
    g=nmod_poly([1],f.modulus());i=1
    while i<lim:
        i=min(i*2,lim)
        g=g.mul_low(3-f.mul_low(g.mul_low(g,i),i),i)*((f.modulus()+1)//2)
    return g


def small_grade(row,p,q):
    rep={}
    for r in (p,q):
        other=p*q//r;n=p*q
        # Exact traces of the original quartics; an independent cubic chart must give the same trace.
        ts=[elliptic_trace(row[key],r,4) for key in ('plus','minus','other_quotient')]
        for t,co in zip(ts,row['cubics']):
            a,b,c=co
            assert elliptic_trace([c,b,a,1],r,3)==t
        a,b,c=row['selected_quotient']
        t0=elliptic_trace([c,b,a,1],r,3)
        assert (t0!=0)==(chi(row['selector']['D'],r)==1)
        x=nmod_poly([0,1],r);D=nmod_poly([v%r for v in row['diagonal']],r)
        trace_curve=elliptic_trace(row['diagonal'],r,6)
        assert trace_curve==ts[2]+t0
        actual_rank=(t0!=0)+(ts[2]!=0)
        records=[]
        for shift in (0,1,2,3):
            H=sum((int(D[i])*x**i*(1-shift*x)**(6-i) for i in range(7)),nmod_poly([],r))
            hasse=H.pow_trunc((r-1)//2,2*r)
            col=(int(hasse[r-2]),int(hasse[2*r-2]))
            assert col==(0,t0%r)
            det=(int(hasse[r-1])*col[1]-int(hasse[2*r-1])*col[0])%r
            if shift==0:
                assert int(hasse[2*r-1])==0
                assert (int(hasse[r-1])!=0)+(col[1]!=0)==actual_rank
            assert (det!=0)==(actual_rank==2)
            series=invsqrt(H,2*n)
            vals=[int(series[j*n-2]) for j in (1,2)]
            native=[int(series[j*other-2]) for j in (1,2)]
            assert vals==[t0*v%r for v in native]
            records.append(dict(shift=shift,column=col,upper_left=int(hasse[r-1]),
                                lower_left=int(hasse[2*r-1]),coefficients=vals,small_coefficients=native))
        rep[str(r)]=dict(source_traces=ts[:2],other_trace=ts[2],selected_trace=t0,rank=actual_rank,arcs=records)
    return rep


def main():
    keys=json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())
    skeys=json.loads((HERE/'cm-formal-section-keys.json').read_text())
    result={}
    for group in ('known','matched','hard','small'):
        totals=Counter();grade={}
        for line in (HERE/f'cm-two-quartics-{group}.jsonl').read_text().splitlines():
            row=json.loads(line); n=row['n']; name=row['name'];totals[row['status']]+=1
            if row['status']!='constructed' or group=='hard':continue
            if group=='small':
                pq=skeys[name]; x=small_grade(row,*pq)
                totals['full_source_ordinary_and_rank_diff']+=int(all(t for v in x.values() for t in v['source_traces']) and len({v['rank'] for v in x.values()})==2)
                totals['rank_diff']+=int(len({v['rank'] for v in x.values()})==2);grade[name]=x
                continue
            pq=list(map(int,keys[str(n)])); assert pq[0]*pq[1]==n
            x={}
            for r in pq:
                sign=chi(row['selector']['D'],r)
                cert=[certify_ordinary(r,co) for co in row['cubics']]
                x[str(r)]=dict(selected_status='ordinary' if sign==1 else 'supersingular',
                               ordinary_certificates=dict(zip(('plus','minus','other'),cert)))
                totals['ordinary_witnesses']+=sum(w is not None for w in cert)
                if sign==1:
                    witness=certify_ordinary(r,row['selected_quotient']);assert witness
                    x[str(r)]['selected_ordinary_certificate']=witness
            assert {v['selected_status'] for v in x.values()}=={'ordinary','supersingular'}
            totals['full_source_ordinary_and_rank_diff']+=int(all(all(v['ordinary_certificates'].values()) for v in x.values()))
            grade[name]=x
        result[group]=dict(totals=totals,rows=grade)
    n=13*79;row=S['construct'](n);assert row['status']=='constructed'
    result['unbalanced_r_equals_one_mod_s']=dict(n=n,curve=row,grade=small_grade(row,13,79))
    (HERE/'cm-two-quartics-grade.json').write_text(json.dumps(result,indent=1)+'\n')
    print({k:v['totals'] for k,v in result.items() if 'totals' in v})


if __name__=='__main__':main()

