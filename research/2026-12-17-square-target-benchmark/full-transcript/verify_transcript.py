import sys, json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
sys.path.insert(0, PARENT)
import square_target_core as p
from sympy import Matrix

def mat(A): return Matrix(A)

def main():
    path=os.path.join(HERE,'transcript.json')
    data=json.load(open(path))
    assert data['schema']=='square-target-full-certificate-transcript-v1'
    ok=True
    for rec in data['records']:
        N=rec['N']; d=rec['degree']; ell=rec['ell']
        (a1,b1),(a2,b2)=rec['points']; r=rec['r']; Q=rec['Q']
        F=[int(x) for x in rec['F']]; A=int(rec['A']); g=[int(x) for x in rec['g']]
        h1=rec['h1']; h2=rec['h2']; v1=rec['v1']; v2=rec['v2']; w=rec['w']
        checks={}
        checks['F_values']=p.eval_hom(F,d,a1,b1)==v1 and p.eval_hom(F,d,a2,b2)==v2
        checks['rQ']=p.eval_hom(F,d,r,Q)==N*(1+2*w)
        checks['irred']=p.parity_f_irreducible(F,d)
        content=0
        for x in F: content=math.gcd(content,abs(x))
        checks['primitive']=content==1
        checks['g_match']=g==p.make_g(F,d)[0]
        checks['disc_match']=rec['disc']==p.disc_f(F,d)
        T0=abs(A*rec['disc'])
        while T0%ell==0: T0//=ell
        checks['T0_match']=T0==rec['T0']
        z1c=[0]*d; z1c[0]=A*a1; z1c[1]-=b1
        z2c=[0]*d; z2c[0]=A*a2; z2c[1]-=b2
        B1=p.ideal_basis([z1c],g); B2=p.ideal_basis([z2c],g)
        checks['B1_match']=B1==mat(rec['B1']); checks['B2_match']=B2==mat(rec['B2'])
        exp1=abs(A)**(d-1)*ell*h1*h1; exp2=abs(A)**(d-1)*ell*h2*h2
        checks['index_identities']=(p.ideal_index(B1)==exp1 and p.ideal_index(B2)==exp2)
        def J_basis(zc,h):
            Bz=p.ideal_basis([zc],g); Bh=p.ideal_basis([[h]+[0]*(d-1)],g)
            return p.hermite_normal_form(Matrix.hstack(Bz,Bh))
        J1=J_basis(z1c,h1); J2=J_basis(z2c,h2)
        checks['J1_match']=J1==mat(rec['J1']); checks['J2_match']=J2==mat(rec['J2'])
        I1s=p.saturate(B1,T0); I2s=p.saturate(B2,T0)
        J1s=p.saturate(J1,T0); J2s=p.saturate(J2,T0)
        checks['I1s_match']=I1s==mat(rec['I1s']); checks['I2s_match']=I2s==mat(rec['I2s'])
        checks['J1s_match']=J1s==mat(rec['J1s']); checks['J2s_match']=J2s==mat(rec['J2s'])
        s=(A*((a1*pow(b1,-1,ell))%ell))%ell
        elt=[0]*d; elt[0]=-s; elt[1]=1
        p_basis=p.ideal_basis([[ell]+[0]*(d-1),elt],g)
        checks['p_basis_match']=p_basis==mat(rec['p_basis'])
        checks['p_index']=p.ideal_index(p_basis)==ell
        def sq(B): return p.ideal_product(B,B,g)
        rhs1=p.ideal_product(p_basis,sq(J1s),g); rhs2=p.ideal_product(p_basis,sq(J2s),g)
        c1=p.hermite_normal_form(I1s)==p.hermite_normal_form(rhs1)
        c2=p.hermite_normal_form(I2s)==p.hermite_normal_form(rhs2)
        checks['certificate']=c1 and c2
        idxs=[p.ideal_index(B) for B in [I1s,I2s,J1s,J2s]]
        checks['coprime']=all(math.gcd(x,T0)==1 for x in idxs)
        checks['sat_indices']=idxs==rec['sat_indices']
        checks['saved_flags']=(rec['idx_ok'] and rec['p_idx_ok'] and all(rec['cert']) and all(rec['coprime']))
        good=all(checks.values())
        ok=ok and good
        print(f"seed {rec['seed']}: {'PASS' if good else 'FAIL'}  checks={checks}")
    print('OVERALL', 'PASS' if ok else 'FAIL')

if __name__=='__main__':
    main()
