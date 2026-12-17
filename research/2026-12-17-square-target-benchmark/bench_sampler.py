import sys, time, math, random, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import square_target_core as p
from sympy import Matrix, nextprime
import sympy as sp

RSA100=1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139

def egcd(A,B):
    old_r,r=A,B; old_s,s=1,0; old_t,t=0,1
    while r:
        q=old_r//r; old_r,r=r,old_r-q*r; old_s,s=s,old_s-q*s; old_t,t=t,old_t-q*t
    return old_r,old_s,old_t

def setup(N, seed=0, d=3, bmax=200):
    M=int(sp.integer_nthroot(N,d)[0]); Q=int(nextprime(3*M//4))
    while Q>M: Q=int(nextprime(Q+1))
    rng=random.Random(seed+999)
    while True:
        r=rng.randrange(M//2+1,3*M//4+1)
        if math.gcd(r,Q)==1: break
    (a1,b1),(a2,b2),ell,delta=p.choose_points(N,d,seed,bmax)
    G1=p.G_eval(a1,b1,r,Q); G2=p.G_eval(a2,b2,r,Q)
    if math.gcd(N,abs(G1))!=1 or math.gcd(N,abs(G2))!=1:
        return None
    s=(a1*pow(b1,-1,ell))%ell
    if (a2*pow(b2,-1,ell))%ell != s:
        return None
    Delta=ell*delta
    Fhat=p.small_affine_solution(Matrix([[r**k*Q**(d-k) for k in range(d+1)]]), Matrix([N]))
    if Fhat is None: return None
    Fhat=[int(x) for x in Fhat]
    F0=None
    for bits in range(1<<d):
        R=[(bits>>j)&1 for j in range(d)]
        GR=p.make_G_R_coeffs(R,d,r,Q); cand=[Fhat[k]+GR[k] for k in range(d+1)]
        if p.parity_f_irreducible(cand,d) and p.eval_hom(cand,d,a1,b1)%2 and p.eval_hom(cand,d,a2,b2)%2:
            F0=cand; break
    if F0 is None: return None
    A1=p.eval_hom(Fhat,d,a1,b1); A2=p.eval_hom(Fhat,d,a2,b2)
    f1=p.eval_hom(F0,d,a1,b1); f2=p.eval_hom(F0,d,a2,b2)
    gg,x,y=egcd(a2,b2); u=x*a1+y*b1
    Mw=abs(G1*G2)
    W=2*Mw
    beta=b1*b2; zeta=b1*a2+a1*b2; chi=a1*a2
    H_base=22528*(beta+1)
    den1=abs(G1)*b1**(d-1); den2=abs(G2)*b2**(d-1)
    num1=2048*(abs(f1)+4*W*abs(A1)); num2=2048*(abs(f2)+4*W*abs(A2))
    H_g1=(num1+den1-1)//den1
    H_g2=(num2+den2-1)//den2
    H_guard=max(H_base,H_g1,H_g2)
    return dict(N=N,d=d,Q=Q,r=r,a1=a1,b1=b1,a2=a2,b2=b2,ell=ell,delta=delta,G1=G1,G2=G2,
                s=s,Delta=Delta,Fhat=Fhat,F0=F0,A1=A1,A2=A2,f1=f1,f2=f2,u=u,Mw=Mw,W=W,
                beta=beta,zeta=zeta,chi=chi,H_guard=H_guard,H_base=H_base,H_g1=H_g1,H_g2=H_g2)

def draw_targets(st, rng):
    # choose small odd z_i; targets v_i = ell*(delta z_i)^2 = Delta*(delta z_i^2)
    ell=st['ell']; delta=st['delta']
    while True:
        z1=rng.choice([1,3,5,7,9,11])
        if z1%ell!=0: break
    while True:
        z2=rng.choice([1,3,5,7,9,11])
        if z2%ell!=0 and z2!=z1: break
    h1=delta*z1; h2=delta*z2
    v1=ell*h1*h1; v2=ell*h2*h2
    return z1,z2,h1,h2,v1,v2

def attempt(st, rng, verbose=False):
    d=st['d']; N=st['N']; Q=st['Q']; r=st['r']
    a1,b1,a2,b2=st['a1'],st['b1'],st['a2'],st['b2']
    ell=st['ell']; delta=st['delta']; G1=st['G1']; G2=st['G2']
    s=st['s']; Delta=st['Delta']; Fhat=st['Fhat']; F0=st['F0']
    A1=st['A1']; A2=st['A2']; f1=st['f1']; f2=st['f2']; u=st['u']
    Mw=st['Mw']; W=st['W']; beta=st['beta']; zeta=st['zeta']; chi=st['chi']
    z1,z2,h1,h2,v1,v2=draw_targets(st,rng)
    # target guard (using H_guard, which is fixed lower bound)
    rhs1=st['H_guard']*abs(G1)*b1**(d-1)//2048
    rhs2=st['H_guard']*abs(G2)*b2**(d-1)//2048
    if abs(v1)>rhs1 or abs(v2)>rhs2:
        return dict(status='target_guard_fail')
    t1=(v1-f1)//2; t2=(v2-f2)//2
    if (t1 - pow(u,d,Delta)*t2)%Delta!=0:
        return dict(status='t_compat_fail')
    E2=Matrix([[a1**k*b1**(d-k) for k in range(d+1)],[a2**k*b2**(d-k) for k in range(d+1)]])
    T=p.small_affine_solution(E2,Matrix([t1,t2]))
    if T is None: return dict(status='no_T')
    T=[int(x) for x in T]
    TrQ=p.eval_hom(T,d,r,Q)
    w0=(TrQ*pow(N,-1,Mw))%Mw
    if w0==0: w0=Mw
    w_min=w0
    if w_min<=W:
        w_min += ((W-w_min)//Mw + 1)*Mw
    K_w=(W+Mw-1)//Mw
    jw=rng.randrange(K_w)
    w=w_min+Mw*jw
    if w>2*W:
        return dict(status='w_reject')
    if (t1-w*A1)%G1!=0 or (t2-w*A2)%G2!=0:
        return dict(status='xi_not_integer')
    xi1=(t1-w*A1)//G1; xi2=(t2-w*A2)//G2
    n=d-1
    if (xi1 - pow(u,n,Delta)*xi2)%Delta!=0:
        return dict(status='xi_compat_fail')
    E3=Matrix([[a1**k*b1**(n-k) for k in range(n+1)],[a2**k*b2**(n-k) for k in range(n+1)]])
    Rc=p.small_affine_solution(E3,Matrix([xi1,xi2]))
    if Rc is None: return dict(status='no_Rc')
    Rc=[int(x) for x in Rc]
    cnote=[Rc[n-j] for j in range(n+1)]
    H_box=max(abs(x) for x in cnote)
    H=max(st['H_guard'],H_box)
    K=(2*H+1+beta-1)//beta
    c0min=-H + ((cnote[0]+H)%beta)
    t0=rng.randrange(K)
    c0=c0min+beta*t0
    if c0>H:
        return dict(status='c0_box_reject')
    u0=(c0-cnote[0])//beta
    c1=cnote[1]-zeta*u0
    c2=cnote[2]+chi*u0
    if abs(c1)>H or abs(c2)>H:
        return dict(status='forced_box_reject')
    cnote_pad=[c0,c1,c2]
    Rc_pad=[cnote_pad[2],cnote_pad[1],cnote_pad[0]]
    GRc=p.make_G_R_coeffs(Rc_pad,d,r,Q)
    F=[F0[k]+2*w*Fhat[k]+2*GRc[k] for k in range(d+1)]
    if p.eval_hom(F,d,a1,b1)!=v1 or p.eval_hom(F,d,a2,b2)!=v2:
        return dict(status='value_fail')
    if p.eval_hom(F,d,r,Q)!=N*(1+2*w):
        return dict(status='rQ_fail')
    if not p.parity_f_irreducible(F,d):
        return dict(status='irred_fail')
    content=0
    for x in F: content=math.gcd(content,abs(x))
    if content!=1:
        return dict(status='content_fail', content=content)
    A=F[d]
    if A%ell==0 or b1%ell==0 or b2%ell==0 or h1%ell==0 or h2%ell==0:
        return dict(status='admission_fail')
    fp=sum(k*F[k]*pow(s,k-1,ell) for k in range(1,d+1))%ell
    if fp==0:
        return dict(status='derivative_fail')
    # certificate
    g,_=p.make_g(F,d)
    disc=p.disc_f(F,d)
    Ttot=abs(A*disc); T0=Ttot
    while T0%ell==0: T0//=ell
    z1c=[0]*d; z1c[0]=A*a1; z1c[1]-=b1
    z2c=[0]*d; z2c[0]=A*a2; z2c[1]-=b2
    B1=p.ideal_basis([z1c],g); B2=p.ideal_basis([z2c],g)
    exp1=abs(A)**(d-1)*ell*h1*h1; exp2=abs(A)**(d-1)*ell*h2*h2
    idx_ok=(p.ideal_index(B1)==exp1 and p.ideal_index(B2)==exp2)
    def J_basis(zc,h):
        Bz=p.ideal_basis([zc],g)
        Bh=p.ideal_basis([[h]+[0]*(d-1)],g)
        return p.hermite_normal_form(Matrix.hstack(Bz,Bh))
    J1=J_basis(z1c,h1); J2=J_basis(z2c,h2)
    I1s=p.saturate(B1,T0); I2s=p.saturate(B2,T0)
    J1s=p.saturate(J1,T0); J2s=p.saturate(J2,T0)
    t=(A*s)%ell
    elt=[0]*d; elt[0]=-t; elt[1]=1
    p_basis=p.ideal_basis([[ell]+[0]*(d-1), elt],g)
    p_idx_ok=(p.ideal_index(p_basis)==ell)
    def sq(B): return p.ideal_product(B,B,g)
    rhs1=p.ideal_product(p_basis,sq(J1s),g)
    rhs2=p.ideal_product(p_basis,sq(J2s),g)
    ok1=(p.hermite_normal_form(I1s)==p.hermite_normal_form(rhs1))
    ok2=(p.hermite_normal_form(I2s)==p.hermite_normal_form(rhs2))
    idxs=[p.ideal_index(B) for B in [I1s,I2s,J1s,J2s]]
    cop=[math.gcd(v,T0)==1 for v in idxs]
    return dict(status='ok', z1=z1,z2=z2, h1=h1,h2=h2, v1=v1,v2=v2, wbits=w.bit_length(),
                Hbits=H.bit_length(), Kbits=K.bit_length(), F=F, A=A, ell=ell, delta=delta,
                discbits=abs(disc).bit_length(), T0bits=T0.bit_length(), idx_ok=idx_ok,
                p_idx_ok=p_idx_ok, cert=(ok1,ok2), coprime=cop, sat_indices=idxs)

def run_field(N, seed=0, max_attempts=200, verbose=False):
    st=setup(N,seed=seed)
    if st is None: return None
    rng=random.Random(seed*7919+17)
    t0=time.time()
    fail_counts={}
    for att in range(1,max_attempts+1):
        res=attempt(st,rng)
        if res['status']=='ok':
            res['attempts']=att; res['time']=time.time()-t0
            res['ell']=st['ell']; res['delta']=st['delta']; res['points']=((st['a1'],st['b1']),(st['a2'],st['b2']))
            return res
        else:
            fail_counts[res['status']]=fail_counts.get(res['status'],0)+1
    return dict(status='exhausted', fail_counts=fail_counts, time=time.time()-t0)

if __name__=='__main__':
    N=RSA100
    nfields=20
    results=[]; t0=time.time()
    for seed in range(nfields):
        res=run_field(N, seed=seed, max_attempts=200)
        results.append(res)
        if res and res['status']=='ok':
            print(f"seed {seed:2d} OK att={res['attempts']:2d} t={res['time']:.3f}s ell={res['ell']} delta={res['delta']} H={res['Hbits']}b K={res['Kbits']}b F={max(abs(x).bit_length() for x in res['F'])}b disc={res['discbits']}b T0={res['T0bits']}b idx={res['idx_ok']} p={res['p_idx_ok']} cert={res['cert']} cop={all(res['coprime'])}")
        else:
            print(f"seed {seed:2d} FAIL",res)
    oks=[r for r in results if r and r.get('status')=='ok']
    print('fields OK',len(oks),'/',nfields,'total time',round(time.time()-t0,3),'avg time',round(sum(r['time'] for r in oks)/len(oks),3) if oks else None)
    if oks:
        print('attempts stats min/avg/max',min(r['attempts'] for r in oks),sum(r['attempts'] for r in oks)/len(oks),max(r['attempts'] for r in oks))
        print('all idx',all(r['idx_ok'] for r in oks),'all p',all(r['p_idx_ok'] for r in oks),'all cert',all(all(r['cert']) for r in oks),'all cop',all(all(r['coprime']) for r in oks))
        print('ell values',[r['ell'] for r in oks])
    # save a compact JSON record
    summary=[]
    for seed,res in enumerate(results):
        if res and res.get('status')=='ok':
            summary.append(dict(seed=seed, status='ok', attempts=res['attempts'], time=round(res['time'],4),
                                ell=res['ell'], delta=res['delta'], Hbits=res['Hbits'], Kbits=res['Kbits'],
                                Fbits=max(abs(x).bit_length() for x in res['F']), discbits=res['discbits'],
                                T0bits=res['T0bits'], idx_ok=res['idx_ok'], p_idx_ok=res['p_idx_ok'],
                                cert=list(res['cert']), coprime=res['coprime'], sat_indices=res['sat_indices'],
                                points=res['points'], z1=res['z1'], z2=res['z2'], wbits=res['wbits']))
        else:
            summary.append(dict(seed=seed, status=res.get('status') if res else 'setup_fail'))
    out=dict(modulus='RSA-100 / ARSE-100', bit_length=N.bit_length(), degree=3, fields=nfields,
             results=summary)
    path=os.path.join(os.path.dirname(os.path.abspath(__file__)),'results.json')
    with open(path,'w') as fh:
        json.dump(out, fh, indent=2)
    print('wrote',path)
