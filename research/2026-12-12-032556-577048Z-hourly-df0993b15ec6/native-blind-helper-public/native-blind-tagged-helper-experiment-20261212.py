"""Frozen T=17 helper-prime experiment. Generator receives N,c, never private t.
Python stdlib + PARI/GP. No factor(N) or qfsolve involving N is called.
"""
from pathlib import Path
import ast,hashlib,json,math,random,subprocess,time,traceback
ROOT=Path('/tmp')
PROTOCOL=ROOT/'native-blind-tagged-helper-protocol-20261212.json'
OUT=ROOT/'native-blind-tagged-helper-results-20261212.json'
CFG=json.loads(PROTOCOL.read_text());CAP=CFG['caps']
START=time.monotonic();DEADLINE=START+CAP['total_seconds']


def gp(expression):
    if time.monotonic()>=DEADLINE:raise TimeoutError('total experiment cap')
    s=subprocess.run(['gp','-q','-f','-s','64000000'],input='default(realprecision,200);\n'+expression+'\n',capture_output=True,text=True,timeout=min(CAP['PARI_call_seconds'],max(.1,DEADLINE-time.monotonic())),check=True)
    if s.stderr.strip():raise RuntimeError(s.stderr)
    lines=[x for x in s.stdout.splitlines() if x.strip()]
    assert len(lines)==1,s.stdout
    return ast.literal_eval(lines[0])


def jacobi(a,n):
    assert n>0 and n%2
    a%=n;sign=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):sign=-sign
        a,n=n,a
        if a%4==n%4==3:sign=-sign
        a%=n
    return sign if n==1 else 0


def crt_pair(a,m,b,n):
    assert math.gcd(m,n)==1
    return (a+m*((b-a)*pow(m,-1,n)%n))%(m*n)


def prime_in_class(residue,modulus,excluded):
    assert math.gcd(residue,modulus)==1
    batch=CAP['primality_batch_size'];limit=CAP['AP_prime_candidates_per_prime']
    tested=0
    for start in range(1,limit+1,batch):
        values=[residue+modulus*k for k in range(start,min(limit+1,start+batch))]
        flags=gp('v='+str(values)+';print(vector(#v,i,isprime(v[i])));')
        for k,(value,flag) in enumerate(zip(values,flags),start):
            tested+=1
            if flag and value not in excluded:return value,{'class':residue,'modulus':modulus,'first_multiplier':1,'winning_multiplier':k,'candidates_through_winner':tested,'batch_candidates_evaluated':min(limit,start+batch-1)}
    raise RuntimeError('AP prime-search cap')


def choose_unit_class(modulus,C,known_primes,rng):
    assert modulus%8==0
    for count in range(1,CAP['residue_attempts_per_helper_pair']+1):
        b=1+8*rng.randrange(modulus//8)
        if math.gcd(b,modulus)!=1:continue
        if jacobi(C,b)!=1:continue
        if any(pow(b%p,(p-1)//2,p)!=1 for p in known_primes):continue
        return b,count
    raise RuntimeError('unit residue-search cap')


def generate(N,c,T,rng):
    # This function has no access to t or the private random generator.
    assert N%2 and math.gcd(c,N)==1 and math.gcd(T,N)==1
    C=T*N;M=8*C
    target=crt_pair(c,N,1,8*T)
    b,attemptsA=choose_unit_class(M,C,[],rng)
    p,info1=prime_in_class(b,M,set())
    q,info2=prime_in_class(target*pow(b,-1,M)%M,M,{p})
    A=p*q
    M2=8*C*A;target2=crt_pair(c,N,1,8*T*A)
    b2,attemptsB=choose_unit_class(M2,C,[p,q],rng)
    r,info3=prime_in_class(b2,M2,{p,q})
    s,info4=prime_in_class(target2*pow(b2,-1,M2)%M2,M2,{p,q,r})
    B=r*s
    helpers=[p,q,r,s]
    assert len(set(helpers))==4 and all(x%8==1 for x in helpers)
    assert gp('print('+str([1])+'[1]);')==1 # keep all subsequent validation independent of private state
    assert all(gp(f'print(isprime({x}));')==1 for x in helpers)
    assert A%N==B%N==c and A%T==B%T==1
    assert math.gcd(A*B,C)==1 and all(B%x==1 for x in (p,q))
    assert all(pow(C%x,(x-1)//2,x)==1 for x in helpers)
    assert all(pow(y%x,(x-1)//2,x)==1 for x in (p,q) for y in (r,s))
    assert all(pow(A%x,(x-1)//2,x)==1 for x in (r,s))
    assert B>2*A
    return {'A':A,'B':B,'helper_primes':helpers,'A_bits':A.bit_length(),'B_bits':B.bit_length(),
            'search_modulus_bits':[M.bit_length(),M2.bit_length()],
            'unit_class_attempts':[attemptsA,attemptsB],'AP_searches':[info1,info2,info3,info4],
            'all_primality_and_congruence_checks_pass':True}


def point_report(raw,N,weights):
    assert len(raw)==3 and any(raw)
    g=math.gcd(*raw);point=[x//g for x in raw]
    assert sum(w*x*x for w,x in zip(weights,point))==0
    gs=[math.gcd(x,N) for x in point]
    return {'raw_point':raw,'integer_content':g,'primitive_point':point,'coordinate_gcds':gs,
            'any_coordinate_hit':any(1<d<N for d in gs)}


def regular_seed(N,gen):
    A=gen['A'];B=gen['B'];helpers=gen['helper_primes']
    raw=gp(f'addprimes({helpers});v=qfsolve(matdiagonal([{A},{B},-1]));print(Vec(v));')
    return point_report(raw,N,[A,B,-1])


def signed_seed(N,T,gen):
    A=gen['A'];B=gen['B'];C=T*N;p,q,r,s=gen['helper_primes']
    rootsA=[gp(f'print(lift(sqrt(Mod({-C},{ell})/{B})));') for ell in (p,q)]
    rootsB=[gp(f'print(lift(sqrt(Mod({C},{ell})/{A})));') for ell in (r,s)]
    aroot=crt_pair(rootsA[0],p,rootsA[1],q)
    broot=crt_pair(rootsB[0],r,rootsB[1],s)
    assert (B*aroot*aroot+C)%A==0 and (A*broot*broot-C)%B==0
    assert (A-B)%C==0
    kw=(broot-aroot)*pow(C,-1,B)%B;kl=(-A)*pow(C,-1,B)%B
    cols=[(aroot+C*kw,aroot,1),(A+C*kl,A,0),(C*B,0,0)]
    pivot=next(i for i,v in enumerate(cols) if sum(v)%2)
    base=cols[pivot]
    cols=[tuple(2*x for x in base) if j==pivot else
          tuple(x-y for x,y in zip(v,base)) if sum(v)%2 else v for j,v in enumerate(cols)]
    matrix=[[cols[j][i] for j in range(3)] for i in range(3)]
    gram=[[sum(w*cols[i][k]*cols[j][k] for k,w in enumerate((A,B,C))) for j in range(3)] for i in range(3)]
    for u,v,w in cols:
        assert (u-v)%C==0 and (v-aroot*w)%A==0 and (u-broot*w)%B==0 and (u+v+w)%2==0
    def mat(M):return '['+';'.join(','.join(str(x) for x in row) for row in M)+']'
    data=gp(f'L={mat(matrix)};G={mat(gram)};R=qflllgram(G);H=R~*G*R;z=qfminim(H,,1,2);v=L*R*z[3][,1];print([v~*matdiagonal([{A},{B},{C}])*v,Vec(v)]);')
    norm,raw=data
    assert norm==sum(w*x*x for w,x in zip((A,B,C),raw)) and 0<norm<=2*A*B*C
    assert A*raw[0]**2-B*raw[1]**2==C*raw[2]**2
    out=point_report(raw,N,[A,-B,-C]);out.update(positive_norm=norm,hermite_bound=2*A*B*C,
        helper_certificate_roots={'mod_A':aroot,'mod_B':broot},raw_native_line_verified=(raw[0]-raw[1])%N==0,
        native_factorization_requested=False)
    u,v,w=out['primitive_point']
    if math.gcd(v,N)==1:
        ratio=u*pow(v,-1,N)%N
        assert ratio*ratio%N==1
        g=math.gcd(ratio-1,N)
        out.update(native_ratio=ratio,ratio_equals_prescribed_one=ratio==1,
                   ratio_minus_one_gcd=g,mixed_ratio_hit=1<g<N)
    else:out.update(native_ratio=None,ratio_equals_prescribed_one=None,mixed_ratio_hit=False)
    return out


def main():
    private_rng=random.Random(CFG['private_rng_seed']);helper_rng=random.Random(CFG['helper_rng_seed'])
    rows=[]
    for index,N in enumerate(CFG['native_inputs']):
        begin=time.monotonic();T=CFG['tag_prime'];attempts=0
        while True:
            attempts+=1;t=private_rng.randrange(1,N)
            if math.gcd(t,N)==1:break
        c=t*t%N
        commitment=hashlib.sha256(f'{index}:{N}:{t}'.encode()).hexdigest()
        row={'index':index,'N':N,'T':T,'public_square':c,'private_unit_draws':attempts,'private_root_commitment':commitment,'status':'starting'}
        del t
        try:
            gen=generate(N,c,T,helper_rng);row['generator']=gen
            try:row['regular_seed']=regular_seed(N,gen)
            except Exception as exc:row['regular_seed']={'error':repr(exc)}
            try:row['signed_seed']=signed_seed(N,T,gen)
            except Exception as exc:row['signed_seed']={'error':repr(exc),'traceback':traceback.format_exc()}
            row['status']='generated'
        except Exception as exc:row.update(status='GENERATION_ERROR_OR_CAP',error=repr(exc),traceback=traceback.format_exc())
        row['elapsed_seconds']=time.monotonic()-begin;rows.append(row)
        result={'protocol_sha256':hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                'elapsed_seconds':time.monotonic()-START,'rows':rows,
                'scope':'Fixed finite native-blind helper search. AP prime searches and supplied-helper preprocessing are numerically priced, not assumed quarter-scale; no factor(N) call or qfsolve of a form containing N.'}
        OUT.write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({'N':N,'c':c,'status':row['status'],
          'helper_bits':[(row.get('generator') or {}).get('A_bits'),(row.get('generator') or {}).get('B_bits')],
          'regular_gcds':row.get('regular_seed',{}).get('coordinate_gcds'),
          'signed_gcds':row.get('signed_seed',{}).get('coordinate_gcds'),
          'signed_ratio':row.get('signed_seed',{}).get('native_ratio'),
          'elapsed':row['elapsed_seconds']}),flush=True)
    result['summary']={'attempted':len(rows),'generated':sum(r['status']=='generated' for r in rows),
      'regular_verified':sum('primitive_point' in r.get('regular_seed',{}) for r in rows),
      'regular_hits':sum(r.get('regular_seed',{}).get('any_coordinate_hit',False) for r in rows),
      'signed_verified':sum('primitive_point' in r.get('signed_seed',{}) for r in rows),
      'signed_coordinate_hits':sum(r.get('signed_seed',{}).get('any_coordinate_hit',False) for r in rows),
      'signed_mixed_ratio_hits':sum(r.get('signed_seed',{}).get('mixed_ratio_hit',False) for r in rows)}
    OUT.write_text(json.dumps(result,indent=2)+'\n')
    print('SUMMARY',json.dumps(result['summary']),flush=True)
    print(len(OUT.read_bytes()),hashlib.sha256(OUT.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':main()
