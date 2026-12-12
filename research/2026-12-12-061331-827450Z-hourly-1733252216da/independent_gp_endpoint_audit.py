"""Use GP class composition, exhaustive forms and rank-two ideal minima for the fixed endpoint panel."""
import json
import math
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path


GP = r"""
default(parisizemax,2^30);
forms(D)={my(V=List());for(a=1,sqrtint(abs(D)\3),forstep(b=-a+(a%2),a,2,if((b*b-D)%(4*a),next);my(c=(b*b-D)/(4*a));if(a>c||((abs(b)==a||a==c)&&b<0)||gcd(a,gcd(b,c))!=1,next);listput(V,[a,b,c])));return(Vec(V));}
fraw(v)=Qfb(v[1],v[2],v[3]);
mul(i,j)=mapget(mp,Vec(qfbred(qfbcomp(fraw(V[i]),fraw(V[j])))));
inv(i)=mapget(mp,Vec(qfbred(qfbpow(fraw(V[i]),-1))));
id(v,conj)=[v[1],-v[2]/2;0,if(conj,-1,1)];
mult(A,B)={my(C=matrix(2,4));for(i=1,2,for(j=1,2,C[,2*i+j-2]=[A[1,i]*B[1,j]-s*N*A[2,i]*B[2,j],A[1,i]*B[2,j]+A[2,i]*B[1,j]]~));return(mathnf(C));}
tag(k,l,r)={my(key=[k,l,r],out);if(mapisdefined(cache,key,&out),return(out));my(v=V[k],a=v[1],b=v[2],c=v[3],t=0);while(gcd(a+b*t+c*t^2,N)!=1,t++);v=[a+b*t+c*t^2,b+2*c*t,c];a=v[1];
my(I=id(v,0),J=mult(mult(I,I),mult(id(V[l],1),id(V[r],1))),m=V[l][1]*V[r][1],G=J~*[1,0;0,s*N]*J,Z=qfminim(G,a^2*m,1,2)[3]);if(matsize(Z)[2]!=1,error("empty principal minimum"));my(z=J*Z[,1]);if(z[1]^2+s*N*z[2]^2!=a^2*m,error("principal norm"));out=lift(Mod(z[1],N)/a);if((out^2-m)%N,error("native square"));out=min(out,N-out);mapput(cache,key,out);return(out);}
prepare(expected,src,key,pool)={V=forms(-4*s*N);if(V!=expected,error("form inventory"));mp=Map();cache=Map();for(i=1,#V,mapput(mp,V[i],i));sq=vector(#V,i,mul(i,i));sf=select(i->sq[i]==key,[1..#V]);if(sf!=src||key!=if(vecmax(sq)==1,1,vecmin(select(t->t!=1,sq))),error("source or public key"));
for(j=1,#pool,if(kronecker(-s*N,pool[j])!=1,error("prime split")));aux=mapget(mp,Vec(qfbred(Qfb(2,0,s*N/2))));if(aux==1||mul(aux,aux)!=1,error("dyadic mark"));h=key;poolset=pool;}
checktransition(anchor,record)={my(cnt=Map(),a=mul(h,inv(anchor)));for(i=1,#sq,my(z=mul(a,sq[i]));mapput(cnt,z,1+if(mapisdefined(cnt,z),mapget(cnt,z),0)));for(t=1,#poolset,my(count=0);for(i=1,#V,if(V[i][1]==poolset[t],count+=if(mapisdefined(cnt,i),mapget(cnt,i),0)));if(count!=record[t],error("rational transitions")));}
cell(anchor,genus)={if(vecmin(vector(#sq,i,mul(anchor,sq[i])))!=genus,error("cell label"));}
edge(anchor,t,cs,tags)={my(need=mul(mul(anchor,t),inv(h)),C=select(i->sq[i]==need,[1..#sq]));if(C!=cs,error("translator fiber"));my(ct=0,sp=0,op=0,changed=0,opp_need=mul(mul(anchor,inv(t)),inv(h)),opp=select(ii->sq[ii]==opp_need,[1..#sq]));
for(i=1,#sf,for(j=1,#C,my(g=sf[i],c=C[j],k=mul(g,c),z=tag(k,anchor,t));if(z!=tags[i][j],error("tag mismatch"));
if(mul(mul(h,inv(t)),sq[c])!=anchor||tag(k,t,anchor)!=z,error("reverse"));
my(ac=mul(c,aux),bc=mul(inv(h),inv(c)));if(sq[ac]!=sq[c]||tag(mul(g,ac),anchor,t)!=z,error("auxiliary"));if(mul(mul(h,t),sq[bc])!=inv(anchor)||tag(mul(g,bc),inv(t),inv(anchor))!=z,error("conjugate"));ct++;
for(jj=1,#C,my(c2=C[jj],k2=mul(g,c2),u=mul(c2,inv(c)),v=lift(Mod(tag(k2,anchor,t),N)/z));if(sq[u]!=1||tag(u,1,1)!=min(v,N-v),error("same-orientation mark"));sp++;changed+=min(v,N-v)!=1);
for(jj=1,#opp,my(c2=opp[jj],u=mul(t,mul(c2,inv(c))),k2=mul(g,c2),v=lift(Mod(tag(k2,anchor,inv(t)),N)/z));if(sq[u]!=1||tag(u,1,1)!=min(v,N-v),error("opposite-orientation mark"));if(c2==mul(c,inv(t))&&min(v,N-v)!=1,error("canonical opposite"));op++;changed+=min(v,N-v)!=1)));
print([ct,sp,op,changed]);}
"""


def is_prime(n):
    return n >= 2 and all(n % k for k in range(2, math.isqrt(n) + 1))


def following(n):
    return next(j for j in range(n + 1, 2*n) if is_prime(j))


def make_commands(row):
    commands = []
    counts = []
    n = row["N"]
    ix = row["index"]
    assert n == ([following(96 * 2**j) * following(96 * 2**j + 16) for j in range(5)] + [17*31*47,17**2*31])[ix]
    assert row["set"] == ("development" if ix in (0,1,5) else "held_out")
    threshold = (math.isqrt(n - 1) // 8) + 1
    assert threshold == row["T"]
    pool = [p for p in range(threshold, 2*threshold+1) if is_prime(p) and math.gcd(p,6*n)==1 and pow(3,(p-1)//2,p)==p-1]
    assert pool == row["pool"]
    wait = Fraction()
    for field in row["groups"]:
        s = field["s"]; V = field["classes"]; sig = field["two_torsion"]
        assert field["D"] == -4*s*n
        y = math.isqrt(4*s*n//3); den = 16*y*(2*y-1).bit_length()*math.isqrt(y).bit_length()
        assert den == field["raw_denominator"]
        local = [p for p in pool if pow(-s*n,(p-1)//2,p)==1]
        assert local == field["prime_order"]
        h, source = field["h"] + 1, [v+1 for v in field["h_fiber"]]
        assert len(source) == sig
        commands.append(f"N={n};s={s};prepare({V},{source},{h},{local});")
        assert sorted(p for c in field["cells"] for p in c["labels"]) == local
        for c in field["cells"]:
            labels = c["labels"]; m = len(labels); b = labels[0]
            orientation = lambda t: [k for k,v in enumerate(V) if v[0]==t]
            assert all(len(orientation(t)) == 2 for t in labels)
            a = min(orientation(b))
            assert c["anchor"] == a
            assert {rec[0] for rec in c["rational_transitions"]} == {i for t in labels for i in orientation(t)}
            for i,record in c["rational_transitions"]:
                assert record == [2*sig if t in labels else 0 for t in local]
                commands.append(f"checktransition({i+1},{record});")
            commands.append(f"cell({a+1},{c['genus']+1});")
            for key,value in {"raw_oriented":Fraction(sig,den),"raw_rational":Fraction(2*sig,den),"raw_any":Fraction(2*sig*m,den),"mean_wait":Fraction(den,2*sig*m)}.items():
                assert Fraction(c[key]) == value
            wait += Fraction(m*Fraction(c["mean_wait"]),len(pool))
            for step in (2,3):
                total=m**step; unique=math.prod(max(0,m-j) for j in range(1,step+1))
                assert c["routes"][str(step)] == dict(paths=total,vertex_repeat=total-unique,return_to_start=m**(step-1))
            assert [f["T"] for f in c["fibers"]] == [i for t in labels for i in orientation(t)]
            pair=mixed=nrows=0
            for f in c["fibers"]:
                assert f["t"]==V[f["T"]][0]
                C = [i+1 for i in f["translators"]]
                hist=f["tags"]
                for column in [*hist,*zip(*hist)]:
                    hh=Counter(column)
                    assert len(hh)==(4 if ix==5 else 2)
                    assert len(set(hh.values()))==1
                for one in hist:
                    pair+=len(one)**2; mixed+=len(one)**2-sum(v*v for v in Counter(one).values());nrows+=len(one)
                commands.append(f"edge({a+1},{f['T']+1},{C},{hist});")
                counts.append((n,nrows))
            assert (pair,mixed)==(c["fresh_pairs"],c["fresh_mixed"])
            for ctrl in ("reverse","conjugate","auxiliary"):
                assert c["controls"][ctrl+"_records"]==nrows and c["controls"][ctrl+"_mixed"]==0
    assert (Fraction(row["mixture_wait"]) if row["mixture_wait"] else 0) == wait
    return commands,counts


def main(directory):
    cls={r["N"]:r for r in json.loads((directory/"classifier.json").read_bytes())}
    out=[]
    for name in ("development","held-out"):
        for row in json.loads((directory/(name+".json")).read_bytes()):
            commands,counts=make_commands(row)
            proc=subprocess.run(["gp","-fq"],input=GP+"\n"+"\n".join(commands)+"\nquit\n",text=True,capture_output=True,check=True)
            err="\n".join(line for line in proc.stderr.splitlines() if "new maximum stack size" not in line)
            assert not err,err
            records=[json.loads(line) for line in proc.stdout.splitlines()]
            assert len(records)==len(counts)
            totals=[sum(x[i] for x in records) for i in range(4)]
            n=row["N"]; diagnostic=cls[n]
            assert diagnostic["pairs"]==sum(totals[1:3]) and diagnostic["mixed"]==totals[3] and diagnostic["terminal_flip"]==totals[0] and diagnostic["flip_mixed"]==0
            out.append(dict(N=n,index=row["index"],partition=name,**dict(zip(("rows","same_pairs","opposite_pairs","mixed"),totals))))
    print(json.dumps(out,indent=2))
if __name__=="__main__":
    main(Path(sys.argv[1]))
