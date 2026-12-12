forms(D)={my(V=List());for(a=1,sqrtint((-D)\3),for(b=-a,a,if((b*b-D)%(4*a),next);my(c=(b*b-D)/(4*a));if(a>c||(b<0&&(a==c||abs(b)==a))||gcd(a,gcd(b,c))!=1,next);listput(V,Qfb(a,b,c))));return(Vec(V));}
move(F,D,f,up)={my(a=component(F,1),b=component(F,2),c=component(F,3));if(gcd(a,f)!=1,for(t=1,f,if(gcd(a+b*t+c*t^2,f)==1,a=a+b*t+c*t^2;b=b+2*c*t;break)));if(gcd(a,f)!=1,error("representative"));my(v=lift(if(up,Mod(b/2,a)*f,Mod(b/2,a)/f)),dst=if(up,D*f^2,D));return(qfbred(Qfb(a,2*v,(4*v^2-dst)/(4*a))));}
pow(F,e)=qfbred(qfbpow(F,e));
expo2(n)={my(v=valuation(n,2),q=n/2^v);if(v==0,return(0));return(q*lift(1/Mod(q,2^v)));}
test(D,f,c)={my(V=forms(D),X=forms(D*f^2),M=Map(),d=valuation(c,2),e=expo2(c),eactual=expo2(#X),hits=0);
if(#X!=c*#V,error("kernel order"));for(i=1,#V,my(k=pow(V[i],2^20),h=pow(k,2^d));mapput(M,Str(h),k));if(#M==1,error("no nontrivial odd test"));
for(i=1,#X,my(z=X[i],key=Str(move(z,D,f,0)));if(!mapisdefined(M,key),next);my(k=mapget(M,key),base=move(k,D,f,1),u=qfbred(qfbcomp(z,pow(base,-2^d))));if(pow(u,e)!=pow(z,eactual),error("component mismatch"));hits++);
print([D,f,c,#V,#X,#M,hits]);}
test(-440,13,13-kronecker(-440,13));test(-440,55,55);test(-2184,11,11-kronecker(-2184,11));test(-2184,91,91);quit
