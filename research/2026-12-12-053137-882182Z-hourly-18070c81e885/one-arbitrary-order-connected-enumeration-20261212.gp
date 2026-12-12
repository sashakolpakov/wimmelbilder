admissible(N,l)={my(r=N%8,t=l%8);return(kronecker(l,N)==-1 && (if(r==1,t!=1,if(r==5,t!=5,t!=7))));}
check(N,l)={
  my(m=N*l,D=if(m%4==3,-m,-4*m),B=Map(),I=qfbred(qfbprimeform(D,l)),E=qfbred(Qfb(1,D%2,(D%2-D)/4)),C=List(),h=0,two=0,hit=0);
  for(a=1,sqrtint(abs(D)\3),for(b=-a,a,if((b*b-D)%(4*a),next);my(c=(b*b-D)/(4*a));if(a>c,next);if((abs(b)==a || a==c) && b<0,next);if(gcd(a,gcd(b,c))!=1,next);
  my(f=Qfb(a,b,c),k=qfbred(qfbpow(f,2)));mapput(B,Str(k),1);listput(C,f);h++));
  my(K=if(D%2,[E,I],[E,I,qfbred(qfbprimeform(D,2)),qfbred(qfbcomp(I,qfbprimeform(D,2)))]));
  if(#Set(K)!=#K,error("dependent generators"));
  for(i=2,#K,if(mapisdefined(B,Str(K[i])),error("nontrivial synchronized square")));
  my(native=2^(#factor(N)[,1]-1));if(sum(i=1,#C,qfbred(qfbpow(C[i],2))==E)!=native*#K,error("kernel rank"));my(H2=2^valuation(h,2));
  for(i=1,#C,my(f=C[i]);if(qfbred(qfbpow(f,H2))!=E,next);two++;
    if(f==E,next);
    my(v=f);while(qfbred(qfbpow(v,2))!=E,v=qfbred(qfbpow(v,2)));
    if(!setsearch(Set(K),v),hit++));
  if(two!=H2 || hit!=H2-#K,error("count conflict ",[N,l,D,h,H2,two,hit,Vec(K),Vec(C)]));
  return(1);
}
nfields=0;forvec(x=[[0,2],[0,2],[0,1]],my(N=5^x[1]*7^x[2]*11^x[3]);if(N<30 || issquare(N) || max(x[1],x[2])<2,next);forprime(l=5,23,if(admissible(N,l),nfields+=check(N,l))));print(nfields);quit
