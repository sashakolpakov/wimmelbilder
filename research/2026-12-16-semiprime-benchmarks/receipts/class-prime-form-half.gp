\\ A checked square-root extractor for proper primitive forms of D = -k n == 1 mod 4.
\\ signs[i] selects the written qfbprimeform(D,primes[i]) or its conjugate.
\\ Return [1,proper divisor] or [2,square root of prod(primes) mod n].
\\ The diagnostic variant adds [a,x,y], with generator x+y*(1+sqrt(D))/2.
cpf_ideal(f)={
  my(v=Vec(f));
  [v[1],-((v[2]+1)\2); 0,1]
};
cpf_elem_prod(X,Y,m)={
  [X[1]*Y[1]-m*X[2]*Y[2], X[1]*Y[2]+X[2]*Y[1]+X[2]*Y[2]]~
};
cpf_ideal_prod(A,B,m)={
  mathnf(Mat([cpf_elem_prod(A[,1],B[,1],m),cpf_elem_prod(A[,1],B[,2],m),
              cpf_elem_prod(A[,2],B[,1],m),cpf_elem_prod(A[,2],B[,2],m)]))
};
cpf_norm(X,m)=X[1]^2+X[1]*X[2]+m*X[2]^2;
class_half_forms_witness(n,k,forms,H)={
  my(D=-k*n,v=Vec(H),m,a,g,J=matid(2),U=1,W,L,lv,hbar,
     A,B,C,F,red,w,T,root);
  if(n<=1 || k<=0 || D%4!=1,error("need n>1, k>0 and -kn=1 mod 4"));
  if(#v!=3 || v[1]<=0 || gcd(v)!=1 || v[2]^2-4*v[1]*v[3]!=D,
     error("half must be a primitive positive form of discriminant -kn"));
  m=(1-D)\4;
  W=qfbpow(H,0);
  for(i=1,#forms,
    L=forms[i];lv=Vec(L);
    if(#lv!=3 || lv[1]<=0 || gcd(lv)!=1 || gcd(lv[1],D)!=1 || lv[2]^2-4*lv[1]*lv[3]!=D,
       error("invalid oriented integral ideal form"));
    J=cpf_ideal_prod(J,cpf_ideal(L),m);
    U*=lv[1];W=qfbred(qfbcomp(W,L)));
  if(qfbred(qfbpow(H,2))!=qfbred(W),error("uncertified squareclass half"));
  a=v[1];g=gcd(a,n);
  if(g>1 && g<n,return([1,g,[]]));
  if(g==n,
    H=Qfb(v[3],-v[2],v[1]);v=Vec(H);a=v[1];
    if(gcd(a,n)!=1,error("primitive half has no unit alternate")));
  hbar=cpf_ideal(Qfb(v[1],-v[2],v[3]));
  J=cpf_ideal_prod(cpf_ideal_prod(J,hbar,m),hbar,m);
  T=matdet(J);
  if(T!=U*a^2,error("wrong ideal norm"));
  A=cpf_norm(J[,1],m);C=cpf_norm(J[,2],m);B=cpf_norm(J[,1]+J[,2],m)-A-C;
  if(A%T || B%T || C%T,error("nonintegral normalized ideal norm form"));
  F=Qfb(A\T,B\T,C\T);
  lv=Vec(F);
  if(lv[2]^2-4*lv[1]*lv[3]!=D,error("wrong norm-form discriminant"));
  red=qfbredsl2(F);
  if(Vec(red[1])[1]!=1,error("certified half did not give a principal ideal"));
  w=J*red[2][,1];
  if(cpf_norm(w,m)!=T,error("shortest vector did not generate ideal"));
  root=lift(Mod(2*w[1]+w[2],n)/Mod(2*a,n));
  if((root^2-U)%n,error("numerical root verification"));
  [2,root,[a,w[1],w[2]]]
};
class_half_forms_root(n,k,forms,H)={
  my(v=class_half_forms_witness(n,k,forms,H));
  [v[1],v[2]]
};
class_half_witness(n,k,primes,H,{signs=0})={
  my(D=-k*n,axes=#primes,forms=List(),q,L,lv);
  if(n<=1 || k<=0 || D%4!=1,error("need n>1, k>0 and -kn=1 mod 4"));
  if(signs==0,signs=vector(axes,i,1));
  if(#signs!=axes || #Set(primes)!=axes,error("distinct written primes and one sign per prime required"));
  for(i=1,axes,
    q=primes[i];
    if(q<2 || !isprime(q) || kronecker(D,q)!=1 || abs(signs[i])!=1,
       error("invalid split prime or orientation"));
    L=qfbprimeform(D,q);lv=Vec(L);
    if(lv[1]!=q,error("wrong norm-prime representative"));
    if(signs[i]==-1,L=Qfb(q,-lv[2],lv[3]));
    listput(forms,L));
  class_half_forms_witness(n,k,Vec(forms),H)
};
class_half_root(n,k,primes,H,{signs=0})={
  my(v=class_half_witness(n,k,primes,H,signs));
  [v[1],v[2]]
};
