\\ Modulus-only prime-ideal powering for fundamental D=-kn, with certificates.
odd_exponent(B)={my(E=1);forprime(l=3,B,E*=l^logint(B,l));E};
E1=odd_exponent(256);
E2=odd_exponent(4096);

inspect_form(f,n,k,c)={
  my(v=Vec(f),a=v[1],b=v[2],u,w,g);
  if(a>1 && (a==abs(b) || a==v[3]),
    w=if(a==abs(b),a,2*a-b);
    g=gcd(n,w);
    if(g>1 && g<n,return([1,g])));
  g=gcd(2*a,n);
  if(g>1 && g<n,return([1,g]));
  for(y=1,sqrtint(4*c/3),
    w=4*c*a^2-k*n*y^2;
    if(w>=0 && issquare(w,&u),
      g=lift(Mod(u,n)/Mod(2*a,n));
      if(g^2%c==0 && g==0,error("nonunit target"));
      if((g^2-c)%n,error("root verification failed"));
      return([2,g])));
  [0,0]
};

run_case(n,k,c)={
  my(D=-k*n,L=max(1,sqrtnint((-D)\4,4)),f=qfbred(qfbprimeform(D,c)),base,step,z,r,g,
     prior=[],roots=List(),E,half,stages=0,nforms=0,namb=0,nprincipal=0);
  for(stage=1,2,
    E=if(stage==1,E1,E2);
    base=if(stage==1,qfbnupow(f,E1,L),qfbnupow(prior,E2/E1,L));
    prior=base;stages++;
    step=base;
    for(j=0,12,
      nforms++;
      z=Vec(step);if(z[1]==1,nprincipal++;if(j==0,
          half=qfbnupow(f,(E+1)/2,L);
          if(qfbnupow(half,2,L)!=f,error("half-class check"));
          r=inspect_form(half,n,k,c);
          if(!r[1],error("unresolved certified half"));
          if(r[1]==1,return([r[2],Vec(roots),stages,nforms,namb,nprincipal]));
          listput(roots,r[2]));
        break);
      if(abs(z[2])==z[1] || z[1]==z[3],namb++);
      r=inspect_form(step,n,k,c);
      if(r[1]==1,return([r[2],Vec(roots),stages,nforms,namb,nprincipal]));
      if(r[1]==2,listput(roots,r[2]));
      if(j<12,step=qfbnupow(step,2,L))));
  [0,Set(Vec(roots)),stages,nforms,namb,nprincipal]
};
