small_multiple(z,L,B)={
  my(tab=Map(),id=qfbpow(z,0),cur=id,giant,key,idx);
  for(i=0,B-1,
    key=Vec(cur);if(mapisdefined(tab,key,&idx),return(i-idx));
    mapput(tab,key,i);
    cur=qfbred(qfbnucomp(cur,z,L)));
  giant=cur;
  for(j=1,B,
    if(mapisdefined(tab,Vec(cur),&idx),return(j*B-idx));
    if(j<B,cur=qfbred(qfbnucomp(cur,giant,L))));
  0
};

run_residual(n,k,c)={
  my(D=-k*n,L=max(1,sqrtnint((-D)\4,4)),f=qfbred(qfbprimeform(D,c)),id,
     base,z,m,odd,r,j,half,E,step);
  id=qfbpow(f,0);
  base=qfbnupow(f,E2,L);
  z=qfbnupow(base,2^logint(2*(-D),2),L);
  m=small_multiple(z,L,1024);
  if(!m,return([0,0,0,Vec(z)]));
  odd=m>>valuation(m,2);
  if(qfbnupow(z,odd,L)!=id,error("odd multiple validation"));
  E=E2*odd;
  step=qfbnupow(base,odd,L);
  if(step==id,
    half=qfbnupow(f,(E+1)/2,L);
    if(qfbnupow(half,2,L)!=f,error("half class"));
    r=inspect_form(half,n,k,c),
    j=0;while(qfbnupow(step,2,L)!=id,
      j++;if(j>logint(2*(-D),2),error("two-part"));
      step=qfbnupow(step,2,L));
    r=inspect_form(step,n,k,c));
  if(!r[1],error("uncertified clean-twist output"));
  [r[1],r[2],odd,Vec(z)]
};
