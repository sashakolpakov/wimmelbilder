read_word(n,k,primes,v)={
  my(D=-k*n,L=max(1,sqrtnint((-D)\4,4)),fs=List(),id=qfbpow(qfbprimeform(D,primes[1]),0),
     f=id,neg=id,form,tmp,step,last,g,candidates,h,result,u=1);
  for(i=1,#v,if(v[i],
    form=qfbprimeform(D,primes[i]);listput(fs,form);u*=primes[i];
    if(v[i]<0,
      neg=qfbred(qfbnucomp(neg,qfbred(form),L));form=form^-1);
    f=qfbred(qfbnucomp(f,qfbred(form),L))));
  if(u==1,error("empty word"));
  step=qfbnupow(f,E2,L);
  if(step==id,
    h=qfbred(qfbnucomp(qfbnupow(f,(E2+1)/2,L),neg,L));
    result=class_half_forms_root(n,k,Vec(fs),h);
    return([u,result[1],result[2]]));
  for(i=1,logint(2*(-D),2)+1,
    last=step;step=qfbnupow(last,2,L);if(step==id,break));
  if(step!=id,error("input word failed residual"));
  tmp=Vec(last);candidates=[tmp[1],2*tmp[1]-tmp[2],2*tmp[1]+tmp[2]];
  for(i=1,#candidates,g=gcd(candidates[i],n);if(g>1 && g<n,return([u,1,g])));
  [u,0,0]
};
