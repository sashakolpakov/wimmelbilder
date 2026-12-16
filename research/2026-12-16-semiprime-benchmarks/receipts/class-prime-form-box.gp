extract_relation(fs,z,vec,n,k,L)={
  my(v=vec,u=1,full,half_shift,powers=[2,3,5],id=qfbpow(fs[1],0),h,endpt,r,tmp,par);
  while(v[1]%2==0 && v[2]%2==0 && v[3]%2==0,v=v/2);
  full=id;half_shift=id;
  for(i=1,3,
    par=v[i]%2;
    full=qfbred(qfbnucomp(full,qfbnupow(fs[i],v[i],L),L));
    half_shift=qfbred(qfbnucomp(half_shift,qfbnupow(fs[i],-(v[i]-par)/2,L),L));
    if(par,u*=powers[i]));
  endpt=qfbnupow(full,E2,L);
  if(endpt==id,
    h=qfbred(qfbnucomp(qfbnupow(full,(E2+1)/2,L),half_shift,L));
    r=inspect_form(h,n,k,u);
    if(!r[1],error("no half-class certificate")),
    while(qfbnupow(endpt,2,L)!=id,endpt=qfbnupow(endpt,2,L));
    tmp=Vec(endpt);r=[0,0];
    for(i=1,3,
      h=gcd(n,[tmp[1],2*tmp[1]-tmp[2],2*tmp[1]+tmp[2]][i]);
      if(h>1 && h<n,r=[1,h];break)));
  [v,u,r[1],r[2]]
};

box_case(n,k)={
  my(D=-k*n,L=max(1,sqrtnint((-D)\4,4)),primes=[2,3,5],fs,z,tab=Map(),key,stored,
     reps,first,cur,todo=List(),seen=Map(),rel,idx,match_count=0,records=List(),s,
     B=32,C=4096,step=E2*2^logint(2*(-D),2),id);
  fs=vector(3,i,qfbred(qfbprimeform(D,primes[i])));
  z=vector(3,i,qfbnupow(fs[i],step,L));
  id=qfbpow(fs[1],0);
  first=qfbred(qfbnucomp(qfbnupow(z[1],-B,L),qfbnupow(z[2],-B,L),L));
  for(a=-B,B,
    cur=first;
    for(b=-B,B,
      key=Vec(cur);
      if(mapisdefined(tab,key,&stored),
        stored[1]++;
        if(#stored[2]<8,stored[2]=concat(stored[2],[[a,b]])),
        stored=[1,[[a,b]]]);
      mapput(tab,key,stored);
      if(b<B,cur=qfbred(qfbnucomp(cur,z[2],L))));
    if(a<B,first=qfbred(qfbnucomp(first,z[1],L))));
  cur=id;
  for(t=0,C,
    if(mapisdefined(tab,Vec(cur),&stored),
      match_count+=stored[1]-(t==0);
      if(#todo<64,for(i=1,#stored[2],
        rel=concat(stored[2][i],[-t]);
        if(rel!=[0,0,0] && #todo<64,
          s=rel;while(s[1]%2==0 && s[2]%2==0 && s[3]%2==0,s=s/2);
          if(!mapisdefined(seen,s),mapput(seen,s,1);listput(todo,s))))));
    if(t<C,cur=qfbred(qfbnucomp(cur,z[3],L))));
  for(i=1,#todo,
    rel=extract_relation(fs,z,todo[i],n,k,L);listput(records,rel);
    if(rel[3]==1,break));
  [match_count,#tab,Vec(records),vector(3,i,Vec(z[i]))]
};
