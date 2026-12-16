signed_products(z,L,id)={
  my(cur=[id],len,ext,minus);
  for(i=1,#z,
    len=#cur;ext=vector(3*len);minus=qfbred(z[i]^-1);
    for(j=1,len,
      ext[j]=qfbred(qfbnucomp(cur[j],minus,L));
      ext[len+j]=cur[j];
      ext[2*len+j]=qfbred(qfbnucomp(cur[j],z[i],L)));
    cur=ext);
  cur
};

word_digits(j,len)={my(v=vector(len));for(i=1,len,v[i]=(j%3)-1;j=j\3);v};
word_weight(j,len)={my(w=0);for(i=1,len,if(j%3!=1,w++);j=j\3);w};

ternary_case(n,k)={
  my(D=-k*n,L=max(1,sqrtnint((-D)\4,4)),p=List(),fs,z,E=2^logint(2*(-D),2)*E2,
     d=9,id,left,right,tab=Map(),key,st,total=0,words=List(),h,leftvec,rightvec,s,
     w,ws,hist,one=1,union,invright);
  forprime(l=2,1000,if(kronecker(D,l)==1,listput(p,l));if(#p==2*d,break));
  if(#p!=2*d,error("insufficient split primes"));
  fs=vector(2*d,i,qfbred(qfbprimeform(D,p[i])));
  z=vector(2*d,i,qfbnupow(fs[i],E,L));id=qfbpow(fs[1],0);
  left=signed_products(vector(d,i,z[i]),L,id);
  for(j=1,#left,
    key=Vec(left[j]);w=word_weight(j-1,d);
    if(mapisdefined(tab,key,&st),
      st[1]+=(1<<(32*w));
      if(#st[2]<8,st[2]=concat(st[2],[j-1])),
      st=[1<<(32*w),[j-1]]);
    mapput(tab,key,st));
  left=0;
  invright=vector(d,i,qfbred(z[d+i]^-1));
  right=signed_products(invright,L,id);
  for(j=1,#right,
    if(mapisdefined(tab,Vec(right[j]),&st),
      w=word_weight(j-1,d);total+=st[1]<<(32*w);
      if(#words<64,
        rightvec=word_digits(j-1,d);
        for(i=1,#st[2],if(#words<64,
          leftvec=word_digits(st[2][i],d);s=concat(leftvec,rightvec);
          if(s!=vector(2*d),listput(words,s)))))));
  total--;hist=vector(2*d+1,i,bitand(total>>(32*(i-1)),2^32-1));
  if(hist[1]!=0,error("identity accounting"));
  [Vec(p),hist,Vec(words)]
};
