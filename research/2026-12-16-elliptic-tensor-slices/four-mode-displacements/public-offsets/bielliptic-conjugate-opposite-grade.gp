\\ Independent elliptic group verification. The runtime driver appends grade() calls.
must(b, tag) = if(!b,error(tag));

indexhit(ax,by,id,p,ori,scale) = {
 my(M=Map(),jj,rows,w);
 for(j=1,#by\scale,
   if(j%2 && #by[scale*j]>1,
     w=Str(by[scale*j][1]);
     if(mapisdefined(M,w,&rows),mapput(M,w,concat(rows,[j])),mapput(M,w,[j]))
   )
 );
 forstep(i=2,#ax\scale,2,
   if(#ax[scale*i]>1,
     w=Str(ax[scale*i][1]);
     if(mapisdefined(M,w,&rows),
       for(v=1,#rows,
         jj=rows[v];
         print("hit|",id,"|",p,"|",ori,"|",scale,"|",i,"|",jj,"|",if(ax[scale*i]==by[scale*jj],1,-1));
       )
     )
   )
 );
}

grade(id,p,d,h,k,cap,upto) = {
 my(chi=kronecker(d,p),s,E,T,ta,tb,tc,U,V,A,B,C,Za,Zb,R,Bx,Zx,cc,XS,YS,z,zb,aa,bb,lim=min(upto,4*cap),base,rx);
 if(chi==1,s=sqrt(Mod(d,p));base=Mod(1,p),s=ffgen(Mod(1,p)*(x^2-d),'s);base=s^0);
 must(s^2==d,"quadratic root");
 ta=k^2-2*h-d;tb=h^2+2*h*d;tc=-h^2*d;
 E=ellinit([0,tb*base,0,ta*tc*base,tc^2*base]);
 U=[(-h*d+k*h*s)*base,k*h^2*s];V=[(-h*d-k*h*s)*base,-k*h^2*s];
 must(ellisoncurve(E,U)&&ellisoncurve(E,V),"native points");
 Bx=[0*base,tc*base];Zx=[-h^2*base,-k*h^2*s];
 must(elladd(E,U,V)==Bx,"rational trace");
 must(ellsub(E,U,V)==Zx,"anti-invariant difference");
 must(elladd(E,Bx,Zx)==ellmul(E,U,2),"twice point");
 must(ellsub(E,Bx,Zx)==ellmul(E,V,2),"twice conjugate");
 T=ellinit([0,Mod(d*tb,p),0,Mod(d^2*ta*tc,p),Mod(d^3*tc^2,p)]);
 R=[Mod(-d*h^2,p),Mod(-k*h^2*d^2,p)];
 must(ellisoncurve(T,R),"rational twist");
 aa=ellmul(E,Zx,2);bb=ellmul(T,R,2);
 must(if(#aa==1,#bb==1,aa[1]*d==bb[1] && aa[2]*d*s==bb[2]),"doubled twist check");
 if(chi<0,must(U[1]^p==V[1]&&U[2]^p==V[2],"Frobenius conjugacy"));
 XS=vector(lim);YS=vector(lim);z=[0];zb=[0];
 for(i=1,lim,z=elladd(E,z,U);zb=elladd(E,zb,V);XS[i]=z;YS[i]=zb;
   if(#z==1||#zb==1,print("nonfinite|",id,"|",p,"|",i))
 );
 for(sc=1,2,
   rx=min(lim,2*cap*sc);
   aa=vector(rx,i,XS[i]);bb=vector(rx,i,YS[i]);
   indexhit(aa,bb,id,p,1,sc);
   if(chi==1,indexhit(bb,aa,id,p,2,sc))
 );
 print("pass|",id,"|",p,"|",chi,"|",lim);
}
