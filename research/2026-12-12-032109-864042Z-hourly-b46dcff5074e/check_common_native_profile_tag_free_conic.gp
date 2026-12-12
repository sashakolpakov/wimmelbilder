\\ Three whole helpers with the same native square c. Every atom is in the
\\ native squareclass rho and equals 3 modulo 8. Search uses no native factors.
N=77;c=4;rho=2;tau=kronecker(-1,N)*kronecker(rho,N);
crt3(a,b,c) = chinese(chinese(a,b),c);
nextap(m,a,L=0)={my(r=lift(Mod(a,m)),v=r+max(0,ceil((L+1-r)/m))*m);while(!isprime(v),v+=m);v};
ns(p)={my(t=2);while(kronecker(t,p)!=-1,t++);t};
old=1;atoms=List(); vh=List(); U=[1,3,5]; cert=List();
for(i=1,#U,my(s=U[i],h=rho*s^2%N,r=nextap(8*N,chinese(Mod(3,8),Mod(h,N)),if(i==1,0,1000*i)));while(gcd(r,old)!=1||!prod(j=1,#vh,kronecker(vh[j],r)==1),r=nextap(8*N,chinese(Mod(3,8),Mod(h,N)),r));my(m=8*N,a=chinese(Mod(3,8),Mod(c/Mod(h,N),N)));for(j=1,#atoms,my(p=atoms[j]);a=chinese(a,Mod(ns(p)/Mod(r,p),p));m*=p);my(q=nextap(m,a,r));while(q==r,q=nextap(m,a,q));listput(atoms,r);listput(atoms,q);listput(vh,r*q);old*=r*q);
for(i=1,#vh,if(vh[i]%N!=c,error("native mismatch"));for(j=1,i-1,for(l=1,2,if(kronecker(vh[i],atoms[2*j-2+l])!=-1,error("old atom"));if(kronecker(vh[j],atoms[2*i-2+l])!=1,error("new atom")))));for(i=1,#atoms,my(p=atoms[i]);if(p%8!=3||kronecker(tau*N,p)!=1,error("sign"));if(!issquare(Mod(atoms[i]/rho,7))||!issquare(Mod(atoms[i]/rho,11)),error("reference profile")));
for(i=1,#vh-1,for(j=i+1,#vh,for(tag=0,1,my(A=vh[i],B=vh[j],C=if(tag,tau*N,1),G=matdiagonal([A,-B,-C]),v=qfsolve(G));if(type(v)!="t_COL"||v~*G*v!=0,error("nonisotropic"));listput(cert,[i,j,C,vecmax(abs(v))]))));
print("{\"N\":",N,",\"target_c\":",c,",\"rho\":",rho,",\"tau\":",tau,",\"atoms\":",Vec(atoms),",\"signed_and_ordinary_conic_tests\":",Vec(cert),"}");
