\\ Fixed illustrative N; search uses only N, native classes and public helper primes.
default(parisize,"128M");
N=77; cv=[2,3,5];
liftprime(m,a,L=0)={my(r=lift(Mod(a,m)),v=r+max(0,ceil((L+1-r)/m))*m);while(!isprime(v),v+=m);v;};
\\ Force TWO prime atoms on the first A.
p1=17; q1=liftprime(8*N,chinese(Mod(1,8),Mod(cv[1]/Mod(p1,N),N)),p1); A=p1*q1;
\\ Pick first atom of second helper with NEGATIVE symbols at both first atoms.
p2=41;while(!isprime(p2)||p2==q1||kronecker(p2,p1)!=-1||kronecker(p2,q1)!=-1,p2+=8);
m2=8*N*A;a2=lift(chinese(chinese(Mod(1,8),Mod(cv[2],N)),Mod(1,A)));q2=liftprime(m2,Mod(a2,m2)/Mod(p2,m2),p2);B=p2*q2;
\\ Single final atom, using explicit all-old-unit conditions.
m3=m2*B;a3=lift(chinese(Mod(1,8*A*B),Mod(cv[3],N)));C=liftprime(m3,a3);
v=[A,B,C]; atoms=[[p1,q1],[p2,q2],[C]];
for(i=1,3,if(v[i]%N!=cv[i],error("native mismatch"));for(j=1,i-1,if(v[i]%v[j]!=1,error("forward mismatch"));for(t=1,#atoms[i],if(kronecker(v[j],atoms[i][t])!=1,error("reverse mismatch")))));
count=0;mx=0;
for(mask=0,63,my(labels=digits(mask,4),u=[1,1,1],h=mask);for(i=1,3,my(k=h%4);h=h\4;if(k,u[k]*=v[i]));my(M=matdiagonal([u[1],u[2],-u[3]]),z=qfsolve(M));if(type(z)!="t_COL"||z~*M*z!=0,error("whole conic",mask));mx=max(mx,logint(vecmax(abs(z)),2)+1);count++);
print("{\"N\":",N,",\"native_classes\":",cv,",\"helper_atom_lists\":",atoms,",\"reverse_symbols_on_first_two_atoms\":",[kronecker(p2,p1),kronecker(p2,q1),kronecker(q2,p1),kronecker(q2,q1)],",\"valid_ternary_assignments\":",count,",\"max_solution_coefficient_bits\":",mx,"}");
