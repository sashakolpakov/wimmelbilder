inertia(id,p,d,h,k) = {
 my(s=ffgen(Mod(1,p)*(x^2-d),'s),a=k^2-2*h-d,b=h^2+2*h*d,c=-h^2*d,E,EB,ET,Z,B,R,nB,nT,card,odd,Q,l);
 EB=ellinit([0,b,0,a*c,c^2],p);
 ET=ellinit([0,d*b,0,d^2*a*c,d^3*c^2],p);
 E=ellinit([0,b*s^0,0,a*c*s^0,c^2*s^0]);
 Z=[(-h*d+k*h*s),k*h^2*s];B=[Mod(0,p),Mod(c,p)];R=[Mod(-d*h^2,p),Mod(-k*h^2*d^2,p)];
 nB=ellcard(EB);nT=2*p+2-nB;
 if(ellcard(ET)!=nT,error("twist Hasse complement"));
 card=nB*nT;
 odd=card\2^valuation(card,2);Q=ellmul(E,Z,odd);l=0;
 while(#Q>1,l++;if(l>valuation(card,2),error("unexpected 2-part"));Q=elladd(E,Q,Q));
 print(id,"|",p,"|",l,"|",ellorder(EB,B,nB),"|",ellorder(ET,R,nT),"|",nB,"|",nT);
}
