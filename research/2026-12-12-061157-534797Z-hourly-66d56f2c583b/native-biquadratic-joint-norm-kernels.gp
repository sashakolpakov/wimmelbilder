\\ Exact finite diagnostic for joint ideal norms and the native scalar map.
\\ GP class coordinates and certified class groups serve only as a reference.

subfield_basis(field,subfield,sub_root)={
  return(matrix(4,2,i,j,
    nfalgtobasis(field,subst(lift(subfield.zk[j]),variable(subfield.pol),sub_root))[i]));
}

relative_norm_ideal(field,subfield,sub_root,ideal,automorphism)={
  my(product=idealmul(field,ideal,nfgaloisapply(field,automorphism,ideal)));
  my(embedding=subfield_basis(field,subfield,sub_root));
  my(solutions=matkerint(concat(embedding,-product)));
  return(mathnf(solutions[1..2,]));
}

extend_ideal(field,subfield,sub_root,ideal)={
  my(basis=subfield_basis(field,subfield,sub_root)*idealhnf(subfield,ideal));
  return(idealadd(field,basis[,1],basis[,2]));
}

two_torsion_ideals(field)={
  my(rank=#field.cyc,representatives=List());
  for(mask=0,2^rank-1,
    my(ideal=idealhnf(field,1));
    for(i=1,rank,
      if(bittest(mask,i-1)&&field.cyc[i]%2==0,
        ideal=idealmul(field,ideal,idealpow(field,field.gen[i],field.cyc[i]/2))));
    listput(representatives,ideal));
  return(Vec(representatives));
}

native_unit_rep(field,ideal,N)={
  ideal=idealhnf(field,ideal);
  ideal*=denominator(ideal);
  \\ A finite enumeration suffices for these six diagnostic fields.
  for(index=1,15^4,
    my(element=ideal*vector(4,j,(index\15^(j-1))%15)~);
    if(element==0,next);
    my(candidate=idealdiv(field,element,ideal));
    if(gcd(idealnorm(field,candidate),N)==1,return(candidate)));
  error("diagnostic coefficient search exhausted");
}

test(native_primes)={
  my(w=#native_primes,N=prod(i=1,w,native_primes[i]));
  my(field=bnfinit(x^4+4*N*x^2+N^2),B1=bnfinit(x^2+2*N),B2=bnfinit(x^2+6*N));
  my(z=Mod(x,field.pol),sqrt_three=-z^2/N-2,theta1=(sqrt_three-1)*z,theta2=sqrt_three*theta1);
  my(aut1=lift((1-sqrt_three)*theta1/2),aut2=-aut1);
  if(!bnfcertify(field)||!bnfcertify(B1)||!bnfcertify(B2),error("class certification"));
  if(field.disc!=2304*N^2,error("quartic discriminant"));

  my(all_two=Map(),kernel=Map(),predicted=Map(),tags=Map());
  for(mask=0,2^w-1,
    my(d=prod(i=1,w,if(bittest(mask,i-1),native_primes[i],1)));
    my(I1=idealadd(B1,d,Mod(x,B1.pol)),I2=idealadd(B2,d,Mod(x,B2.pol)));
    my(P1=extend_ideal(field,B1,theta1,I1),P2=extend_ideal(field,B2,theta2,I2));
    my(key=Str(bnfisprincipal(field,P1,0)),r=lift(chinese(Mod(-1,d),Mod(1,N/d))));
    if(Str(bnfisprincipal(field,P2,0))!=key,error("extension fields differ"));
    mapput(predicted,key,min(r,N-r)));

  my(candidates=two_torsion_ideals(field));
  for(i=1,#candidates,
    my(I=candidates[i],key=Str(bnfisprincipal(field,I,0)));
    if(mapisdefined(all_two,key),next);
    mapput(all_two,key,1);
    I=native_unit_rep(field,I,N);
    my(J1=relative_norm_ideal(field,B1,theta1,I,aut1));
    my(J2=relative_norm_ideal(field,B2,theta2,I,aut2));
    my(E1=bnfisprincipal(B1,J1,3),E2=bnfisprincipal(B2,J2,3));
    if(E1[1]==0 && E2[1]==0,
      my(b1=polcoef(lift(nfbasistoalg(B1,E1[2])),0));
      my(b2=polcoef(lift(nfbasistoalg(B2,E2[2])),0));
      my(r=lift(Mod(b1,N)/b2));
      if(r^2%N!=1,error("native signature"));
      mapput(kernel,key,min(r,N-r));
      mapput(tags,min(r,N-r),1)));

  if(Mat(kernel)!=Mat(predicted)||#kernel!=2^(w-1)||#tags!=#kernel,
    error("incorrect fiber or sign"));
  print([N,field.no,#all_two,#kernel,Vec(Mat(tags)[,1])]);
}
test([5,7]);
test([5,11]);
test([7,11]);
test([11,13]);
test([5,7,11]);
test([5,7,11,13]);
quit
