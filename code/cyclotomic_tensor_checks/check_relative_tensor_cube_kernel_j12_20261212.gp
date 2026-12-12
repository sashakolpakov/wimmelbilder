\\ All cosets of the omitted-subfield product, including a genuine relative base F_49.
p=7; e=2; r=6; deg=e*r; Q=p^e; n=p^deg-1; phi=polcyclo(deg,'X); index=subst(phi,'X,p);
g=ffprimroot(ffgen([p,deg],'a));
if(fforder(g)!=n,error("generator"));
base=g^(n/(Q-1)); ax2=g^(n/(Q^2-1)); ax3=g^(n/(Q^3-1));
if(fforder(base)!=Q-1 || fforder(ax2)!=Q^2-1 || fforder(ax3)!=Q^3-1,error("subfields"));
if(ax2^Q==ax2 || ax3^Q==ax3 || ax2^(Q^2)!=ax2 || ax3^(Q^3)!=ax3,error("relative degrees"));
orderH=lcm(Q^2-1,Q^3-1);
if(n/orderH!=index || gcd(n,(Q^2-1)*(Q^3-1))!=orderH,error("kernel size"));
test(E)={
  my(u=g^E, one=g^0, step=vector(r,k,u^(Q^(k-1))));
  my(tape=vector(r,k,one), hits=0);
  for(a=0,index-1,
    my(zero=1);
    for(t=0,r-1,
      my(i2=3*(t%2),i3=(4*t)%6);
      if(tape[1]*tape[t+1] != tape[i2+1]*tape[i3+1],zero=0);
    );
    if(zero != (a*E%index==0),error("cube mismatch ",E," at ",a));
    hits+=zero;
    tape=vector(r,k,tape[k]*step[k]);
  );
  if(hits!=gcd(E,index),error("wrong hit count"));
  hits
};
Es=[1,13,181,2353]; counts=apply(test,Es);
print("{");
print("  \"prime\": ",p,", \"index_j\": ",deg,", \"e\": ",e,", \"base_size\": ",Q,",");
print("  \"relative_axes\": [2, 3], \"ambient_field_size\": ",p^deg,",");
print("  \"base_generator_order\": ",fforder(base),", \"axis_generator_orders\": [",fforder(ax2),",",fforder(ax3),"],");
print("  \"omitted_subgroup_order\": ",orderH,", \"cyclotomic_index\": ",index,",");
print("  \"supplied_exponents\": ",Es,", \"vanishing_cosets\": ",counts,",");
print("  \"cosets_per_exponent\": ",index,", \"paired_embeddings_per_coset\": ",r,",");
print("  \"total_corner_identity_comparisons\": ",#Es*index*r);
print("}");
