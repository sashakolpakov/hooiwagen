\\ Exact replay at n=128, from the two physical columns in check_canonical_first_shell.py.
\\ Run: gp -q -s 256000000 check_dyadic_graph.gp
\\ graph0 and graph2 retain [modulus, centered H, integral compiler basis, minimum].
require(b,msg)=if(!b,error(msg));
upper(t)=[1,t;0,1];
lower(t)=[1,0;t,1];
l1poly(t)=vecsum(abs(Vec(lift(t))));
qpoly(t)=vecsum(apply(x->x^2,Vec(lift(t))));

\\ Coefficientwise nearest multiple of 1/D. One constant-coefficient change
\\ makes the numerator a unit modulo (2,1-X), also for a zero parameter.
oddround(t,D)={
  my(p=lift(t),a=Polrev(apply(v->round(D*v),Vecrev(p))));
  if(subst(a,x,1)%2==0,a+=1);
  require(subst(a,x,1)%2,"parameter is a nonunit");
  return(a)
};

respoly(t,modulus,pol)=Mod(lift(Mod(1,modulus)*lift(t)),pol);
unitinverse(t,bits,pol,nn)={
  my(inv=Mod(1,pol),z=respoly(t,2,pol),j=1);
  \\ In the dyadic residue algebra z^n=z(1)=1 for a unit.
  forstep(h=1,logint(nn,2),1,z=respoly(z*z,2,pol));
  require(z==1,"bad residue unit");
  z=respoly(t,2,pol);
  for(h=1,logint(nn,2),inv=respoly(inv*z,2,pol);z=respoly(z*z,2,pol));
  require(respoly(t*inv,2,pol)==1,"bad mod-two inverse");
  while(j<bits,
    j=min(2*j,bits);
    inv=respoly(inv*(2-t*inv),2^j,pol)
  );
  require(respoly(t*inv,2^bits,pol)==1,"bad Newton inverse");
  return(inv)
};

compile(pref)={
  my(nn=128,pp=257,c=514,scale=128*c,pol=x^nn+1,X=Mod(x,pol));
  my(delta=1-X^2,ddinv=sum(j=0,nn/2-1,X^(2*j))/2);
  my(idem=sum(j=0,nn-1,lift(Mod(nn,pp)^(-1)*Mod(3,pp)^(-j))*X^j));
  my(F=4*(1+X^2)+X^pref,tilt=1+X-F/128);
  my(crt=[pp,1-idem;-1,idem/pp],base=matdiagonal([delta,ddinv])*crt);
  my(T=upper(tilt)*base,Tinv,pars,C=lower(1),orig,got,err,eps,safe);
  my(precision=16,D,m,Q,bits,graph,unit,hinv,H,centered,equalindex);
  my(oldmin=0,best,winner,residues,opbits,floorcount=0);
  my(phys,source,images,price,oldprice,pick,checkbits);
  require(delta*ddinv==1 && matdet(T)==1,"physical determinant");
  require(denominator(lift(scale*T),1)==1,"physical grade denominator");
  Tinv=[T[2,2],-T[1,2];-T[2,1],T[1,1]];
  pars=[0,-1,tilt+delta,-ddinv,delta-1,1,-pp,-1,1-idem/pp];
  m=#pars;
  orig=C;
  for(j=1,m,orig=orig*if(j%2,upper(pars[j]),lower(pars[j])));
  require(orig==T,"incorrect exact alternating word");
  \\ Every normalized source coordinate lies in scale^-1 R. Its squared
  \\ grades differ by at least scale^-2, and the old minimum is below 3.
  safe=1/(32*scale^2);
  while(1,
    D=2^precision; graph=C;
    for(j=1,m,
      my(a=Mod(oddround(pars[j],D),pol));
      graph=graph*if(j%2,[D,a;0,D],[D,0;a,D])
    );
    got=graph/D^m; err=got*Tinv-matid(2);
    eps=sum(i=1,2,sum(j=1,2,l1poly(err[i,j])));
    if(eps<safe,break);
    precision*=2
  );
  require(0<eps && (1-eps)^2/scale^2>12*eps,"relative margin too narrow");
  bits=2*precision*m; Q=2^bits;
  require(matdet(graph)==Q && denominator(lift(graph),1)==1,"integral determinant");
  unit=graph[1,2];
  require(lift(subst(lift(unit),x,1))%2==1,"no unit in second first-row entry");
  hinv=unitinverse(unit,bits,pol,nn);
  H=respoly(graph[2,2]*hinv,Q,pol);
  for(j=1,2,require(respoly(graph[2,j]-H*graph[1,j],Q,pol)==0,"graph congruence"));
  require(respoly(H,2,pol)==1,"H is not one in R/2R");
  \\ The column lattice has ordinary index |N(det)|=Q^n. The syndrome
  \\ map (x,y)->y-Hx mod Q is onto, of exactly the same index.
  equalindex=Q^nn;
  require(logint(equalindex,2)==bits*nn,"index certificate");
  centered=Mod(Polrev(apply(z->if(2*z>Q,z-Q,z),
                    Vecrev(lift(H),nn))),pol);
  require(respoly(centered-H,Q,pol)==0,"centered multiplier");

  \\ Exhaust all original floor candidates, transported by the two column
  \\ matrices. The original fixture's exclusion of fractional tags and other
  \\ grades is proved independently in FREE_CANONICAL_BLOCK_FLOOR.md.
  residues=vector(2*nn,i,lift(Mod(3,pp)^(i-1)));
  forstep(i=0,2*nn-1,2,forstep(j=1,2*nn-1,2,
    if((residues[i+1]+residues[j+1])%pp!=4,next);
    floorcount++;
    phys=[X^i+X^j-F/128,1]~; source=Tinv*phys;
    require(denominator(lift(source),1)==1 && T*source==phys,"floor preimage");
    oldprice=qpoly(phys[1])+1;
    images=graph*source; price=qpoly(images[1])+qpoly(images[2]);
    require(respoly(images[2]-H*images[1],Q,pol)==0,"transported graph word");
    if(!oldmin || oldprice<oldmin,oldmin=oldprice;winner=[i,j]);
    if(!best || price<best,best=price;pick=[i,j],require(price!=best,"new tie"))
  ));
  require(floorcount==64 && oldmin==47913/128^2 && winner==pick,"winner mismatch");
  require(pick==if(pref==0,[0,1],[2,183]),"unexpected floor winner");
  opbits=logint(1/eps,2); checkbits=logint(best,2)+1;
  print("pref=",pref," factors=",m," precision=",precision," Q=2^",bits,
    " index=2^",bits*nn," H(17) mod 65537=",lift(subst(lift(centered),x,Mod(17,65537))));
  print("  relative operator error <= 2^-",opbits,"; floor cases=",floorcount,
    " winner=",pick,"; graph minimum bits=",checkbits,"; orbit size=",2*nn);
  return([Q,centered,graph,best])
};

graph0=compile(0);
graph2=compile(2);
