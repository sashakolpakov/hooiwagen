\\ Run at the repository root with gp -fq.
read("experiments/exact_gram_ball.gp");

orbit(v,mark) = {
  my(n=#v, a=matrix(n,n), current=v);
  for(i=1,n,a[,i]=current; current=mark*current);
  a;
};

ambient_primitive(orb1,orb2) = {
  my(rows=matconcat([orb1~,orb2~]), basis=mathnf(rows));
  matsize(basis)==matsize(orb1) && abs(matdet(basis))==1;
};

check_rows(gram,mark) = {
  my(n=matsize(gram)[1], ram=matid(n)-mark, ram_inv=ram^-1);
  my(twist=mark^lift(Mod(3,2*n)^-1), minimum=4, cap=2*minimum);
  my(total=0, wins1=0, wins2=0);
  for(j=0,n/2-1,
    my(P=ram^j, Gj=P~*gram*P, words=ball(Gj,cap));
    my(energies=vector(#words,i,(words[i]~*Gj*words[i])));
    my(first=vector(#words,i,orbit(words[i],mark)), second=vector(#words,i,orbit(words[i],twist)));
    my(prices=0, parity_hits=0, bezout_hits=0);
    for(i=1,#words,for(k=1,#words,
      my(cost=energies[i]+energies[k]);
      if(cost>cap,next());
      prices++;
      my(glue=denominator(ram_inv*(words[i]-words[k]))==1);
      my(accepted1=glue && ambient_primitive(first[i],second[k]));
      my(accepted2=ambient_primitive(11*first[i],3*second[k]));
      if(accepted1 || accepted2,
        if(cost!=cap || energies[i]!=minimum || energies[k]!=minimum,error("decoding: ", [j,i,k,cost,energies[i],energies[k],accepted1,accepted2,glue]));
        if((P*words[i])~*gram*(P*words[i])!=minimum,error("original Gram")));
      parity_hits+=accepted1; bezout_hits+=accepted2
    ));
    if(parity_hits!=if(j==1,256,0) || bezout_hits!=if(j==1,256,0),error("branch count"));
    print([j,#words,prices,parity_hits,bezout_hits]);
    total+=prices; wins1+=parity_hits; wins2+=bezout_hits
  );
  print("Priced pairs: ", total, "; optimizing tuples (each formulation): ",[wins1,wins2]);
};


check_fixed_tag(gram,mark,rootmark)={
  my(n=matsize(gram)[1], words=ball(gram,5), tags=ball(matid(n),5));
  my(U=vector(#words,i,orbit(words[i],mark)), V=vector(#tags,i,orbit(tags[i],rootmark)));
  my(affordable=0, nonzero=0, hits=0, originals=Set([]));
  for(i=1,#words,for(k=1,#tags,
    my(e=words[i]~*gram*words[i], f=norml2(tags[k]));
    if(e+f>5,next());
    affordable++;
    if(!e || !f,next());   \\ forced by primitivity at 3 and 5 respectively
    nonzero++;
    if(ambient_primitive(5*U[i],3*V[k]),
      if(e!=4 || f!=1,error("fixed-tag decoding"));
      originals=setunion(originals,Set([words[i]])); hits++
    )
  ));
  if(hits!=256 || #originals!=16,error("fixed tag missed minima"));
  print("Single tag [affordable, both nonzero, optima, distinct payloads]: ",[affordable,nonzero,hits,#originals]);
};

run() = {
  my(n=8, J=matrix(n,n,i,j,if(i==j+1,1,if(i==1 && j==n,-1,0))));
  my(A=2*(matid(n)-J)^-1, S=matid(n));
  for(i=1,n,S[,i]+=(-1)^i*S[,1+(i+2)%n]);
  if(abs(matdet(S))!=1 || denominator(A)!=1,error("bad fixture"));
  my(G=S~*A~*A*S, mark=S^-1*J*S);
  if(mark~*G*mark!=G || mark^n!=-matid(n),error("invalid marked Gram"));
  my(original=ball(G,4));
  if(#original!=17 || sum(i=1,#original,(original[i]~*G*original[i])==4)!=16,error("original minimum"));
  print("j, component words, affordable pairs, parity optima, Bezout optima");
  check_rows(G,mark);
  check_fixed_tag(G,mark,J);
};
run();
