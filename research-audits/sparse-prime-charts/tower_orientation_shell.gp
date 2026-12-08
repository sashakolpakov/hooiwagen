\\ Run in repository root. All counts exclude the zero word and include both signs.
read("experiments/exact_gram_ball.gp");
fixture(n,p,q,r,t,expectedMu,expectedShell,expectedBall)={
  for(mask=0,3,
    my(rr=if(bittest(mask,0),lift(Mod(r,p)^-1),r));
    my(tt=if(bittest(mask,1),lift(Mod(t,q)^-1),t));
    my(m=p*q,d=n/2);
    if(lift(Mod(rr,p)^n)!=p-1 || lift(Mod(tt,q)^d)!=q-1,error("bad roots"));
    my(extra=matrix(n,3,i,j,if(j==1,q*lift(Mod(rr,p)^(i-1)),if((i-1)%2==j-2,p*lift(Mod(tt,q)^((i-1)\2)),0))));
    my(h=mathnf(concat(m*matid(n),extra)),g=h~*h);
    if(matdet(h)*p*q^2!=m^n,error("wrong lattice index"));
    my(v=ball(g,m^2),energies=select(u->u>0,apply(w->(w~*g*w)/m^2,v)));
    my(mu=vecmin(energies),shell=#select(u->u==mu,energies));
    if(mu!=expectedMu || shell!=expectedShell || #energies!=expectedBall,error("wrong exact ball"));
    print("degree ",n," mask ",mask," minimum ",mu," signed minimizers ",shell," words through one ",#energies,
      " D4-tensor minimum ",2*mu," signed minimizers ",12*shell);
  );
};
fixture(32,257,193,81,185,173/193,64,256);
fixture(64,641,257,243,81,1,128,128);
quit;
