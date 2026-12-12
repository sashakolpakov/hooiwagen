\\ Integer resultant checks for the two cofactor examples.
\\ Run: gp -q -f experiments/cofactor_phase_tower.gp
run()={
  my(L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1,F=x^3-x+1);
  my(N=abs(polresultant(x^64+1,L)),B=N^2);
  if(N!=16129 || abs(polresultant(L,subst(L,x,-x)))!=9216,error("Lehmer resultants"));
  if(N^404>=2^6400 || B*25^64>=34^64,error("denominator or norm cutoff"));
  if((201*34)^2>=8*(100*25)^2,error("interpolation threshold"));
  print("n=64 word cofactor norm ",N,", scalar cofactor ",B,", coprime resultant 9216");
  my(rootnorm=1);
  forstep(d=6,10,1,
    my(m=2^d,Nm=abs(polresultant(x^m+1,F)));
    if(Nm*50^m>=69^m,error("individual phase defect")); 
    rootnorm=rootnorm^2*Nm;
    if(d==10 && rootnorm^2<=2^m,error("former global gate should fail"));
    print("degree ",m,", moving defect bits ",logint(Nm,2)+1,", total cofactor bits ",logint(rootnorm,2)+1)
  );
};
run();
