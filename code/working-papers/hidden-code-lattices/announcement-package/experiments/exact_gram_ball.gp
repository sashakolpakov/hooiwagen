\\ Exact rational ellipsoid enumeration, with both signs.
visit(level,slack)={
  if(!level,listput(hits,reduction*coords);return());
  my(off=sum(i=level+1,#coords,tri[level,i]*coords[i]));
  my(b=denominator(off),a=numerator(off),r=sqrtint(floor(slack*b^2/tri[level,level])));
  for(i=ceil((-r-a)/b),floor((r-a)/b),
    coords[level]=i;visit(level-1,slack-tri[level,level]*(i+off)^2));
};
ball(gram,cap)={
  reduction=qflllgram(gram);if(abs(matdet(reduction))!=1,error("nonunimodular reduction"));
  tri=qfgaussred(reduction~*gram*reduction);
  coords=vector(matsize(gram)[1])~;hits=List();visit(#coords,cap);Vec(hits);
};
