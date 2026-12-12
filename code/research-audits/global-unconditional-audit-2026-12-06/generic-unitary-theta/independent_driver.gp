\\ Exact rational ellipsoid enumeration, with both signs.
visit(level,slack)={nodes++;
  if(!level,listput(hits,reduction*coords);return());
  my(off=sum(i=level+1,#coords,tri[level,i]*coords[i]));
  my(b=denominator(off),a=numerator(off),r=sqrtint(floor(slack*b^2/tri[level,level])));
  for(i=ceil((-r-a)/b),floor((r-a)/b),
    coords[level]=i;visit(level-1,slack-tri[level,level]*(i+off)^2));
};
ball(gram,cap)={nodes=0;
  reduction=qflllgram(gram);if(abs(matdet(reduction))!=1,error("nonunimodular reduction"));
  tri=qfgaussred(reduction~*gram*reduction);
  coords=vector(matsize(gram)[1])~;hits=List();visit(#coords,cap);Vec(hits);
};

G=[485809,222343,345015,112419;222343,101762,157905,51452;345015,157905,245026,79839;112419,51452,79839,26015];V=ball(G,2);
print([0,nodes,vector(#V,k,Vec(V[k]))]);
G=[289,0,277,12;0,289,12,12;277,12,266,12;12,12,12,1];V=ball(G,2);
print([1,nodes,vector(#V,k,Vec(V[k]))]);
G=[49,0,42,7,35,21,20,22;0,49,7,35,21,14,1,26;42,7,38,11,33,20,18,23;7,35,11,27,20,13,4,22;35,21,33,20,35,21,15,27;21,14,20,13,21,14,9,17;20,1,18,4,15,9,9,10;22,26,23,22,27,17,10,24];V=ball(G,2);
print([2,nodes,vector(#V,k,Vec(V[k]))]);
quit;
