d=4;
n=4;
mode=3;
node_limit=100000;
soft_deadline=1796600772774;
original=[11,4,0,-4;4,11,4,0;0,4,11,4;-4,0,4,11];
h=[11,4,0,-4;4,11,4,0;0,4,11,4;-4,0,4,11];
basis=[1,0,0,0;0,1,0,0;0,0,1,0;0,0,0,1];
tri=[11,4/11,0,-4/11;0,105/11,44/105,16/105;0,0,979/105,4/11;0,0,0,89/11];
fischer=[4,89/22,-178/105,-89/22;89/22,64/121,12193/2310,178/121;-178/105,12193/2310,-5696/11025,7921/2310;-89/22,178/121,7921/2310,-356/121];
enabled=1;
delta=7921;
lowerq=10;
roota=89;
grid_content=1;
prefix=[22, 2, 2, 2];
best=11;
winner=[1, 0, 0, 0]~;
checkpoint_temp="/Users/sasha/morerumor/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/run/tiny-marked-11-4/mode-3/checkpoint.tmp";
checkpoint_move="/bin/mv -f /Users/sasha/morerumor/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/run/tiny-marked-11-4/mode-3/checkpoint.tmp /Users/sasha/morerumor/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/run/tiny-marked-11-4/mode-3/checkpoint.json";
\\ All four modes use the same fixed ascending integer visit order.
\\ The prelude supplies exact prepared matrices, limits, and checkpoint paths.
\\ Work counters: nodes, candidates, child calls, grid tests, tighter caps,
\\ grid rejects, Fischer tests, Fischer rejects, determinant rejects,
\\ improvements, nonzero leaves, checkpoint publications, energy rejects,
\\ affine-tail updates, Fischer-tail updates, global-grid tightenings.
counts=vector(16);coords=vector(d)~;r=vector(d);affine=vector(d);cross=vector(d);
stopped=0;certified=0;mode_start=getwalltime();
publish()={
  counts[12]++;
  my(fd=fileopen(checkpoint_temp,"w"));
  filewrite(fd,Str([best,Vec(winner),counts]));fileclose(fd);
  if(system(checkpoint_move)!=0,error("atomic checkpoint rename failed"))
};
global_done()={
  if(mode && grid_content*floor((best-1)/grid_content)<lowerq,
    counts[9]++;certified=1;return(1));
  0
};
visit(level,used,qtail,cp)={
  counts[1]++;
  if(counts[1]>node_limit,stopped=1;return());
  if(getwalltime()>soft_deadline,stopped=2;return());
  my(bound=best-1);
  if(mode,
    my(newbound=grid_content*floor(bound/grid_content));
    if(newbound<bound,counts[16]++);bound=newbound);
  if(used>bound,counts[13]++;return());
  if(!level,
    if(coords==0*coords,return());
    counts[11]++;
    if(used<=0 || coords~*h*coords!=used,error("leaf energy identity"));
    if(used<best,
      my(nextwinner=basis*coords);
      if(nextwinner~*original*nextwinner!=used,error("original witness identity"));
      best=used;winner=nextwinner;counts[10]++;publish();global_done());
    return());
  if(mode>=2,
    counts[4]++;
    my(modulus=prefix[level]);
    for(i=1,level,modulus=gcd(modulus,h[i,i]+2*affine[i]));
    if(modulus<=0,error("invalid affine energy modulus"));
    my(newbound=qtail+modulus*floor((bound-qtail)/modulus));
    if(newbound<bound,counts[5]++);bound=newbound;
    if(bound<used,counts[6]++;return()));
  if(mode && bound<lowerq,counts[9]++;return());
  my(remaining=bound-used);
  if(mode==3 && enabled,
    counts[7]++;
    my(room=bound^2-roota);
    if(room<0,counts[9]++;return());
    my(cmax=sqrtint(room\2),a=sum(i=1,level,cross[i]^2/tri[i,i]),gap=abs(cp)-cmax);
    if(a<0 || remaining<0,error("negative Fischer budget"));
    if(gap>0,
      my(test=gap^2-4*a*remaining-remaining^2/2);
      if(test>0 && test^2>8*a*remaining^3,counts[8]++;return())));
  my(off=sum(i=level+1,d,tri[level,i]*coords[i]),den=denominator(off),num=numerator(off));
  my(rad=sqrtint(floor(remaining*den^2/tri[level,level])));
  my(lo=ceil((-rad-num)/den),hi=floor((rad-num)/den));
  for(value=lo,hi,
    counts[2]++;coords[level]=value;r[level]=value+off;
    my(total=used+tri[level,level]*r[level]^2);
    if(total>best-1,counts[13]++;next);
    my(nextq=0,nextcp=0);
    if(mode>=2,
      nextq=qtail+h[level,level]*value^2+2*value*affine[level];
      for(i=1,level-1,affine[i]+=h[i,level]*value;counts[14]++));
    if(mode==3 && enabled,
      nextcp=cp+2*r[level]*cross[level]+fischer[level,level]*r[level]^2;
      for(i=1,level-1,cross[i]+=fischer[i,level]*r[level];counts[15]++));
    counts[3]++;visit(level-1,total,nextq,nextcp);
    if(mode>=2,for(i=1,level-1,affine[i]-=h[i,level]*value;counts[14]++));
    if(mode==3 && enabled,for(i=1,level-1,cross[i]-=fischer[i,level]*r[level];counts[15]++));
    if(stopped || certified,return()));
  coords[level]=0;r[level]=0
};
main()={
  if(!global_done(),visit(d,0,0,0));
  if(winner~*original*winner!=best,error("final incumbent mismatch"));
  print("result=",[if(stopped,"incomplete","complete"),best,Vec(winner),counts,stopped,certified,getwalltime()-mode_start]);
};
iferr(main(),err,print("ERROR=",Str(err));quit(1));
