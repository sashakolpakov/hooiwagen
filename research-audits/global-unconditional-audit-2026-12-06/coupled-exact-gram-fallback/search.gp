\\ Exact strict one-witness tree. Prelude supplies only verified data.
counts=vector(9);coords=vector(d)~;improvements=List();digest=1;
modulus=2^61-1;digest_base=1000003;stop_code=0;frontier=[];
search_start=getwalltime();
emit(tokens)={
  counts[9]++;
  digest=(digest_base*digest+#tokens)%modulus;
  for(i=1,#tokens,digest=(digest_base*digest+tokens[i])%modulus)
};
publish()={
  my(fd=fileopen(checkpoint_temp,"w"));
  filewrite(fd,Str([best,Vec(winner),counts,digest,Vec(improvements)]));
  fileclose(fd);
  if(system(checkpoint_move)!=0,error("atomic checkpoint publication failed"))
};
stop_at(code,level,used)={
  stop_code=code;frontier=[level,Str(used),Vec(coords)];
  emit(concat([6,code,counts[1],level,numerator(used),denominator(used)],Vec(coords)))
};
visit(level,used)={
  if(counts[1]>=node_limit,stop_at(1,level,used);return());
  if(getwalltime()-search_start>=soft_ms,stop_at(2,level,used);return());
  counts[1]++;emit([1,level,numerator(used),denominator(used),best]);
  my(bound=grid*floor((best-1)/grid));
  if(bound<best-1,counts[7]++);
  if(used>bound,counts[5]++;emit([2,level,bound]);return());
  if(!level,
    counts[3]++;
    if(used>0,
      counts[4]++;
      if(denominator(used)!=1 || coords~*h*coords!=used,error("leaf identity"));
      if(used<best,
        my(nextword=basis*coords);
        if(nextword~*original*nextword!=used,error("original word identity"));
        if(used<lower,error("inherited lower bound contradicted"));
        best=used;winner=nextword;counts[8]++;
        listput(improvements,[counts[1],best,Vec(winner),Vec(coords)]);
        emit(concat([5,best],Vec(coords)));publish();
        if(best==lower,stop_at(3,level,used))));
    return());
  my(off=sum(i=level+1,d,tri[level,i]*coords[i]),den=denominator(off),num=numerator(off));
  my(rad=sqrtint(floor((bound-used)*den^2/tri[level,level])));
  my(lo=ceil((-rad-num)/den),hi=floor((rad-num)/den));
  emit([3,level,lo,hi,num,den,bound]);
  if(lo>hi,counts[6]++);
  for(value=lo,hi,
    counts[2]++;coords[level]=value;emit([4,level,value]);
    visit(level-1,used+tri[level,level]*(value+off)^2);
    if(stop_code,return()));
  coords[level]=0
};
main()={
  emit([0,d,grid,best,lower]);publish();
  if(best==lower,stop_at(3,d,0),visit(d,0));
  if(winner~*original*winner!=best,error("final witness identity"));
  emit([7,stop_code,best]);publish();
  print("result=",[stop_code,best,Vec(winner),counts,digest,frontier,Vec(improvements),getwalltime()-search_start])
};
iferr(main(),err,print("ERROR=",Str(err));quit(1));
