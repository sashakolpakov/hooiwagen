"""Exact two-trace reconstruction over an inert prime, using PARI/GP."""

from pathlib import Path
import subprocess


REPLAY = r"""
qconj(x)=barof(ev(x))-(x-ev(x));
trq(x)=x+qconj(x);
pairingrow(x)=[trq(qm(x,ii)),trq(qm(x,z))];
probe(x)=qm(qm(x,tprobe),qconj(x));
setinert(deg,prime)={
  setup(deg); p=prime; d=n/4; ss=halfz+1/halfz; ii=z^(n/2); kk=qm(ii,z); tprobe=z-1/z;
  my(hp=Mod(1,p)*minpoly(ss,'y)); ck(polisirreducible(hp),"prime not inert");
  ff=ffgen(hp,'v); hcos=vector(d,j,if(j==1,1,2*polchebyshev(j-1,1,ff/2)));
  ck(!issquare(-hred(tau)) && qm(tprobe,tprobe)==-tau,"nonsplit right probe");
};
hred(x)=sum(j=1,d,polcoef(lift(x),2*(j-1))*hcos[j])+0*ff;
hlift(x)=subst(liftall(x.pol),'v,ss);
normalize(v)={for(i=1,#v,if(v[i],return(v/v[i])));error("zero projective vector")};
dot(x,y)=sum(i=1,#x,x[i]*y[i]);

\\ Projective null vectors in the trace-zero Hamilton basis i,J,iJ.
conic(l1,l2,z1,z2)={
  my(y,M,U,V,A,B,C,dis,rt,out=List());
  if(!z1 && !z2,
    M=matker(matrix(2,3,i,j,if(i==1,l1[j],l2[j])));
    ck(matsize(M)[2]==1,"dependent probes");y=M[,1];
    return(if(dot(y,y),[],[normalize(y)])));
  M=matker(Mat(z2*l1-z1*l2));ck(matsize(M)[2]==2,"ratio plane");
  U=M[,1];V=M[,2];A=dot(V,V);B=2*dot(U,V);C=dot(U,U);
  if(!A,
    listput(out,normalize(V));if(B,listput(out,normalize(U-C/B*V)),ck(C!=0,"isotropic plane")),
    dis=B^2-4*A*C;
    if(issquare(dis,&rt),listput(out,normalize(U+(-B+rt)/(2*A)*V));
       if(rt,listput(out,normalize(U+(-B-rt)/(2*A)*V)))));
  select(y->dot(l1,y)||dot(l2,y),Set(Vec(out)));
};

localtest()={
  my(k=listcreate(),nulls=List(),zero=0*ff,one=ff^0);
  for(i=0,p^d-1,listput(k,sum(j=0,d-1,(i\p^j%p)*ff^j)));
  k=Vec(k);
  for(i=1,#k,for(j=1,#k,my(v=[one,k[i],k[j]]~);if(!dot(v,v),listput(nulls,v))));
  for(j=1,#k,my(v=[zero,one,k[j]]~);if(!dot(v,v),listput(nulls,v)));
  my(vs=Set(Vec(nulls)),special=vs[1],rows=matker(Mat(special~)));
  my(l1=rows[,1]~,l2=rows[,2]~,degenerate=0,most=0);
  ck(#vs==p^d+1,"finite nilpotent conic");
  for(i=1,#vs,my(a=dot(l1,vs[i]),b=dot(l2,vs[i]),evals=conic(l1,l2,a,b));
    my(brute=select(y->if(!a && !b,!dot(l1,y) && !dot(l2,y),
                    (dot(l1,y)||dot(l2,y)) && b*dot(l1,y)==a*dot(l2,y)),vs));
    ck(evals==brute,"all-conic comparison");
    if(!a && !b,degenerate++;ck(#evals==1,"zero-trace candidate"));
    most=max(most,#evals));
  ck(degenerate==1 && most<=2,"degenerate count");
  print("local q=",p^d," conic_points=",#vs," max_candidates=",most," both_zero_unique=",degenerate);
};

stdrows()=[[-2*ff^0,0*ff,0*ff],[0*ff,-2*ff^0,0*ff]];
lift_y(v)=hlift(v[1])*ii+hlift(v[2])*z+hlift(v[3])*kk;
rightideal(env,v)={
  my(action=env^-1*ql(lift_y(v))*env);ck(denominator(action)==1,"left action");
  my(ker=matker(Mod(action,p)),basis=mathnf(matconcat([p*id,lift(ker)])));
  ck(abs(matdet(basis))==p^(2*d),"one-sided index");env*basis;
};
onratio(v,rat)={my(meas=pairingrow(probe(elt(v~))),ab=apply(hred,meas));
  if(rat==[0,0],!ab[1] && !ab[2],(ab[1]||ab[2]) && rat[2]*ab[1]==rat[1]*ab[2]);};

\\ For prime norm p inert in E/H any point on a selected E-line must
\\ generate its full O_E-ideal. Verify that ideal and its absolute square.
linewords(parent,bb,Y)={
  my(ker=matkerint((ql(Y)-mult(bb)*qr(tprobe))*parent));
  if(matsize(ker)[2]==0,return([]));ck(matsize(ker)[2]==n/2,"intertwiner");
  my(line=parent*ker,x0=elt(line[,1]),eb=matrix(n,n/2,i,j,col(tprobe^(j-1))[i]));
  my(te=ql(x0)*eb,iv=(te~*te)^-1*te~,J=bas(iv*line));
  ck(te*(iv*line)==line && abs(matdet(J))==abs(matdet(iv*line)),"E-line coordinates");
  my(ei=idealhnf(ebnf,ecoord^-1*J),gen=bnfisprincipal(ebnf,ei,1));
  if(gen[1]!=0,return([]));
  my(aa=nfbasistoalg(ebnf,gen[2]));ck(idealhnf(ebnf,aa)==ei,"generator identity");
  aa=subst(lift(aa),'y,tprobe);
  my(unit=bb/(qn(x0)*aa*barof(aa)),pv=(eb~*eb)^-1*eb~*col(unit));
  ck(eb*pv==col(unit),"central unit belongs to E");
  my(uu=Mod(Polrev(pv,'y),ebnf.pol));if(idealhnf(ebnf,uu)!=matid(n/2),return([]));
  my(rt=nfroots(ebnf,'x^2-uu),out=List());
  for(j=1,#rt,my(w=qm(x0,aa*subst(lift(rt[j]),'y,tprobe)));
    ck(inside(parent,col(w)) && qn(w)==bb && probe(w)==Y,"field generator");
    listput(out,Vec(col(w))));
  Set(Vec(out));
};

freecase()={
  setinert(8,3);localtest();my(parent=id,env=mo,bb=p+0*z);
  my(words=Set(apply(v->Vec(v),select(v->qn(elt(v))==bb,ball(id,id,p)))));
  my(w=1+ii+z,Y=probe(w),zz=pairingrow(Y),ab=apply(hred,zz),rr=stdrows(),ls=conic(rr[1],rr[2],ab[1],ab[2]));
  my(all=List());for(j=1,#ls,my(sub=rightideal(env,ls[j]),found=prescribed(sub,bb));
    for(i=1,#found,if(inside(parent,found[i]~) && onratio(found[i],ab),listput(all,found[i]))));
  my(expected=select(v->onratio(v,ab),words));ck(Set(Vec(all))==expected,"right-ideal search");
  ebnf=bnfinit(minpoly(tprobe,'y),1);ecoord=matrix(n/2,n/2,i,j,polcoef(ebnf.zk[j],i-1));
  my(a=-zz[1]/2,b=-zz[2]/2,cf=-(trq(qm(Y,kk)))/2);
  ck(cf^2==bb^2*tau-a^2-b^2,"global quadratic");
  my(HP=nfinit(minpoly(ss,'y)),hm=matrix(n,d,i,j,col(ss^(j-1))[i]));
  my(rad=(hm~*hm)^-1*hm~*col(bb^2*tau-a^2-b^2));
  my(hroots=nfroots(HP,'x^2-Mod(Polrev(rad,'y),HP.pol)),full=List());
  for(j=1,#hroots,my(y=a*ii+b*z+subst(lift(hroots[j]),'y,ss)*kk);
    my(found=linewords(parent,bb,y));for(i=1,#found,listput(full,found[i])));
  ck(Set(Vec(full))==select(v->pairingrow(probe(elt(v~)))==zz,words),"two full traces");
  my(vals=List(),rset=Map());
  for(c=-4*p,4*p,for(e=-4*p,4*p,if(c^2+2*e^2<=16*p^2,listput(vals,c+e*ss))));
  for(j=1,#vals,mapput(rset,hred(vals[j]),1));
  my(finite=Vec(Mat(rset)[,1]),menu=Map());
  for(j=1,#finite,for(i=1,#finite,my(ls0=conic(rr[1],rr[2],finite[j],finite[i]));
    for(k=1,#ls0,mapput(menu,ls0[k],1))));
  my(all2=List(),dirs=Vec(Mat(menu)[,1]));
  for(k=1,#dirs,my(found=prescribed(rightideal(env,dirs[k]),bb));
    for(i=1,#found,if(inside(parent,found[i]~),listput(all2,found[i]))));
  ck(Set(Vec(all2))==words,"generated traces recover full norm shell");
  print("free n=8 p=3 input_trace_values=",#vals," distinct_right_ideals=",#dirs," recovered_shell=",#words,
        " supplied_ratio_ideals=",#ls," ratio_words=",#expected," full_trace_words=",#Set(Vec(full)));
};

nonprincipal()={
  setinert(32,3);my(nf=nfinit(pol),cc=matrix(n,n,i,j,polcoef(nf.zk[j],i-1)));
  my(ps=vector(4,j,idealhnf(nf,193,'x-[94,154,99,39][j])));
  my(parent=cc*idealdiv(nf,idealdiv(nf,ps[1],ps[2]),idealdiv(nf,ps[3],ps[4])));
  my(refl=matrix(n,n,i,j,col((-1/z)^(j-1))[i]),e=parent*matkerint((refl-id)*parent));
  my(env=bas(matconcat(vector(n/2,j,mult(elt(e[,j]))*mo))));
  ck(denominator(parent^-1*qr(tprobe)*parent)==1 && denominator(env^-1*qr(tprobe)*env)==1,"right E action");
  my(x0);for(j=1,n,my(v=elt(parent[,j]));
    if(denominator(parent[,j])>1 && hred(qn(v))!=0,x0=v;break));
  ck(type(x0)=="t_POLMOD","nonintegral seed");my(w=qm(1+ii+z,x0),bb=qn(w),Y=probe(w));
  ck(qn(1+ii+z)==p && bb==p*qn(x0) && inside(parent,col(w)) && inside(mo,col(Y)),"nonprincipal witness");
  my(zz=pairingrow(Y),ab=apply(hred,zz),rr=stdrows(),ls=conic(rr[1],rr[2],ab[1],ab[2]));
  my(yes=sum(j=1,#ls,inside(rightideal(env,ls[j]),col(w))));ck(yes==1,"local image of fractional word");
  print("nonprincipal n=32 p=3 residue_size=",p^d," all_projective_lines=",p^d+1,
        " supplied_ratio_ideals=",#ls," containing_supplied_word=",yes," prime_exponent=1");
};

freecase();
nonprincipal();
"""


def main():
    source = Path(__file__).with_name("quaternion_norm_ideals.gp").read_text()
    library, entry, _ = source.rpartition("\nsetup(8);")
    if not entry:
        raise RuntimeError("Cannot locate the entry point of the quaternion replay.")
    result = subprocess.run(["gp", "-fq", "-s", "256000000"], input=library + REPLAY,
                            text=True, capture_output=True, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    print(result.stdout, end="")


if __name__ == "__main__":
    main()
