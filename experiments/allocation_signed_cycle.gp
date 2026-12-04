\\ Exact replay for ALLOCATION_BRANCH_WIDTH.md. Run with gp -fq on this file.
\\ experiments/nonfree_class.py certifies the nonprincipality of orderIdeal.
default(parisizemax, 512M);
check(ok, message) = if(!ok, print("FAILED ",message); quit(1));
field = bnfinit(y^32+1, 1);
rootUnity = Mod(y,y^32+1);
conjugate_f(f) = subst(lift(f), y, 1/rootUnity);
native = idealadd(field,193,y-94);
nativeBar = idealadd(field,193,y-154);
orderIdeal = idealdiv(field,native,nativeBar);
coeff = [3,5,7,8,9,10,12,15];
pos = vector(8,i,idealadd(field,31,y^2+coeff[i]*y-1));
neg = vector(8,i,idealadd(field,31,y^2-coeff[i]*y-1));
increment = vector(8,i,idealdiv(field,pos[i],neg[i]));

classval(A) = bnfisprincipal(field,A,0)[1];
definitely_principal(A) = {
    my(g = nfbasistoalg(field,bnfisprincipal(field,A,1)[2]));
    check(idealhnf(field,g)==idealhnf(field,A), "principal ideal identity failed");
    g;
};
ratio(A,j) = idealdiv(field,A,idealpow(field,increment[1],j));
check(field.cyc==[17],"unexpected proposed class presentation");
seed = lift(Mod(1/classval(increment[1]),17));
digit(A) = lift(Mod(seed*classval(A),17));
weights = vector(8,i,digit(increment[i]));
definitely_principal(idealpow(field,increment[1],17));
for(i=1,8, definitely_principal(ratio(increment[i],weights[i])));
check(digit(orderIdeal)!=0,"missing tie to the certified nonprincipal ideal");
definitely_principal(ratio(orderIdeal,digit(orderIdeal)));

\\ The residue pairs make a negative 8-cycle. Q_i and its conjugate have
\\ inverse roots, with defining quadratics Y^2+c_i Y-1 and Y^2-c_i Y-1.
check(lift(Mod(5,64)^8)==33, "negative cycle expected");
allPrimes = matid(32);
for(i=1,8, allPrimes=idealmul(field,allPrimes,idealmul(field,pos[i],neg[i])));
check(allPrimes==idealhnf(field,31),"wrong prime orbit product");
for(i=1,8, check(idealnorm(field,pos[i])==31^2,"prime norm"));

\\ For target t every solution is offset+lattice*Z^8. At s=1 the
\\ homogenized enumeration uses 1+4||a-(1,...,1)/2||^2 <= 9.
list_allocations(target) = {
    my(lattice=matid(8), offset=vector(8,i,if(i==1,target,0))~);
    my(embedded,reduced,vectors,winners=List());
    lattice[1,1]=17;
    for(i=2,8,lattice[1,i]=-weights[i]);
    embedded=matrix(9,9,i,j,
        if(j<=8,if(i<=8,2*lattice[i,j],0),if(i<=8,2*offset[i]-1,1)));
    reduced=embedded*qflll(embedded);
    vectors=qfminim(reduced~*reduced,9,,2)[3];
    for(j=1,matsize(vectors)[2],
        my(w=reduced*vectors[,j]);
        if(abs(w[9])==1,
            my(a=vector(8,i,(w[i]/w[9]+1)/2));
            check(vecmin(a)>=0 && vecmax(a)<=1 && denominator(a)==1,"digit range");
            check((a*weights~-target)%17==0,"bad class charge");
            listput(winners,a);
        );
    );
    check(#Set(Vec(winners))==#winners,"duplicate allocation");
    Vec(winners);
};

replay(allowed,normValue,label) = {
    my(base=allowed,target,winners,physical=List());
    for(i=1,8,base=idealmul(field,base,neg[i]));
    target=(-digit(base))%17;
    definitely_principal(ratio(base,(-target)%17));
    winners=list_allocations(target);
    my(binaryCount=sum(mask=0,255,(sum(i=1,8,bittest(mask,i-1)*weights[i])-target)%17==0));
    check(#winners==binaryCount && #winners>=1,"independent binary allocation count");
    for(j=1,#winners,
        my(A=base,b,roots,f);
        for(i=1,8,if(winners[j][i],A=idealmul(field,A,increment[i])));
        b=definitely_principal(A);
        roots=nfroots(field,x^2-normValue/(b*conjugate_f(b)));
        check(#roots==2,"positive-unit square");
        f=b*roots[1];
        check(f*conjugate_f(f)==normValue,"wrong realized norm");
        check(idealhnf(field,f)==idealhnf(field,A),"wrong realized ideal");
        check(idealadd(field,A,allowed)==idealhnf(field,allowed),"membership failed");
        listput(physical,f);
    );
    print(label," allocations=",#winners," checked_witnesses=",#physical,
        " squared_length=",polcoef(lift(normValue),0));
    #winners;
};

print("field=32 residual_prime=31 signed_cycle_length=8 class_image=17");
check(17*1000^8>2^4*1001^8,"determinant radius test");
check(replay(orderIdeal,31,"fractional ideal")==15,"unexpected allocation count");
\\ A totally positive generator for P Pbar, independently verified below.
coefHp=[5,0,1,-1,1,-1,0,-3,0,-1,1,0,0,-1,1,1,0,-1,-1,1,0,0,-1,1,0,3,0,1,-1,1,-1,0];
hp=subst(Polrev(coefHp),x,rootUnity);
check(hp==conjugate_f(hp) && polsturm(minpoly(hp),[-oo,0])==0,"positivity");
check(idealhnf(field,hp)==idealmul(field,native,nativeBar),"native real generator");
replay(native,31*hp,"integral native P");
quit;
