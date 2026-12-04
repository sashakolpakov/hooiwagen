\\ Run with gp -fq experiments/conductor_band_content.gp.
\\ Recover all primitive conductor-band allocations from one native field norm.
default(parisizemax,512M);
check(ok,msg)=if(!ok,print("FAILED ",msg);quit(1));
field=bnfinit(y^32+1,1);
lowerRoot=Mod(y,y^32+1);
xi=Mod(x,x^256+1);
bar_f(a)=subst(lift(a),y,1/lowerRoot);
dagger(f)=sum(j=0,poldegree(f),bar_f(polcoef(f,j))*x^(poldegree(f)-j));
monic(f)=f/pollead(f);
word(f)=sum(j=0,poldegree(f),subst(lift(polcoef(f,j)),y,xi^8)*xi^j);
bar_k(a)=subst(lift(a),x,1/xi);
native_prime=7681;
native_root=lift(znprimroot(native_prime)^((native_prime-1)/512));
check(isprime(native_prime) && Mod(native_root,native_prime)^256==-1,"native prime/root");
native_eval(w)=subst(lift(w),x,Mod(native_root,native_prime));
qword(w)=sum(j=0,255,polcoef(lift(w),j)^2);
contents(f) = {
    my(c=idealhnf(field,0));
    for(j=0,poldegree(f),c=idealadd(field,c,polcoef(f,j)));
    c;
};
principal_witness(I) = {
    my(ans=bnfisprincipal(field,I,1));
    if(ans[1]!=0*ans[1],return(0));
    my(a=nfbasistoalg(field,ans[2]));
    check(idealhnf(field,a)==idealhnf(field,I),"principal generator certificate");
    a;
};
pp=idealadd(field,193,y-94);
ppbar=idealadd(field,193,y-154);
ratio=idealdiv(field,pp,ppbar);
check(isprime(193) && Mod(94,193)^32==-1 && Mod(94*154,193)==1,"split roots");
\\ A unitary element of ratio would have degree-32 squared coefficient norm 1.
\\ For z=193*x all residual Fourier evaluations except at 154 vanish. Thus
\\ z_i mod 193=t*94^i. For t=0, x integral would be a signed root outside P.
center193(n)=lift(Mod(n+96,193))-96;
mins=Set(vector(192,t,sum(i=0,31,center193(t*Mod(94,193)^i)^2)));
check(mins==[83183,95342,121011] && mins[1]>193^2,"nonintegral unitary vector bound");
check(idealnorm(field,ratio)==1 && idealhnf(field,idealmul(field,ratio,ppbar))==pp,"ratio ideal");
\\ The totally positive units of the real dyadic field are squares. A
\\ real unit of norm -1 has odd signature weight. Its orbit spans all 16
\\ signatures since F2[C16]=F2[z]/(z+1)^16. Dirichlet gives 2^16 unit
\\ square classes. A principal generator of ratio could thus be made unitary.
signunit=minpoly(1+lowerRoot+1/lowerRoot);
check(poldegree(signunit)==16 && polcoef(signunit,0)==-1,"odd signature unit");
check(field.no>1 && bnfisprincipal(field,ratio,0)!=0*field.cyc~,"nonprincipal class proposal");

make_input() = {
    my(hc=[5,0,1,-1,1,-1,0,-3,0,-1,1,0,0,-1,1,1,0,-1,-1,1,0,0,-1,1,0,3,0,1,-1,1,-1,0]);
    my(hp=subst(Polrev(hc),x,lowerRoot),u=(lowerRoot-94)/193,A=x+u);
    check(bar_f(hp)==hp && polsturm(minpoly(hp),[-oo,0])==0,"positive real generator");
    check(idealhnf(field,hp)==idealmul(field,pp,ppbar),"support of hp");
    my(source=(193^2/hp)*A*dagger(A)*(x-native_root));
    check(contents(source)==matid(32),"source primitive integral");
    my(b=word(source));
    check(denominator(lift(b))==1 && native_eval(b)==0,"constructed native input");
    b*bar_k(b);
};

\\ Determine the Laurent bandwidth and unwrap the given element in K.
\\ An explicit gap at residue 4 modulo 8 distinguishes signed offsets -3..3.
unwrap(h) = {
    my(raw=lift(h),seen=Set(vector(256,j,if(polcoef(raw,j-1),(j-1)%8,-1))));
    check(!setsearch(seen,4),"wraparound at the middle residue");
    my(d=0);
    for(r=1,3,if(setsearch(seen,r)||setsearch(seen,8-r),d=r));
    my(f=0);
    for(j=0,255,if(polcoef(raw,j),
        my(r=j%8);if(r>4,r-=8);
        f+=polcoef(raw,j)*lowerRoot^((j-r)/8)*x^(d+r);
    ));
    check(word(f)==xi^d*h && dagger(f)==f && poldegree(f)==2*d,"exact unwrapping");
    f;
};

recover(h) = {
    my(raw=unwrap(h),fac=nffactor(field,raw),orbits=List());
    my(F=fac[,1],M=fac[,2],seen=vector(#F));
    for(i=1,#F,if(!seen[i],
        my(partner=monic(dagger(F[i])),j=0);
        for(k=1,#F,if(F[k]==partner,j=k));
        check(j!=0 && j!=i && M[i]==M[j],"paired factor multiplicities");
        seen[i]=1;seen[j]=1;listput(orbits,[F[i],F[j],M[i]]);
    ));
    orbits=vecsort(Vec(orbits),3,4);
    check(#orbits==2 && orbits[1][3]==2 && orbits[2][3]==1,"H-only factor inventory");
    my(rejects=0,integral=0,native=0,nativeEnergy=0);
    for(a=0,2,for(b=0,1,
        my(D=orbits[1][1]^a*orbits[1][2]^(2-a)*orbits[2][1]^b*orbits[2][2]^(1-b));
        my(I=idealinv(field,contents(D)),alpha=principal_witness(I));
        if(!alpha,
            my(cert=0);
            forstep(s=-1,1,2,if(principal_witness(idealdiv(field,I,idealpow(field,ratio,s))),cert=1));
            check(cert && a!=1,"content obstruction needs a proven nonprincipal class");
            rejects++;next;
        );
        check(a==1,"unexpected principal orientation");
        my(g=alpha*D,unit=pollead(raw)/pollead(g*dagger(g)));
        my(roots=nfroots(field,x^2-unit));
        check(#roots==2,"real-unit correction");
        my(sol=g*roots[1],w=word(sol));
        check(contents(sol)==matid(32) && denominator(lift(w))==1,"recovered integral primitive");
        check(sol*dagger(sol)==raw && w*bar_k(w)==h,"recovered same H");
        integral++;
        if(native_eval(w)==0,native++;nativeEnergy=qword(w));
    ));
    check(rejects==4 && integral==2 && native==1,"all six orientations accounted for");
    check(nativeEnergy==polcoef(lift(h),0),"original physical energy");
    print("class failure orientations 0 and 2: ",rejects," rejected; mixed: ",integral," integral, ",native," native (up to lower-field roots of unity).");
    print("p=",native_prime," omega=",native_root," squared physical energy=",nativeEnergy,
        " max input coefficient bits=",logint(vecmax(abs(Vec(lift(h)))),2)+1);
};
recover(make_input());
quit;
