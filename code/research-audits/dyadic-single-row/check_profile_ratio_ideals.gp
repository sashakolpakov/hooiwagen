\\ Run with gp -q -f -s 128M check_profile_ratio_ideals.gp.
check(c, msg) = if(!c, print("FAIL: ",msg); quit(1));
f = x^4-4*x^2+2;
nf = nfinit(f);
s = Mod(x,f);
tau(z) = Mod(subst(lift(z),x,-x),f);
pid(z) = idealhnf(nf,lift(z));
profileratio(z) = pid(z/tau(z));
a = s^2-2;
h = 5+2*s;
u = h*tau(h);
check(a^2==2 && u==17-4*a, "folded norm");
check(norm(h)==257 && idealadd(nf,pid(h),pid(tau(h)))==pid(1), "coprime norm-257 ideals");
check(norm(1+s)==-1, "unit norm");
w = h*(1+s)^2;
check(w!=h && pid(w)==pid(h) && profileratio(w)==profileratio(h), "unit preserves ideals");
check(w/tau(w)!=h/tau(h) && w*tau(w)==u*(1+a)^2, "ratio element and folded square class");
v = 9*h;
check(pid(v)!=pid(h) && profileratio(v)==profileratio(h) && v*tau(v)==81*u, "changed profile ideal");
d = h*(2+s);
check(norm(2+s)==2 && profileratio(d)==profileratio(h), "dyadic parity");
check(d*tau(d)==u*(2-a) && (2-a)*(2+a)==2, "distinct lower square classes");
check(idealhnf(nf,idealmul(nf,pid(u),profileratio(h)))==idealpow(nf,pid(h),2), "recover profile ideal");
print("n=8; denominator norm in F=257, norm in K=",257^2,"; two dyadic parities; all exact ideal checks passed");
quit(0)
