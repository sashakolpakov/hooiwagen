"""One fixed degree-64 prime-ideal search. Run with python3 check_prime_phase_pair.py.

Requires PARI/GP. The 40-second limit includes every candidate and certification.
Floating point supplies a search center. All acceptance tests use exact integers.
The source shell and its gap are certified in ../../FULL_DEGREE_PHASE_PAIR.md.
"""

import cmath
import math
import subprocess


def main():
    n = 64
    scale = 1024
    lags = [67, 34, 9, -26, -33, -30, -8, 4, 12, 8, 4]
    angles = [(2 * j + 1) * math.pi / n for j in range(n)]
    values = [
        math.sqrt(lags[0] + 2 * sum(c * math.cos(k * theta)
                                   for k, c in enumerate(lags[1:], 1)))
        for theta in angles
    ]
    center = [
        round(scale * sum(v * cmath.exp(-1j * k * theta).real
                          for theta, v in zip(angles, values)) / n)
        for k in range(n)
    ]
    gram = [0] * n
    gram[0] = lags[0]
    for k, c in enumerate(lags[1:], 1):
        gram[k], gram[-k] = c, -c

    # At success GP prints data sufficient to replay even with a different PRNG.
    source = f"""
n={n}; s={scale}; center={center}; gram=Polrev({gram}); T=x^n+1;
run()={{
  my(v,c,cb,p,h,err,gg,omega,word,grade,attempt,j,pos);
  setrand(20261208);
  for(attempt=1,3072,
    v=center;
    for(j=1,8,pos=1+random(n);v[pos]+=2*random(2)-1);
    if(lift(Mod(vecsum(v),2))==0,v[1]++);
    c=Polrev(v);
    cb=Polrev(vector(n,j,if(j==1,v[1],-v[n+2-j])));
    h=lift(Mod(c*cb,T));
    err=sum(j=0,n-1,abs(polcoef(h-s^2*gram,j)));
    if(4*50*err>51*s^2,next);
    p=abs(polresultant(T,c));
    if(p<3 || !ispseudoprime(p),next);
    if(!isprime(p),next);
    gg=gcd(Mod(1,p)*T,Mod(1,p)*c);
    if(poldegree(gg)!=1,error("gcd degree"));
    omega=lift(-polcoef(gg,0)/polcoef(gg,1));
    if(Mod(omega,p)^n!=-1 || subst(c,x,Mod(omega,p))!=0,error("root"));
    if((p-1)%(2*n)!=0,error("splitting"));
    word=lift(Mod(c*(1-x+x^3),T));grade=sum(j=0,n-1,polcoef(word,j)^2);
    print("candidate=",attempt);print("coefficients=",v);
    print("prime=",p);print("prime_bits=",logint(p,2)+1);print("omega=",omega);
    print("autocorrelation_error_l1=",err);print("first_squared_grade=",grade);
    return(1)
  );
  print("exhausted=3072");return(0)
}};
if(run(),quit(0),quit(2))
"""
    try:
        result = subprocess.run(["gp", "-q", "-s", "128M"], input=source,
                                capture_output=True, text=True, timeout=40)
    except subprocess.TimeoutExpired:
        raise SystemExit("timeout=40s")
    print(result.stdout, end="")
    if result.stderr:
        raise SystemExit(result.stderr)
    raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
