"""All self-dual orientations at degree 32 modulo 193 and 193^2.

Uses Python 3 and PARI/GP. Every class relation proposed by PARI is
checked as a principal ideal equality with a norm-one multiplier. For
J=P_1/bar(P_1), the order divides 17 by a verified generator. The
absence of a vector of squared length one proves it is exactly 17 in
the group of ideals modulo norm-one principal ideals. As all nonzero
residues occur among the conjugates of J, they have its shell.
"""

from ast import literal_eval
from pathlib import Path
from subprocess import run


ROOT = Path(__file__).resolve().parents[1]
N, P = 32, 193
CUBE_MASK, OTHER_MASK = 0x5E21, 0x6A2C
CUBE_GENERATOR = (3, 0, 0, 0, 2, -1, 2, -1, 0, -2, 3, 4, -4, 2, -3, -2,
                  -3, -3, -3, 4, -1, -3, 1, 1, 0, -2, 0, 3, -1, 3, -3, -5)


GP = r"""
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
bar(y)=subst(lift(y),'z,1/zz);
hnf(y)=idealhnf(K,y);
mul(A,B)=idealmul(K,A,B);
divideal(A,B)=idealdiv(K,A,B);
pw(A,b)=idealpow(K,A,b);
conjugate(A)=hnf(Jbar*A);
coeff(y)=Vecrev(lift(y),32)~;
generator(A)={
  my(v=bnfisprincipal(K,A,1)[2],u=nfbasistoalg(K,v));
  check(hnf(u)==A,"principal generator failed exact verification");u;
};
unitary(A,B,m)={
  my(u=m/bar(m));
  check(u*bar(u)==1 && hnf(u)==divideal(A,B),"norm-one relation");
};
shell(A,cap)={
  my(B=powerbasis*A,pts=ball(B~*B,cap),best=cap,words=List());
  foreach(pts,v,if(v!=0,
    my(w=B*v,e=w~*w);if(e<best,best=e;words=List());if(e==best,listput(words,w))));
  check(#words>0,"missing physical shell");[best,#words,words[1]];
};

check_chosen(A,Q,cubic)={
  check(mul(A,conjugate(A))==hnf(Q),"self-dual ideal identity");
  my(B=powerbasis*A,smith=matsnf(Q*B^-1),expected=if(Q==193,
     concat(vector(16,j,193),vector(16,j,1)),
     concat([vector(3,j,Q),vector(26,j,193),vector(3,j,1)])));
  check(Vec(smith)==expected,"Smith invariants of the lifted code modulo Q");
  my(s=shell(A,if(cubic,Q,3*Q)),v=s[3],x=Mod(Polrev(v,'z),modulus));
  check(s[1]==if(cubic,Q,3*Q) && s[2]==if(cubic,64,1024),"wrong physical shell");
  if(cubic,
    check(x*bar(x)==Q && hnf(x)==A,"cubic witness");
    my(orbit=matrix(32,32,i,j,coeff(x*zz^(j-1))[i]));
    check(orbit~*orbit==Q*matid(32),"orthogonal orbit"));
  print("original modulus=",Q," cubic=",cubic," minimum=",s[1]," shortest_vectors=",s[2]);
};

verify()={
  modulus='z^32+1;zz=Mod('z,modulus);K=bnfinit(modulus,1);
  powerbasis=matrix(32,32,i,j,coeff(K.zk[j])[i]);
  Jbar=matrix(32,32,i,j,nfalgtobasis(K,bar(K.zk[j]))[i]);
  my(p=193,r=Mod(94,p));
  check(isprime(p) && r^32==-1,"input root");
  places=vector(16,i,idealhnf(K,p,zz-lift(r^(2*i-1))));
  opposite=vector(16,i,idealhnf(K,p,zz-lift(r^(-(2*i-1)))));
  my(base=places[1],J=divideal(base,opposite[1]));
  unitary(pw(J,17),matid(32),generator(pw(base,17)));
  my(s=shell(J,3));check(s[1]==3 && s[2]==1024,"nontrivial reference class");
  my(w=vector(16),ratio=vector(16,i,divideal(places[i],opposite[i])));
  my(log0=bnfisprincipal(K,base,0)[1]);
  for(i=1,16,
    check(conjugate(places[i])==opposite[i],"conjugate local factors");
    w[i]=centerlift(Mod(bnfisprincipal(K,places[i],0)[1],17)/log0);
    my(m=generator(divideal(places[i],pw(base,w[i]))));
    unitary(ratio[i],pw(J,w[i]),m));
  print("weights=",w);

  my(chars=vector(p),g=znprimroot(p),omega=g^((p-1)/64),a=0);
  my(b=0);forstep(j=1,63,2,if(r^j==omega,b=j;break));
  check(b!=0,"character lift");
  for(j=0,p-2,chars[lift(g^j)+1]=zz^(b*j));
  for(t=0,p-1,a+=chars[t+1]*chars[lift(Mod(1-t,p))+1]);
  my(middle=matid(32));for(i=1,16,middle=mul(middle,places[i]));
  check(a*bar(a)==p && hnf(a)==middle,"reference Jacobi ideal");

  my(masks=[CUBICMASK,OTHERMASK]);
  for(k=1,2,
    my(A=matid(32));
    for(i=1,16,A=mul(A,if(bittest(masks[k],i-1),opposite[i],places[i])));
    check_chosen(A,p,k==1));
  for(k=1,2,
    my(A=hnf(p));for(i=1,16,my(d=if(i==1 || i==4,1,if(i==7,if(k==1,1,-1),0)));
      if(d,A=mul(A,pw(ratio[i],d))));
    check_chosen(A,p^2,k==1));
};
iferr(verify(),err,print(err);quit(1));
quit;
"""


def class_histogram(weights, digits):
    counts = [1] + [0]*16
    for w in weights:
        counts = [sum(counts[(k - d*w) % 17] for d in digits) for k in range(17)]
    return counts


def jacobi_masks():
    # For J(chi^a,chi^b), the reduction at root r^j is zero exactly
    # when [ja]_64+[jb]_64 < 64. Nontrivial chi^(a+b) excludes equality.
    order = 2*N
    masks = set()
    for a in range(1, order):
        for b in range(1, order):
            if (a+b) % order:
                signs = [((a*j) % order + (b*j) % order) > order for j in range(1, N, 2)]
                masks.add(sum(int(flipped) << i for i, flipped in enumerate(signs)))
    return masks


def verify_public_generator():
    """Verify the non-Jacobi cubic fixture using only integer dot products and CRT."""
    selected = {(-j if CUBE_MASK >> i & 1 else j) % (2*N)
                for i, j in enumerate(range(1, N, 2))}
    zeros = {j for j in range(1, 2*N, 2) if
             sum(c*pow(94, j*i, P) for i, c in enumerate(CUBE_GENERATOR)) % P == 0}
    assert zeros == selected
    rotation = CUBE_GENERATOR
    for shift in range(N):
        dot = sum(a*b for a, b in zip(CUBE_GENERATOR, rotation))
        assert dot == (P if shift == 0 else 0)
        rotation = (-rotation[-1], *rotation[:-1])
    # Its rotations lie in the 16-check ideal. Their covolume p^16
    # equals the CRT index, so they form a basis of the entire lattice.


def main():
    verify_public_generator()
    source = GP.replace("CUBICMASK", str(CUBE_MASK)).replace("OTHERMASK", str(OTHER_MASK))
    proc = run(["gp", "-q", "-f", "-s", "384000000"], input=source, text=True,
               cwd=ROOT, capture_output=True)
    if proc.returncode or proc.stderr.strip():
        raise RuntimeError(proc.stdout + proc.stderr)
    lines = proc.stdout.splitlines()
    weights = literal_eval(next(line[8:] for line in lines if line.startswith("weights=")))
    # Every nonzero unitary class is represented by J or a Galois
    # conjugate: moving P_1 to P_(+/-j) gives precisely the weights +/-w_j.
    assert {sign*w % 17 for w in weights for sign in (-1, 1)} == set(range(1, 17))

    # The all-lower Jacobi pattern is the zero class. Swapping P_j for
    # its conjugate contributes -w_j.
    classes = [0]*(1 << (N//2))
    histogram = [0]*17
    for mask in range(len(classes)):
        if mask:
            bit = mask & -mask
            classes[mask] = (classes[mask ^ bit] - weights[bit.bit_length()-1]) % 17
        histogram[classes[mask]] += 1
    assert histogram == class_histogram(weights, (-1, 0)) == [3856]+[3855]*16
    jacobi = jacobi_masks()
    assert len(jacobi) == 536 and all(classes[m] == 0 for m in jacobi)
    assert classes[CUBE_MASK] == 0 and classes[OTHER_MASK] != 0
    assert CUBE_MASK not in jacobi and OTHER_MASK not in jacobi
    print(f"p=193 self_dual={sum(histogram)} cubic={histogram[0]} "
          f"noncubic={sum(histogram[1:])} single_Jacobi_patterns={len(jacobi)}")

    # At modulus p^2 the two exponents on a conjugate pair are
    # (1+d,1-d), d in {-1,0,1}. Scaling by p removes (1,1).
    squared = class_histogram(weights, (-1, 0, 1))
    assert squared == [2532161]+[2532160]*16 and sum(squared) == 3**16
    assert (weights[0]+weights[3]+weights[6]) % 17 == 0
    assert (weights[0]+weights[3]-weights[6]) % 17 != 0
    print(f"p^2={P**2} self_dual={sum(squared)} cubic={squared[0]} "
          f"noncubic={sum(squared[1:])}")
    print(f"checked prime masks {CUBE_MASK:#06x} and {OTHER_MASK:#06x}; "
          "checked p^2 codes have additive shape (Z/p^2)^3 + (Z/p)^26")
    for line in lines:
        if line.startswith("original modulus="):
            print(line)


if __name__ == "__main__":
    main()
