"""Check the index-two product order and its two homogeneous SVP branches.

PARI constructs ideals and proposes unimodular basis changes. Integer
triangular enumeration measures every minimum. Run with python3 and gp.
"""

import json
import subprocess
from pathlib import Path

from conductor_quotient_proposals import shortest_coefficients


GP = r"""
ck(ok,msg)=if(!ok,error(msg));
col(a)=Vecrev(lift(a),n)~;
poly(v)=Mod(Polrev(v),modulus);
mult(a)=matrix(n,n,j,k,col(a*z^(k-1))[j]);
barof(a)=subst(lift(a),'x,1/z);
sig(a)=subst(lift(a),'x,-z);
basis(a)={my(b=denominator(a)); mathnf(b*a)/b;};
equal(a,b)=denominator(a^-1*b)==1 && abs(matdet(a))==abs(matdet(b));
inside(a,v)=denominator(a^-1*v)==1;

order_setup(deg)={
  n=deg; modulus='x^n+1; z=Mod('x,modulus); ident=matid(n); rot=mult(z); ram=ident-rot;
  my(m=n/2); fb=matrix(n,m,j,k,col(z^(2*(k-1)))[j]);
  ord=basis(matconcat([fb,mult(z-1/z)*fb]));
  my(realb=matrix(n,m,j,k,col(if(k==1,1,z^(k-1)+z^(-(k-1))))[j]));
  ck(denominator(ord^-1*realb)==1,"real field not in product order");
  my(par=matrix(2,n,i,j,((j-1)%2)==i-1), odd=par[2,]);
  ck(abs(matdet(ord))==2 && denominator(odd*ord/2)==1,"order parity or index");
  for(j=0,n-1,ck(denominator((odd*rot^j-par[2-j%2,])/2)==1,"shifted parity"));
  ck(matrank(Mod(par,2))==2 && abs(matdet(ram^2))==4 && denominator(par*ram^2/2)==1,"conductor");
  \\ Hence all x with xR in the order are precisely the columns of ram^2.
};

check_product(parent,product_basis)={
  ck(denominator(parent^-1*product_basis)==1 && abs(matdet(parent^-1*product_basis))==2,"product index");
  ck(denominator(product_basis^-1*rot^2*product_basis)==1,"F action on product");
  ck(denominator(product_basis^-1*mult(z-1/z)*product_basis)==1,"E action on product");
  ck(equal(parent,basis(matconcat([product_basis,rot*product_basis]))),"extension to R");
  my(families=[product_basis,rot*product_basis,ram*product_basis,rot*ram*product_basis], small=ram^3*parent, unit);
  for(j=1,4,ck(denominator(families[j]^-1*small)==1,"missing common kernel"));
  for(j=1,n,if(!inside(ram*parent,product_basis[,j]),unit=product_basis[,j];break));
  ck(type(unit)=="t_COL","no dyadic unit in product");
  my(res=vector(8,k,sum(j=0,2,bittest(k-1,j)*ram^j*unit)));
  for(k=1,8,
    ck(sum(j=1,4,inside(families[j],res[k]))>0,"uncovered residue");
    for(j=1,k-1,ck(!inside(small,res[k]-res[j]),"repeated residue")));
};

emit_grams(name,parent,product_basis,metric)={
  my(bs=[parent,product_basis,ram*product_basis]); my(output=vector(3));
  for(j=1,3,
    my(g=bs[j]~*metric*bs[j],u=qflllgram(g));
    ck(denominator(g)==1 && abs(matdet(u))==1,"nonintegral Gram or bad reduction");
    g=u~*g*u; output[j]=vector(n,k,Vec(g[k,])));
  print(name," ",output);
};

order_setup(8); check_product(ident,ord);
scale_gram=(2*ram^-1)~*(2*ram^-1);
emit_grams("sharp",ident,ord,scale_gram);

order_setup(32); field=nfinit(modulus); coord=matrix(n,n,j,k,polcoef(field.zk[k],j-1));
prime_at(a)=idealhnf(field,193,'x-a);
before=idealdiv(field,prime_at(94),prime_at(154));
conjugate=idealdiv(field,prime_at(99),prime_at(39));
base=idealdiv(field,before,conjugate); raw=coord*base;
reflection=matrix(n,n,j,k,col((-1/z)^(k-1))[j]);
child=raw*matkerint((reflection-ident)*raw);
efixed=matkerint(reflection-ident); elift=(efixed~*efixed)^-1*efixed~;
childbar=matrix(n,n/2,k,j,col(barof(poly(child[,j])))[k]);
epairs=matconcat(vector(n/2,j,mult(poly(child[,j]))*childbar));
ck(efixed*(elift*epairs)==epairs && basis(elift*epairs)==matid(n/2),"nonunitary E factor");
gauge=(2+z^2)/(2+z^-2); ck(gauge*barof(gauge)==1 && denominator(col(gauge))>1,"F factor");
parent=mult(gauge)*raw;
product_basis=mult(gauge)*basis(matconcat(vector(n/2,j,rot^(2*(j-1))*child)));
check_product(parent,product_basis);

beta=poly(BETA_VECTOR); ck(idealhnf(field,beta)==idealpow(field,prime_at(94),17),"prime certificate");
seventeen=gauge^17*(beta/barof(beta))/sig(beta/barof(beta));
jj=idealmul(field,base,gauge); ck(idealpow(field,jj,17)==idealhnf(field,seventeen),"ideal power");
ck(seventeen*barof(seventeen)==1,"unitary power");
jbar=basis(matrix(n,n,k,j,col(barof(poly(parent[,j])))[k]));
ck(idealmul(field,jj,idealhnf(field,coord^-1*jbar))==matid(n),"nonunitary input ideal");
emit_grams("nonprincipal",parent,product_basis,ident);
scale_gram=(2*ram^-1)~*(2*ram^-1);
emit_grams("nonprincipal_twist",parent,product_basis,scale_gram);
"""


def minimum(gram):
    cap = min(gram[i][i] for i in range(len(gram)))
    words, _ = shortest_coefficients(gram, cap)
    x = words[0]
    energy = sum(x[i]*sum(a*b for a, b in zip(row, x)) for i, row in enumerate(gram))
    return energy, len(words)


def main():
    beta = json.loads(Path(__file__).with_name("nonfree_class_data.json").read_text())[
        "seventeenth_power_generator"]
    program = GP.replace("BETA_VECTOR", str(beta))
    run = subprocess.run(["gp", "-q", "-f", "-s", "64000000"], input=program,
                         capture_output=True, text=True, check=True)
    if run.stderr.strip():
        raise RuntimeError(run.stderr)
    rows = {name: json.loads(grams) for name, grams in
            (line.split(" ", 1) for line in run.stdout.splitlines())}
    assert set(rows) == {"sharp", "nonprincipal", "nonprincipal_twist"}
    for name, grams in rows.items():
        (full, nfull), (zero, nzero), (ramified, nramified) = map(minimum, grams)
        assert full == min(zero, ramified)
        expected = {
            "sharp": ((4, 8, 4), (16, 240, 8)),
            "nonprincipal": ((3, 3, 4), (1024, 512, 36288)),
            "nonprincipal_twist": ((12, 16, 12), (1024, 146880, 512)),
        }
        assert ((full, zero, ramified), (nfull, nzero, nramified)) == expected[name]
        if name == "nonprincipal":
            # A principal unitary ideal has a unitary generator of its square.
            # Combining that with the checked seventeenth power would give
            # a unitary generator here, excluded by the canonical minimum 3.
            assert full == 3 and nfull == 1024
        print(f"{name} n={len(grams[0])} order_index=2 conductor_index=4 "
              f"product_index=2 residue_classes=8 minima(parent,P,piP)={(full, zero, ramified)} "
              f"minimizers={(nfull, nzero, nramified)}"
              + (" ordinary_class_order=17" if name.startswith("nonprincipal") else ""))


if __name__ == "__main__":
    main()
