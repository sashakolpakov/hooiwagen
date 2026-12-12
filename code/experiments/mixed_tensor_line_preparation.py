"""Native degree-eight mixed-cubic line acquisition. Requires SymPy and PARI/GP."""

from fractions import Fraction
from math import isqrt
from shutil import which
from subprocess import run

from sympy import Matrix


DEGREE = 8
PRIME = 17
ROOT = 3


def native(word):
    return sum(x * pow(ROOT, i, PRIME) for i, x in enumerate(word)) % PRIME == 0


def incumbent():
    basis = [[PRIME] + [0] * (DEGREE - 1)]
    for i in range(1, DEGREE):
        row = [0] * DEGREE
        row[0] = PRIME // 2 - (pow(ROOT, i, PRIME) + PRIME // 2) % PRIME
        row[i] = 1
        basis.append(row)
    reduced = Matrix(basis).lll().tolist()
    assert all(native(row) for row in reduced)
    return min(sum(int(x) ** 2 for x in row) for row in reduced)


# The field F is Q[Y]/(Y^4+1). A candidate slope is recovered algebraically
# from a relation. Retained prefix representatives are never used as slopes.
GP_SOURCE = r"""
Y=Mod(t,t^4+1);
tau(z)=subst(lift(z),t,-Y);

features(v)={
    my(a=v[1], b=v[2], conjugates=[1,tau(a),tau(b)]);
    my(powers=[1,a,b,a^2,a*b,b^2]);
    return(concat(vector(6,j,powers[j]*conjugates)));
};
quadratic(v)={
    my(a=v[1], b=v[2]);
    return([a*tau(a),a*tau(b),b*tau(a),b*tau(b)]);
};
cubic(v)={
    my(a=v[1], b=v[2]);
    return([a^2*tau(a),a^2*tau(b),a*b*tau(a),a*b*tau(b),b^2*tau(a),b^2*tau(b)]);
};
feature_rank(words)={
    my(rows=vector(#words,i,features(words[i])));
    return(matrank(matrix(#words,18,i,j,rows[i][j])));
};
transfer()={
    my(states=matrix(cap+1,p,i,j,List()), offers=0, kept=0, peak=0);
    listput(states[1,1],[0,0]);
    for(k=0,n-1,
        my(next=matrix(cap+1,p,i,j,List()));
        my(power=Y^(k\2), edge=if(k%2,[0,power],[power,0]));
        for(energy=0,cap,
            my(limit=sqrtint(cap-energy));
            for(residue=0,p-1,
                my(source=states[energy+1,residue+1]);
                for(i=1,#source,
                    for(digit=-limit,limit,
                        my(e1=energy+digit^2, r1=(residue+digit*w^k)%p);
                        my(word=source[i]+digit*edge, old=next[e1+1,r1+1]);
                        offers++;
                        if(#old<18,
                            my(trial=List(Vec(old)));
                            listput(trial,word);
                            if(feature_rank(trial)>#old,
                                listput(next[e1+1,r1+1],word);
                                kept++;
                                peak=max(peak,#old+1);
                            );
                        );
                    );
                );
            );
        );
        states=next;
    );
    print("TRANSFER ",offers," ",kept," ",peak);
    return(states);
};
coefficient_form(v,parity)=v[parity]*x^2+v[parity+2]*x+v[parity+4];
hom_value(P,N,D,e)=sum(j=0,e,polcoef(P,j)*N^j*D^(e-j));
twist(P)=sum(j=0,poldegree(P),tau(polcoef(P,j))*x^j);

acquire()={
    my(states=transfer(), energy=1, words, qrows, crows, ker, NF=nfinit(t^4+1));
    while(energy<=cap && !#states[energy+1,1],energy++);
    if(energy>cap,error("No occupied grade through a verified incumbent"));
    words=states[energy+1,1];
    qrows=vector(#words,i,quadratic(words[i]));
    crows=vector(#words,i,cubic(words[i]));
    my(Q=matrix(#words,4,i,j,qrows[i][j]), C=matrix(#words,6,i,j,crows[i][j]));
    print("GRADE ",energy," ",#words," ",matrank(Q)," ",matrank(C));
    ker=matker(C);
    if(matsize(ker)[2]!=2,error("Expected the fixture's two cubic annihilators"));
    for(k=0,8,
        my(v=ker[,1]+k*ker[,2], D=coefficient_form(v,1), N=-coefficient_form(v,2));
        if(D==0 || N==0,next);
        if(max(poldegree(D),poldegree(N))!=2 || poldegree(gcd(N,D))>0,next);
        my(fix=hom_value(twist(N),N,D,2)-x*hom_value(twist(D),N,D,2));
        if(fix==0,error("A degree-four rational map cannot be the identity"));
        my(roots=nfroots(NF,fix), accepted=0, refined=0);
        for(i=1,#roots,
            my(z=Mod(roots[i],t^4+1));
            if(subst(D,x,z)*tau(z)!=subst(N,x,z),next);
            my(coeff=vector(4,j,polcoef(lift(z),j-1)));
            print("SLOPE ",coeff[1]," ",coeff[2]," ",coeff[3]," ",coeff[4]);
            accepted++;
            if(sum(j=1,matsize(ker)[2],subst(coefficient_form(ker[,j],1),x,z)*tau(z)
                            +subst(coefficient_form(ker[,j],2),x,z)!=0)==0,refined++);
        );
        if(polcoef(D,2)==0,
            print("INFINITY");accepted++;
            if(sum(j=1,matsize(ker)[2],ker[1,j]!=0)==0,refined++);
        );
        print("FUNCTION ",k," ",poldegree(fix)," ",#roots," ",accepted," ",refined);
        return(1);
    );
    error("This replay expects a coprime degree-two rational function");
};
acquire();
"""


def acquire(cap):
    if not which("gp"):
        raise RuntimeError("PARI/GP executable 'gp' is required")
    header = f"p={PRIME}; w={ROOT}; n={DEGREE}; cap={cap};\n"
    result = run(["gp", "-q", "-f"], input=header + GP_SOURCE, text=True,
                 capture_output=True, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    slopes = []
    reports = {}
    for line in result.stdout.splitlines():
        key, *fields = line.split()
        if key == "SLOPE":
            slopes.append(tuple(Fraction(x) for x in fields))
        elif key == "INFINITY":
            slopes.append(None)
        else:
            reports[key] = tuple(map(int, fields))
    if len(slopes) != reports["FUNCTION"][-2]:
        raise AssertionError("Incomplete slope list from the arithmetic backend")
    return slopes, reports


def ball(dim, cap, prefix=()):
    if dim == 0:
        yield prefix
        return
    limit = isqrt(cap)
    for value in range(-limit, limit + 1):
        yield from ball(dim - 1, cap - value * value, prefix + (value,))


def product(left, right):
    size = len(left)
    result = [Fraction()] * size
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[(i+j) % size] += a*b if i+j < size else -a*b
    return result


def price_lines(slopes, cap):
    words = set()
    trials = 0
    occupied = 0
    for slope in slopes:
        previous = len(words)
        for v in ball(DEGREE // 2, cap):
            trials += 1
            if slope is None:
                u, v = v, (0,) * len(v)
            else:
                values = product(slope, v)
                if any(x.denominator != 1 for x in values):
                    continue
                u = [int(x) for x in values]
            word = tuple(x for pair in zip(u, v) for x in pair)
            if any(word) and sum(x*x for x in word) <= cap and native(word):
                words.add(word)
        occupied += len(words) > previous
    return words, trials, occupied


def main():
    cap = incumbent()
    slopes, reports = acquire(cap)
    energy, basis, qrank, crank = reports["GRADE"]
    words, handoffs, occupied = price_lines(slopes, energy)
    # Independent full-dimensional enumeration begins after line pricing.
    checked = 0
    audit = set()
    for word in ball(DEGREE, cap):
        checked += 1
        if any(word) and native(word):
            audit.add(word)
    minimum = min(sum(x*x for x in word) for word in audit)
    shell = {word for word in audit if sum(x*x for x in word) == minimum}
    assert minimum == energy and shell == words
    assert qrank == 4 and crank == 4 and reports["FUNCTION"][-1] == 4
    assert occupied == 4
    print(f"n={DEGREE} p={PRIME} root={ROOT} LLL cap={cap}")
    print("offers / accepted basis insertions / largest state basis:", *reports["TRANSFER"])
    print(f"first occupied positive grade {energy}, terminal basis {basis}")
    print(f"Hermitian rank {qrank}/4, mixed cubic rank {crank}/6")
    print("combination / fixed polynomial degree / F roots / one-row lines / joint lines:",
          *reports["FUNCTION"])
    print(f"{handoffs} lower-field tuples tested, {len(words)} minimum words on {occupied} occupied lines")
    print(f"independent audit checked {checked} physical tuples")


if __name__ == "__main__":
    main()
