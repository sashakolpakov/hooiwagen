"""Certify the degree-16 principal coefficient ideal in ARAKELOV_TRANSFERENCE_TRAPS.md.

Run with Python, python-flint and PARI/GP on PATH. Arb certifies the rounding
and archimedean bounds. The existing exact rational LDL enumerator prices
all vectors of three full Grams through the stated cutoff.
"""

from pathlib import Path
import subprocess

from flint import arb, ctx


N = 16
D = 1 << 64
PRECISION_SCALE = 1 << 90
EXPERIMENT = Path(__file__).resolve().parent
WITNESS = [0, 0, 1, 0, 1, 0, 0, 0, -1, -1, 0, 0, 0, 1, 0, 1]


def nearest(value):
    integer = (value + arb(1) / 2).floor().unique_fmpz()
    if integer is None:
        raise ArithmeticError("rounding interval contains a half-integer")
    return int(integer)


def certified_coefficients():
    ctx.prec = 240
    places = range(1, N, 2)

    def cosine(index):
        return (arb(index) / N).cos_pi()

    def sine(index):
        return (arb(index) / N).sin_pi()

    weights = []
    for k in places:
        eps = (1 + 2 * cosine(k)) * (1 + 2 * cosine(3*k)) * (1 + 2 * cosine(7*k))
        weights.append(abs(eps))

    def coefficients(values, scale):
        return [
            nearest(scale * sum(value * cosine(k*j) for k, value in zip(places, values))
                    / len(places))
            for j in range(N)
        ]

    generator = coefficients([w.sqrt() for w in weights], D)
    rounded_gram_row = coefficients(weights, PRECISION_SCALE)
    assert generator[N//2] == rounded_gram_row[N//2] == 0
    assert all(generator[-j] == -generator[j] and
               rounded_gram_row[-j] == -rounded_gram_row[j] for j in range(1, N//2))

    profile = []
    for k, weight in zip(places, weights):
        assert weight > arb("0.148")
        embedding = sum(a * cosine(k*j) for j, a in enumerate(generator)) / D
        assert abs(embedding / weight.sqrt() - 1) < arb("2e-18")
        real = sum(v * cosine(k*j) for j, v in enumerate(WITNESS))
        imag = sum(v * sine(k*j) for j, v in enumerate(WITNESS))
        profile.append(weight * (real**2 + imag**2))
    assert all(b > arb("0.015") * sum(profile) for b in profile)
    assert arb("1.80040") * arb("0.0002").exp() < arb("1.80104")
    return generator, rounded_gram_row


GP_SCRIPT = r"""
read("exact_gram_ball.gp");
n=16; d=8; cap=39/20; modpoly=x^n+1; z=Mod(x,modpoly);
multiplier(f)=matrix(n,n,i,j,polcoef(lift(f*z^(j-1)),i-1));
pricenorm(v)=abs(norm(Mod(Polrev(Vec(v)),modpoly)));
orbit(v)=Set(vector(2*n,j,multiplier(z^(j-1))*v));
inspect(label,g)={
  my(rows=ball(g,cap), energies=Set(vector(#rows,j,rows[j]~*g*rows[j])));
  my(first=select(v->v~*g*v==energies[2],rows));
  my(second=select(v->v~*g*v==energies[3],rows));
  if(#rows!=97 || #energies!=4 || #first!=32 || #second!=32,error("ball size or grades"));
  print(label,"; 97 words through 39/20; floor(10^12 times first two grades) = ",
        [floor(10^12*energies[2]),floor(10^12*energies[3])]);
  return([Set(first),Set(second),energies]);
};
{
  my(a=Mod(Polrev(generator),modpoly), e=prod(j=1,3,1+z^([1,3,7][j])+z^(-[1,3,7][j])));
  my(c=multiplier(a), t=multiplier(e), g=c~*c/den^2);
  my(center=matrix(n,n,i,j,gramrow[abs(i-j)+1])/approxden);
  my(r0=inspect("rounded center",center),rp=inspect("actual principal ideal, scaled",g));
  my(rd=inspect("actual dual, reciprocal scale",g^-1), expected=orbit(witness));
  if(r0[1]!=expected || rp[1]!=expected || rd[1]!=Set(vector(#expected,j,t*expected[j])),
     error("first shells differ"));
  if(!vecprod(vector(#rp[1],j,pricenorm(rp[1][j])==2)) ||
     !vecprod(vector(#rp[2],j,pricenorm(rp[2][j])==1)),error("cofactor test"));
  if(r0[3][2]*approxden!=2228768745152577825080671450 ||
     r0[3][3]*approxden!=2229595388819344128497931903,error("center grades"));
  print("rounded center first two numerators at 2^90 = ",[r0[3][2],r0[3][3]]*approxden);
  print("physical integer minimum = ",rp[3][2]*den^2);
  print("all 32 primal minimum cofactors have norm 2; next 32 have norm 1");
  print("all 32 dual minima equal epsilon times the primal orbit in R coordinates");
}
quit;
"""


def main():
    generator, gram_row = certified_coefficients()
    constants = (f"generator={generator}; gramrow={gram_row}; witness={WITNESS}~; "
                 f"den={D}; approxden={PRECISION_SCALE};\n")
    result = subprocess.run(
        ["gp", "-q", "-f"], input=constants + GP_SCRIPT, text=True,
        cwd=EXPERIMENT, capture_output=True, check=True,
    )
    if result.stderr or "all 32 dual minima" not in result.stdout:
        raise RuntimeError(result.stderr or result.stdout)
    print(f"integral generator coefficients = {generator}")
    print("Arb certified relative error < 2e-18 and every profile weight > 0.015")
    print(result.stdout.rstrip())


if __name__ == "__main__":
    main()
