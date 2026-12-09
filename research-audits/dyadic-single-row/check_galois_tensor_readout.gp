\\ Exact projective product readout in Q(zeta_32).
n = 16;
modulus = y^n + 1;
nf = nfinit(modulus);
zetaGen = Mod(y, modulus);
act(v, exponent) = Mod(subst(lift(v), y, y^lift(Mod(5, 2*n)^exponent)), modulus);
require(test, message) = if(!test, error(message));

\\ L is generated over R by (1+zeta,1-zeta) and (0,16).
firstArm = 1 + zetaGen;
secondArm = 1 - zetaGen;
scale = 1 + zetaGen^4;
word = [firstArm, secondArm]~;
tensor = matrix(2, 2, i, j, scale * word[i] * act(word[j], 1));

\\ The reader starts from the named matrix.
diagonal = tensor[1, 1];
direction = tensor[, 1] / diagonal;
require(tensor == matrix(2, 2, i, j, diagonal * direction[i] * act(direction[j], 1)), "rank-one check");
rho = act(diagonal, 1) / diagonal;
m = n / 4;
normrho = prod(j=0, m-1, act(rho, 2*j));
require(act(normrho, 2) == normrho, "relative norm is not fixed");
\\ Factoring over K and keeping its E-fixed linear roots gives the E-roots.
factors = nffactor(nf, x^m - lift(normrho));
rootcount = 0;
counts = List();
dimensions = List();
{
  for(j=1, matsize(factors)[1],
    polynomial = factors[j, 1];
    if(poldegree(polynomial) != 1, next);
    delta = Mod(lift(-polcoef(polynomial, 0) / polcoef(polynomial, 1)), modulus);
    if(act(delta, 2) != delta, next);
    rootcount++;
    ratio = rho / delta;
    operator = matrix(n, n, i, k, polcoef(lift(act(zetaGen^(k-1), 2) - ratio*zetaGen^(k-1)), i-1));
    listput(dimensions, n - matrank(operator));
    count = 0;
    for(k=0, 2*n-1,
      t = zetaGen^k * firstArm;
      if(act(t, 2) == ratio*t && t*direction[2] == zetaGen^k * secondArm, count++);
    );
    listput(counts, count);
  );
}
require(rootcount == 4, "unexpected number of scalar branches");
require(Vec(dimensions) == [4,4,4,4], "unexpected dimension");
require(Vec(counts) == [8,8,8,8], "wrong rotation count");
print("E-roots = ", rootcount, ", section dimensions = ", Vec(dimensions), ", grade-four rotations per section = ", Vec(counts));

\\ A degree-four residue field at 37 in Q(zeta_16).
ell = 37;
primePolynomial = factormod(y^8 + 1, ell)[1, 1];
zetaResidue = ffgen(primePolynomial, 'g);
require(fforder(zetaResidue) == 16, "unexpected residue order");
\\ A unimodular change of source coordinates sends (1,0) to these entries.
xi = [1 + zetaResidue, zetaResidue]~;
residueMatrix = matrix(2, 2, i, j, 2 * xi[i] * xi[j]^ell);
residueDiagonal = residueMatrix[1, 1];
residueDirection = residueMatrix[, 1] / residueDiagonal;
require(residueMatrix == matrix(2, 2, i, j, residueDiagonal*residueDirection[i]*residueDirection[j]^ell), "residue matrix check");
residueRoots = polrootsmod(x^(ell^2-1) - residueDiagonal^(ell-1), zetaResidue);
require(#residueRoots == ell^2-1, "wrong finite-field list size");
found = 0;
for(j=1, #residueRoots, if(residueRoots[j]*residueDirection == xi, found++));
require(found == 1, "missing or repeated true residue");
print("Residue degree = ", poldegree(primePolynomial), ", finite scalar candidates = ", #residueRoots, ", true vector occurrences = ", found);
quit(0)
