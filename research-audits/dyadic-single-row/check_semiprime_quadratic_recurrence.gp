\\ Exact replay for AN_EXACT_ORDER_TWO_RECURRENCE_AT_ONE_HIDDEN_PRIME.md.
\\ Run with gp -q check_semiprime_quadratic_recurrence.gp.

require(test, message) = if(!test, error(message));

\\ In the basis 1,zeta,...,zeta^(f-1), fold zeta^f to i.
addPower(column, arm, exponent, coefficient, f, iValue) = {
  my(index = arm*f + 1 + exponent%f);
  column[index] += coefficient * iValue^(exponent\f);
  column
};

orbitRank(n, rotation, iValue, multiplier) = {
  my(f = n/2, orbit = matrix(2*f, f), sigmaPower = 1);
  for(step = 1, f,
    my(column = vector(2*f)~);
    column = addPower(column, 0, (rotation*sigmaPower)%(2*n), 1, f, iValue);
    column = addPower(column, 1, ((rotation+n/4)*sigmaPower)%(2*n), 1, f, iValue);
    column = addPower(column, 1, ((rotation+1)*sigmaPower)%(2*n), multiplier, f, iValue);
    orbit[,step] = column;
    sigmaPower = (5*sigmaPower)%(2*n);
  );
  matrank(orbit)
};

checkRanks(n, iValue, multiplier, expected, first, label) = {
  \\ Rotation by n negates the entire word, preserving orbit rank.
  my(ranks = vector(n, j, orbitRank(n, j-1, iValue, multiplier)));
  require(Set(ranks) == expected, Str(label, ": orbit ranks"));
  require(ranks[1] == first, Str(label, ": unrotated word"));
  print(label, ": ranks ", Set(ranks), ", unrotated ", ranks[1]);
};

runFixture() = {
  my(n = 64, ell = 1329227995784915872903807060280349061);
  my(other = 170141183460469231731687303715884105727, modulus = ell*other);
  require(isprime(ell) && isprime(other) && ell != other, "distinct certified primes");
  require(ell%(2*n) == 5 && other%(2*n) == 2*n-1, "promised residue classes");
  require(logint(ell, 2)+1 == 121, "bit length of the eligible prime");
  my(zeta = Mod(x, x^n+1), weight = prod(j=0, logint(n,2)-1, 4+zeta^(2^j)));
  my(z = zeta^(n/4)+modulus*zeta, grade = sum(j=0,n-1,polcoef(lift(weight),j)^2));
  require(grade == 17^6 && grade == 24137569, "first word energy");
  my(difference = lift(subst(lift(z), x, zeta^25)-z));
  require(content(difference) == modulus, "coefficient gcd of the quadratic residual");
  print("n=", n, ", semiprime=", modulus, ", first grade=", grade);

  checkRanks(n, I, modulus, [9,10,12], 10, "characteristic zero");
  for(place = 1, 2,
    my(prime = [5,ell][place], iValue = sqrt(Mod(-1,prime)));
    require(znorder(Mod(prime,2*n)) == n/2, "two places over the rational prime");
    for(signIndex = 0, 1,
      checkRanks(n, (-1)^signIndex*iValue, Mod(modulus,prime),
        if(place==1,[9,10,12],[2,4,8]), if(place==1,10,2),
        Str(if(place==1,"five","hidden prime"), " place ", signIndex+1));
    );
  );
};

runFixture();
