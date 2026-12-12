\\ From the repository root:
\\ gp -fq research-audits/dyadic-single-row/check_circular_unit_descent.gp
read("experiments/exact_gram_ball.gp");

require_equal(actual, expected, message) = {
  if(actual != expected, error(message, ": ", actual, " != ", expected));
};

coefficient_vector(a, n) = vector(n, i, polcoef(lift(a), i-1))~;
coefficient_energy(a, n) = norml2(coefficient_vector(a, n));
multiplication_matrix(a, z, n) = {
  my(columns = vector(n, j, coefficient_vector(a*z^(j-1), n)));
  Mat(columns);
};
circular_ratio(z, b, t) = sum(j=-(t-1)/2, (t-1)/2, z^(b*j));

test_base() = {
  my(n=16, p='x^n+1, z=Mod('x, p));
  my(g=Mod(Polrev([0,0,0,2,-2,0,1,1,1,-1,-2,-1,0,1,-1,2]), p));
  my(mult=multiplication_matrix(g,z,n), gram=mult~*mult);
  my(mark=multiplication_matrix(z,z,n), directions=List(), energies=List());
  my(places=List(), costs=List(), moves, whole_ball, expected, grades, norms);
  my(unit=circular_ratio(z,2,5)*circular_ratio(z,7,11));
  require_equal(mark~*gram*mark, gram, "mark isometry");
  require_equal(mark^n, -matid(n), "mark order");
  require_equal(matdet(mult), 303534689, "generator's ideal index");
  require_equal(coefficient_energy(g,n), 23, "supplied generator's energy");

  for(v=0,2,
    costs=List();
    for(b=1,n-1, if(valuation(b,2)==v,
      forstep(t=3,n/2^v-1,2,
        my(u=circular_ratio(z,b,t), energy=coefficient_energy(g*u,n));
        \\ The centered ratio is real, so its squared absolute value is u^2.
        listput(directions, u^2); listput(energies,energy); listput(costs,energy);
      );
    ));
    listput(places,[2*n/2^v,#costs,vecmin(Vec(costs)),vecmax(Vec(costs))]);
  );
  moves=Set(Vec(directions));
  require_equal(#moves, 70, "distinct non-torsion absolute-square directions");
  require_equal(Set(vector(#moves,i,1/moves[i])), moves, "inverse closure");
  require_equal(vecmin(Vec(energies)), 31, "best one-step energy");
  require_equal(norm(unit),1,"escaping multiplier is a unit");
  require_equal(coefficient_energy(g*unit,n),19,"escaping energy");
  print("Move conductor, count, minimum, maximum = ", Vec(places));
  print("Generator energy = 23; best single ratio = 31; product = 19");
  print("Escaping unit = ",lift(unit));
  print("Shortest physical word = ",lift(g*unit));

  whole_ball=ball(gram,19);
  expected=concat([vector(n)],vector(2*n,j,Vec(coefficient_vector(z^(j-1)*unit,n))));
  require_equal(Set(vector(#whole_ball,i,Vec(whole_ball[i]))),Set(expected),
                "complete closed ball and predicted signed orbit");
  grades=Set(vector(#whole_ball,i,whole_ball[i]~*gram*whole_ball[i]));
  norms=Set(vector(#whole_ball,i,norm(Mod(Polrev(Vec(whole_ball[i])),p))));
  require_equal(#whole_ball,33,"signed closed-ball count, including zero");
  require_equal(grades,[0,19],"all attained grades through 19");
  require_equal(norms,[0,1],"all multiplier norms through 19");
  print("Ideal index = ",matdet(mult),"; signed minima = ",#whole_ball-1,
        "; closed-ball grades = ",grades,"; multiplier norms = ",norms);
};

test_base();
