\\ Run with gp -fq. All branch bounds and leaf comparisons use rational arithmetic.
\\ The recursion uses the current wall's LDL data, basis and coordinate column.
check_leaves(i, budget) = {
  nodes++;
  if(i == 0,
    if(coords == zero, return());
    my(w = basis * coords, profile = [norml2(w), norml2(physical * w)]);
    if(sden * profile[1] + snum * profile[2] != cap, error("word below wall"));
    my(key = if(profile == left, 1, if(profile == right, 2, 0)));
    if(key == 0, error("third profile at wall"));
    counts[key]++;
    return()
  );
  my(c = sum(j=i+1,n,tri[i,j]*coords[j]), d = denominator(c), h = numerator(c));
  my(radius = sqrtint(floor(budget*d^2/pivots[i])));
  for(k=ceil((-radius-h)/d), floor((radius-h)/d),
    coords[i] = k;
    check_leaves(i-1, budget-pivots[i]*(k+c)^2)
  );
};

run() = {
  n = 64;
  my(z = Mod(x, x^n+1), f = z^10+z^9-z^7-z^6-z^5-z^4-z^3+z+1, b = 127/f);
  if(norm(f)!=127^2 || denominator(Vec(lift(b)))!=1, error("endpoint generator"));
  physical = matrix(n,n,i,j,polcoef(lift(b*z^(j-1)),i-1));
  my(M = physical~*physical, eye = matid(n));
  my(grades = [[1,1523529],[2,228814],[3,135823],[5,48387],[6,32258],[9,16129]]);
  my(reps = [1, -z^63-z^17, -z^63-z^57-z^51, -z^63-z^62-z^61+z^56-z^4, -z^63-z^62+z^57+z^56-z^54-z, f]);
  for(j=1,#grades,
    if([norml2(Vec(lift(reps[j]))),norml2(Vec(lift(b*reps[j])))] != grades[j], error("representative grade"));
    if(valuation(norm(reps[j]),127)!=if(j<4,0,2), error("norm valuation"))
  );
  if(reps[4]/f!=z^58-z^57+z^56 || reps[5]/f!=z^55-z^54,error("sparse quotient identities"));
  zero = Col(vector(n));
  for(s=1,#grades-1,
    left = grades[s]; right = grades[s+1];
    my(t = (right[1]-left[1])/(left[2]-right[2]));
    sden = denominator(t); snum = numerator(t); cap = sden*left[1]+snum*left[2];
    my(G = sden*eye+snum*M);
    basis = qflllgram(G);
    if(abs(matdet(basis))!=1, error("basis index"));
    [tri,pivots] = qfgaussred(basis~*G*basis,1);
    if(tri~*matdiagonal(pivots)*tri!=basis~*G*basis || vecmin(pivots)<=0,error("LDL identity"));
    counts = [0,0]; coords = zero; nodes = 0;
    check_leaves(n,cap);
    if(counts != [128,128],error("orbit population"));
    print([t,left,right,counts,nodes])
  );
};

default(parisizemax,1000000000);
run();
