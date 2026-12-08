\\ Exact checks for SATURATED_HALF_DEGREE_READINGS.md.
\\ Run from the repository root with gp -q -f research-audits/dyadic-single-row/half-degree-slope-check.gp
m = 4;
Id = matid(m);
Z = matrix(m,m,i,j, if(i==j+1, 1, if(i==1 && j==m, -1, 0)));
g = Id + Z + Z^2;

assertok(ok, msg) = if(!ok, error(msg));
lane(j) = matrix(m,4*m,i,k, if((k-1)\m==j, Id[i,1+(k-1)%m], 0));
noise(j) = (j+1)*Id + Z;

\\ The first fixture has squared source cost 2||x||^2+||y||^2.
A = sum(j=0,3, 3^j * lane(j));
C = sum(j=0,3, noise(j) * lane(j));
Y = mathnf(matconcat([A; C]));
assertok(Y==matid(2*m), "unexpected image lattice");

checkexposure(j) = {
  my(a=3^j, D=noise(j), detrow=matconcat([-D,a*Id]));
  my(firstrow=matconcat([Id,matrix(m,m)]));
  my(gram=Y~*(firstrow~*firstrow+2*a^2*detrow~*detrow)*Y);
  my(shell=qfminim(gram,a^2), words=Y*shell[3]);
  assertok(shell[1]==2*m && shell[2]==a^2, "wrong exposed shell");
  for(i=1, matsize(words)[2],
    my(root=words[1..m,i]/a, second=words[m+1..2*m,i]);
    assertok(denominator(root)==1 && root~*root==1 && second==D*root,
             "wrong exposed root");
  );
  print("exposure lane ", j, ", first-reading multiple ", a,
        ", signed minima ", shell[1], ", minimum ", shell[2]/a^2);
};
checkexposure(2);
checkexposure(3);

\\ Change the second track's norm to ||y/g||^2 and change both readings.
assertok(abs(matdet(g))==1, "g is not a unit");
coef = [3,5,7,11];
capdigit = 1000;
radix = 2*capdigit+1;
F = 1+2*4*m*5*capdigit;
C = sum(j=0,3, coef[j+1]*lane(j));
masked(j) = F*radix^j*Id + noise(j);
A = sum(j=0,3, masked(j)*lane(j));
Y = mathnf(matconcat([C; A]));
CY = Y[1..m,];
AY = Y[m+1..2*m,];

\\ A rational slope and the public readout data suffice here.
decode(slope) = {
  my(equations=AY-slope*CY);
  my(kernel=matkerint(denominator(equations)*equations));
  my(ideal=mathnf(CY*kernel), c0=(ideal*qflll(ideal))[,1]);
  my(label=slope*c0, packed=round(label/F), digits=vector(4));
  assertok(denominator(label)==1, "nonintegral slope lift");
  for(i=1, 4,
    digits[i]=vector(m,k, (packed[k]+capdigit)%radix-capdigit)~;
    packed=(packed-digits[i])/radix;
  );
  my(word=Col(concat(apply(x->Vec(x),digits))));
  assertok(vecmax(abs(packed))==0 && C*word==c0 && A*word==label,
           "bad decoded readings");
  return([word,ideal]);
};

checkline(j) = {
  my(slope=masked(j)/coef[j+1], result=decode(slope));
  my(word=result[1], ideal=result[2], component=lane(j)*word);
  my(physical=g^(-1)*component);
  assertok(ideal==coef[j+1]*Id && component~*component==1, "wrong ideal");
  assertok(word==lane(j)~*component, "wrong source line");
  assertok(physical~*physical==3, "unexpected decoded source cost");
  \\ The line contains g in this lane, which has physical norm one.
  print("slope lane ", j, ", named ideal generator ", coef[j+1],
        ", recovered source cost ", physical~*physical, ", verified line minimum 1");
};
checkline(2);
checkline(3);
