# Exact global-ball moment control

Unexecuted design; four fixed cases, one reviewed/sealed run, aggregate wall
cap30 seconds including producer/checker imports. This is an algebra control,
not a general solver benchmark or an acquisition-success theorem. No earlier
optimizer/checker is rerun. Higher-power outcomes are retained without tuning.

1. E=Q(zeta8), m=2, scalar H=1, B=1, local f=1+z*bar(z).
   Acquire the local complex Gaussian moment A(t)=1+2t+2t^2 by explicit
   Wick contraction. Norm-rel of this rational polynomial is A(t)^2.
   The global ball has squared-radius sum at most2; transfer coefficient l
   by2^l*2!/(2+l)!. Expected mean341/45. Independently integrate
   (1+s1)^2(1+s2)^2 over s1,s2>=0,s1+s2<=2 with density1/2.
2. Same field and ball, f=z+bar(z). Local A(t)=2t, expected global mean4/3.
   Independently use real four-dimensional ball moments for
   16*x1^2*x3^2 at radius squared2.
3. E=Q(i), Gaussian rank2, B=3, q=|z1|^2+|z2|^2, and the integer coset
   sum of the four real coordinates odd. Then q is odd. Let
   P=(q-1)(q-3)/8. For q=2k+1, P=k(k-1)/2 is integral; q=5 is attained by
   (2,1,0,0), giving P=1, so the value divisor8 is exact. At d=1,2,4 compute

       F_d=M_(4d)*E_ball[P^(2d)],
       M_T=binomial(v+2+T,T)-binomial(v+T,T-2), v=4.

   Producer expands complex monomials and contracts them by Wick; checker
   independently integrates the univariate polynomial against2q/9 on[0,3].
   Expected base F_1=273/160>1. Higher powers have no predeclared pass claim;
   record exact outcomes and inherited powers F_1^d. The polynomial itself
   is supplied as this explicit algebra control: its two zero levels are
   already determined by the odd energy grid. This is not hidden evidence
   of general input-only relation acquisition.
4. Gaussian unit disk, P=1-|z|^2. Sphere squared mean is0, whereas ball
   squared mean is1/3. Independently integrate over squared radius[0,1].
   For local basis(1,|z|^2), verify the t coefficient matrix
   A1=[[0,1],[1,0]] is indefinite, with vector(1,-1) giving-2. Thus the
   coefficient matrices are not individually PSD leaves for a naive JL
   construction. No approximate sketch is used in this exact control.

Save every polynomial coefficient, Gaussian contraction, rational mean,
dimension factor, power outcome and operation/bit counter. The independent
checker imports no producer and uses literal polynomial integration, real
ball moments and the sharp integer-value witness. It rejects three fixed
artifact corruptions. Hashes bind sources and the four-case panel. Failed
processes and partial artifacts are retained; no rerun or adjustment is
authorized by this protocol. Counts cover instrumented rational polynomial
operations; process time includes native arithmetic and serialization.

The formulas tested are from the companion
[global-ball acquisition theorem](../GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md).
The control does not execute its integer-mixture optimization or establish
the existence/readout of useful banks on arbitrary lattice inputs.
