# One-level descent of nonsplit integral profile-six norms

For every dyadic n>=8, a nonsplit quadratic profile-six value with integral
relative norm and sufficiently small local dyadic discriminant has its norm
in the next smaller standard dyadic field. The proof excludes the entire
primitive mean-four branch and uses the earlier mean-six square identity.
The strict tiny-discriminant gate D^324<2^n is sufficient. This is a
necessary field-descent restriction, not an original-word optimizer or
a repeated-descent algorithm.

The author, root, proof auditor and Socratic peer completed full saved-text
review of this assembled repository copy, including the degree-32
completion and final input clarifications, and returned PASS.
No mathematical program, experiment, import, build or replay was run.

## 1. Actual input, prior filters, and the conclusion

Let n>=8 be dyadic, K=Q(x), x=zeta_(2n), R=O_K, and t_j=x^j+x^(-j).
Let gamma be a totally positive value in a nonsplit quadratic CM
extension E/K, with gamma dagger-fixed and Tr_(E/K)(gamma)=6. Suppose

    u=Norm_(E/K)(gamma) is integral in K,
    gamma is noncentral, so 0<u<9 at every embedding,
    d=9-u, E=K(sqrt(d)).

The value gamma is integral in the maximal order of E, because it
satisfies X^2-6X+u=0 with u in R. This does not assert membership in
an acquired nonmaximal order O.

Let delta be the exponent at the unique dyadic prime of the maximal
relative discriminant of E/K. The local hypothesis is

    delta<n/2.                                             (A)

Then u has no odd real Fourier lag, and hence u belongs to Q(x^2),
the next smaller standard dyadic field. A central value gamma=3 has
u=9 and already satisfies that conclusion. For an acquired actual
order O with D=Norm_K disc(O/R), D^324<2^n implies (A), since the
maximal field discriminant divides the actual order discriminant.
No enlargement of O or its original word module is part of this result.

The prior [dyadic coefficient filters](DYADIC_SPARSE_NORM_RIGIDITY.md)
prove that there is at most one odd Fourier coefficient and that a
nonzero one is +/-2. Under (A), an odd lag reduces the mean c to 4 or 6.
Their Section 2c proves that the entire mean-six branch is split:

    u=6-t_(2a)+2 epsilon t_a,
    9-u=(t_a-epsilon)^2.

It remains to exclude mean four. Write that branch as

    u=4+2 epsilon t_a+sum_even a_j t_j,
    a odd, 0<a<n/2, epsilon=+/-1,
    0<u<9,                 sum_even a_j^2<=5.

The exact prior binary test is, with N=n/4 and y a formal variable,

    A B=B_a=y^((a-1)/2)+y^(-(a+1)/2)
            in F_2[y]/(y^N+1).                            (B)

A-1 records the parity of coefficients at 4-divisible real lags;
B records those at lags congruent to 2 modulo 4, with the shifted
reciprocal convention retained below. Normalized averages and relative
traces use the conventions of the cited note. No word realization or
unknown coefficient frame is assumed. Equation numbers restart within
each section.

## 2. Reducing mean four to two or four even lags

### 2.1. At most one coefficient at a lag divisible by four

Put K_0=Q(x^4). Normalized relative trace of the positive weighted Gram
on 1,x^a gives, for weights u and 9-u respectively,

    [[e,2 epsilon],[2 epsilon,e]],
    [[9-e,-2 epsilon],[-2 epsilon,9-e]],
    e=4+sum_(4|j)a_j t_j.                              (2)

Hence 2<e<7 at every embedding. The integral real element alpha=e-2
has mean2 and lies in (0,5). Orthogonality gives

    4+2 sum_(4|j)a_j^2=av(alpha^2)<5 av(alpha)=10.

Thus the sum of squares is at most2. A nonzero coefficient is +/-1,
and there are at most two. The zero and one-coefficient cases already
give the claimed bound. At n=8 no nonzero 4-divisible real lag exists;
at n=16 at most one exists, so the following two-lag argument is only
needed when those representatives actually exist.

Suppose there are two distinct lags j,l, with signs s,t, and put

    v=alpha-2=s t_j+t t_l, -2<v<3,
    av(v)=0, av(v^2)=4.                                (3)

If v_2(j)=v_2(l)=r, the automorphism x->x^(1+n/2^r) flips both terms.
Its exponent is odd since j,l<n/2. Therefore v and -v lie in (-2,3),
forcing |v|<2 everywhere, contrary to av(v^2)=4.

If the 2-adic valuations differ, the mixed cubic-linear traces vanish:
nonzero coincidences would make l congruent to +/-j or +/-3j modulo n,
preserving its 2-adic valuation. Also av(t_j^2 t_l^2)=4. The only
additional square-square collision is j+l=n/2, again requiring equal
2-adic valuations. An individual fourth moment is6 except for the
unique representative j=n/4, whose moment is4. At most one lag is
that representative. Hence

    av(v^4)>=4+6+6*4=34.                               (4)

But -2<v<3 gives

    (v+2)(3-v)(v+1/2)^2
      =-v^4+(27/4)v^2+(25/4)v+3/2 >=0.

Averaging (3) gives av(v^4)<=57/2<34, a contradiction. Consequently

    at most ONE coefficient a_j with 4|j is nonzero,
    and it is +/-1.                                   (5)

Equivalently A=1 or A=1+y^h+y^(-h), with 0<h<n/8.

### 2.2. The A=1 branch has no positive value

By (5), A=1 makes all actual 4-divisible coefficients zero; there is
no invisible coefficient of size two in that class. Equation (B) makes
B a single shifted reciprocal pair. The disjoint pair supports force
exactly one odd-multiplicity even coefficient, of magnitude1, at the
folded lag 2a. Any other nonzero even coefficient has magnitude2, and
energy at most5 permits only one. The source already excludes the
single-even-coefficient case at mean4. Therefore A=1 leaves exactly

    u=4+2 epsilon t_a+h,
    h=s t_(2a)+2 eta t_b,
    s,eta in {1,-1}, b=2 mod4,
    b distinct from the folded real lag 2a.             (6)

Folding signs are absorbed into s. Relative trace of the strictly
positive product u(9-u) to K_0 gives

    Tr_(K/K_0)(u(9-u))/4=12-h^2>0.                     (7)

Indeed h is negated by x->ix and h^2 belongs to K_0; the odd part
f=2 epsilon t_a has relative squared trace8, and mixed odd terms
vanish. Thus h^2<12 everywhere.

View h in K'=Q(x^2), of degree n'=n/2. Its two real lags are distinct
and odd. Galois/sign normalization, preserving h^2, makes
h=t_1+2 eta' t_c with c odd, 3<=c<n'/2. At n'=4 there is only one
odd representative, so (6) is impossible. The moments are

    av(h^2)=10,
    av(h^4)=198-48*1_(c=n'/2-1)
       +8 eta' av(t_1^3 t_c)+32 eta' av(t_1 t_c^3).    (8)

For n'>=16 the complementary case has both cubic-linear moments zero
and fourth moment150. Otherwise the first moment is2 only at c=3,
and the second is-2 only at 3c=n'-1 or n'+1. They cannot both occur
for dyadic n'>=16. Thus av(h^4)>=134 and

    max h^2>=av(h^4)/av(h^2)>=67/5>12,                (9)

contradicting (7). This excludes A=1 for n>=32.

For n=16 normalize the ORIGINAL primitive a to1 by a Galois
automorphism. The extra folded even lag is then6, so

    h=s(t_2+2 eta' t_6).

If eta'=-1, choose the embedding angle 3pi/16. There

    |h|=sqrt(2-sqrt(2))+2sqrt(2+sqrt(2))>sqrt(12),

already contradicting (7). For a rational comparison,
sqrt(2+sqrt(2))>9/5, so the second term alone exceeds sqrt(12).
If eta'=+1, at angle pi/16 the magnitude of h is

    H=sqrt(2+sqrt(2))+2sqrt(2-sqrt(2))>3.

Indeed the first term exceeds9/5 and the second exceeds3/2.
The odd amplitude is F=4cos(pi/16)>3. The deck partner x->-x
preserves h and reverses that odd term. For s=+1 one value is
4+H+F>10>9; for s=-1 one value is 4-H-F<0. Both violate positivity
and the upper cap. This handles both signs and the small-degree case.
At n=8 there was no second odd lag in K', so A=1 is excluded for
every n>=8 under (B).

### 2.3. The remaining finite-support shape

Every survivor therefore has exactly one 4-divisible real coefficient
of magnitude1, so A=1+y^h+y^(-h). The remaining coefficient energy is
at most4. The parity sum in Section 2b of the cited dyadic note is odd.
A coefficient of size2 would exhaust that remaining energy and leave no odd parity, so all
other nonzero even coefficients are +/-1. There are ONE or THREE of
them, all at j=2 mod4. Thus the only shapes left here have two or four
nonzero even coefficients, all of magnitude1, and obey (B).

The next sections exclude these remaining shapes. This support
reduction alone does not provide original-word realization.


## 3. Exact sparse binary-trinomial support classification

Let N>=4 be a power of two, C_N=F_2[y]/(y^N+1),
0<h<N/2, and A=1+y^h+y^(-h). Let a be odd and let

    B_a=y^((a-1)/2)+y^(-(a+1)/2),  A B=B_a.

The augmentation of A is one, so it is a unit. All weights below
count nonzero coefficients in the unique degree<N representative.

### 3.1. The inverse on one cyclic factor

For a dyadic M>=4 put F=(1+z+z^(-1))^(-1) in C_M.
Let epsilon=(-1)^(log_2 M), so M=epsilon modulo3. Explicitly,

    F_j=1 unless j=-epsilon modulo3,  0<=j<M.

Checking three consecutive coefficients gives
F_(j-1)+F_j+F_(j+1)=0 away from j=0, with indices modulo M;
the wrap at j=0 gives one. This verifies the inverse directly.
Consequently

    weight(F)=(2M+epsilon)/3,
    (1+z^3)F=z+z^2.

### 3.2. Weight of a primitive shifted difference

Now take M=N and odd 0<r<N. Put D_r=(1+z^r)F.
If 3 divides r, the geometric-series identity gives

    D_r=(z+z^2) sum_(j=0)^(r/3-1) z^(3j),

whose exponents are distinct and smaller than N. Hence its weight is
2r/3. Replacing r by N-r only shifts D_r, so if 3 divides N-r its
weight is 2(N-r)/3.

In the remaining case r=-N modulo3. Set m=N+r, divisible by3.
The same geometric sum for D_m=D_r has 2m/3 terms before reduction.
As m<2N, only pairs i,i+N can collide. They collide exactly for

    1<=i<=r-1,  i=N modulo3.

There are (r+epsilon)/3 such pairs, epsilon=(-1)^(log_2 N).
Each collision deletes two terms. Therefore

    weight(D_r)=2r/3                  if 3|r,
                2(N-r)/3             if 3|(N-r),
                2(N-epsilon)/3       otherwise.       (1)

The cases are disjoint since N is prime to3. In particular, for N>=8,

    weight(D_r)=2 iff r=+/-3 modulo N,
    weight(D_r)=6 iff r=+/-9 modulo N.                (2)

At N=8, the third case of (1) gives weight6 at r=1,7, precisely
+/-9 modulo8. At N=4 every odd r has weight2 and is +/-3 modulo4;
weight6 is impossible.

### 3.3. Classification of the two- and six-term solutions

Put g=gcd(h,N), M=N/g, and z=y^h. The inverse of A belongs to the
subring supported on exponents divisible by g, and has the weight in
Subsection 3.1 with cycle length M. If g>1, the two shifts in B_a A^(-1)
have exponents in distinct residue classes modulo g, since their
shift difference is the odd integer a. They are disjoint. Thus

    weight(B)=2(2M+(-1)^(log_2 M))/3.

Because 0<h<N/2, M>=4. Weight2 is impossible; weight6 forces M=4.
In that event g=N/4 and the allowed range of h forces h=N/4.
This nonunit case can occur only for N>=8.

If g=1, multiplication of exponents by h^(-1) modulo N turns
B_a A^(-1), up to a monomial factor, into D_r with
r=a h^(-1) modulo N. Subsections 3.1--3.2 prove:

    weight(B)=2:
      h odd and a=+/-3h modulo N;

    weight(B)=6:
      either h=N/4 with N>=8,
      or h odd and a=+/-9h modulo N with N>=8.        (3)

For every admissible (h,a), B is uniquely obtained by polynomial
arithmetic in C_N. The original shifted-reciprocal convention is
retained. In particular, a modulo N does NOT determine the exact
original cosine lag: replacing a by a+N shifts B by y^(N/2).

### 3.4. Consequence for the primitive mean-four support bank

Combine (3) with the independently derived shape restriction in
Section 2 above: exactly one 4-divisible
even lag of coefficient +/-1 and one or three 2-mod4 even lags, also
of coefficient +/-1. Here N=n/4 and that first lag is 4h.

There are O(N) possible pairs (h,a), retaining 0<a<2N and odd a:
each odd h has at most four a-values from either congruence in (3),
and h=N/4 admits O(N) a-values. B is unique for each pair. Each support
has at most four even coefficients and one odd coefficient of size2,
so only a constant number of sign choices remain. Exact original
positivity and the full discriminant tests may still discard them.

Thus this is an O(n) SUPPORT/VALUE candidate bank for this primitive
branch, not a solution of original-word representation, a bound on
norm-prime support, or a global minimum algorithm. Values with no odd
lag, nonintegral values and arbitrary minimum levels are not covered.


## 4. Excluding the two-even support

Use the hypotheses and proved support restriction of
Section 2. Thus n>=8 is
dyadic, x=zeta_(2n), t_j=x^j+x^(-j), and a primitive mean-four norm has
exactly one odd coefficient2 epsilon at t_a. Its even coefficients
are all +/-1, with exactly one lag divisible by4 and either one or
three lags congruent to2 modulo4. It is required that0<u<9 at every
embedding and that the exact binary-product identity AB=B_a holds.

This section excludes the case with only TWO even coefficients. It does
not exclude the remaining four-even support or prove original-word
realization.

### 4.1. Exact support and folding

Put N=n/4. In the two-even case write

    A=1+y^h+y^(-h),  0<h<N/2,
    B=B_b=y^((b-1)/2)+y^(-(b+1)/2),
    b odd, 0<b<N.

Here the actual even lags are4h and2b. At n=8 no h exists, so this
case is already impossible. Hence assume n>=16.

Introduce z with z^2=y, in F_2[z]/(z^(2N)+1), and put
T_j=z^j+z^(-j). Multiplication of AB=B_a by z gives

    T_b+T_(b+2h)+T_(b-2h)=T_a.                     (1)

Odd reciprocal pairs T_j form a basis indexed modulo2N and sign.
The last two pairs on the left cannot coincide: equality would force
4h=0 modulo2N or2b=0 modulo2N, both excluded by the ranges and odd b.
Thus T_b must cancel one of them. This happens exactly when
h=b or-b modulo N, and the remaining pair is T_(3b). Consequently

    a=+/-3b modulo2N.                              (2)

Apply a Galois automorphism taking x^b to x. Folding every real lag
back into the original coefficient basis changes only signs. Since
4h=+/-4b modulo n, and (2) retains the exact modulus n/2, the value
becomes

    u=4+2 epsilon t_a+s t_2+tau t_4,
    a=3 or n/2-3,  epsilon,s,tau in {1,-1}.         (3)

The second possibility for a must be retained: a congruence modulo
n/2 is not a congruence modulo n. This is why both cosine and sine
cases appear below.

### 4.2. Embeddings and deck partners

At an embedding x=exp(i theta), theta=q pi/n with q odd, put

    E(theta)=4+2s cos(2theta)+2tau cos(4theta).

The deck automorphism x->-x fixes the even part and reverses the odd
part. Thus both of the following values must belong to(0,9):

    E(theta)+/-4|cos(3theta)|,  if a=3;
    E(theta)+/-4|sin(3theta)|,  if a=n/2-3.          (4)

The sine formula follows from
cos(q pi/2-3theta)=+/-sin(3theta). It therefore includes all signs
introduced by folding and removes epsilon from the case analysis.

### 4.3. The cosine case a=3

If s=tau, use theta=pi/n. Since n>=16,

    cos(2theta)>9/10,
    cos(4theta)>7/10,
    cos(3theta)>7/10.

For s=tau=+1 the upper value in(4) exceeds10; for s=tau=-1 the
lower value is negative.

If s=+1,tau=-1, use theta=pi/2-pi/n, in(pi/3,pi/2). The lower
value in(4), divided by4, is

    1+cos(3theta)+sin(3theta)sin(theta).

Factor it as

    2cos(3theta/2)
      [cos(3theta/2)+sin(3theta/2)sin(theta)].

The first factor is negative. Writing c=cos(theta/2), the bracket is

    8c(c^2-1/2)(5/4-c^2)>0.

The lower value is therefore negative.

If s=-1,tau=+1, use theta=pi/4+pi/n, in(pi/4,pi/3). The lower
value divided by4 is

    1+cos(3theta)-sin(3theta)sin(theta)
      =2cos(3theta/2)
         [cos(3theta/2)-sin(3theta/2)sin(theta)]<0,

because the first factor is positive and
cot(3theta/2)<=sqrt(2)-1<sin(theta).

### 4.4. The sine case a=n/2-3

If s=-tau, use theta=pi/8+pi/n, in(pi/8,3pi/16]. Both relevant
sines are positive, and

    sin(3theta)(1+sin(theta))
      >=cos(pi/8)(1+sin(pi/8))>5/4.                (5)

For the last inequality, cos(pi/8)>9/10 and
cos(pi/8)sin(pi/8)=sqrt(2)/4>7/20. Since
E=4+4s sin(3theta)sin(theta), s=+1 makes the upper value in(4)
exceed9, while s=-1 makes the lower value negative.

If s=tau=+1, use theta=pi/4-pi/n, in(pi/6,pi/4). The lower
value divided by4 is

    1-sin(3theta)+cos(3theta)cos(theta)<0.

Indeed cos(3theta)<0 and

    -cos(3theta)/(1+sin(3theta))
      =tan((3theta-pi/2)/2)
      <=tan(pi/8)<cos(theta).

If s=tau=-1, use theta=pi/n, in(0,pi/6). The lower value divided
by4 is

    1-sin(3theta)-cos(3theta)cos(theta)<0,

because cos(3theta)>0 and
cos(3theta)/(1+sin(3theta))<cos(3theta)<cos(theta).

Every selected q is odd for dyadic n>=16, including the endpoints at
n=16. Thus all are actual field embeddings, not continuous-circle
tests substituted for the finite conjugate set.

All sign choices in(3) contradict0<u<9. The two-even support is
therefore impossible. Combined with the previously reviewed shape
restriction, any remaining primitive nonsplit mean-four value has
FOUR even coefficients, all +/-1: one at a4-divisible lag and three
at2-mod4 lags, still subject to the exact AB equation. This remains a
necessary support restriction, not a selector or global algorithm.


## 5. Excluding the order-four support

Use the primitive mean-four support restriction and binary inverse
classification in Sections 2 and 3. In the nonunit
six-term branch, N=n/4>=8 and h=N/4. Galois-normalize the odd lag to1.
The inverse A^(-1)=A makes the three remaining even lags exactly
2,N-2,N+2. All signs are retained, so the norm has the form

    u=4+2 epsilon t_1+s t_N+b t_2+c t_(N+2)+d t_(N-2),
    epsilon,s,b,c,d in {+1,-1}, n>=32.                (1)

We prove that (1) cannot satisfy 0<u<9 at every embedding. In fact
some conjugate is negative. No discriminant estimate is used here.

At an embedding x=exp(i theta), theta=k pi/n with odd k, put

    T=t_N=2 cos(k pi/4), W=2 sin(k pi/4).

The pair (T,W) runs over all four independent sign choices
(+/-sqrt(2),+/-sqrt(2)) as k varies modulo8. The deck partner k+n
preserves T,W and every even-lag term, and reverses the odd term.
Thus among a deck pair the odd contribution can always be chosen
as -4|cos theta|. This choice is independent of epsilon.

### 5.1. Equal signs c=d

Here t_(N+2)+t_(N-2)=T t_2. Put z=2 cos theta. After choosing the
deck partner with negative odd contribution, when z>=0 the value is

    f_T(z)=(b+cT)z^2-2z+4-2b+(s-2c)T.             (2)

First suppose (b,sc) is not (1,-1). Choose T=-c sqrt(2) and an odd
k with 1<=k<=3 giving that T. Then theta<=3pi/n<3/10 and

    0<=2-z<=theta^2<9/100.

At the endpoint z=2, (2) equals

    2b-(sc+2)sqrt(2) <= 2-3sqrt(2) < -11/5.

The other possibilities have still smaller endpoints. On [0,2],
|f_T'(z)|<=4|b+cT|+2<12. Therefore

    f_T(z)<-11/5+12*(9/100)<0.

For the remaining case b=1,s=-c, choose T=c sqrt(2) and k=n/2+r,
where r is1 or3 giving that T. Since n/2 is divisible by8, the phase
condition is unchanged. Now |z|<=2|r|pi/n<3/5. Even before choosing
the better deck sign, (1) is at most

    (1+sqrt(2))z^2+2|z|+2-3sqrt(2)
      < (5/2)*(9/25)+6/5+2-21/5 = -1/10.

This excludes all equal-sign cases. The elementary bounds used are
7/5<sqrt(2)<3/2 and pi<16/5.

### 5.2. Opposite signs c=-d

Now t_(N+2)-t_(N-2)=-2W sin(2theta), so

    u=4+sT+2b cos(2theta)+4 epsilon cos theta
                         -2cW sin(2theta).          (3)

If b=-1, choose an odd k in {1,3,5,7} with T=-s sqrt(2) and
W=c sqrt(2). These phase signs are independently selectable.
Using pi<22/7, we have 0<theta<=7pi/32<11/16<pi/2, so the last term of (3) is
nonpositive. Choose the deck partner making the odd term negative.
Writing z=2 cos theta, we have

    z>=2-theta^2>2-(11/16)^2>3/2.

Consequently

    u<=6-sqrt(2)-z^2-2z
      <6-7/5-9/4-3<0.

If b=1, choose r in {+1,+3,-3,-1} giving the desired phase signs
T=-s sqrt(2), W=c sqrt(2), and set k=N+r. As N is divisible by8,
these phase signs are retained. Put theta=pi/4+delta with
|delta|<=3pi/n<3/10. This lies in (0,pi/2). We have

    |cos(2theta)|=|sin(2delta)|<3/5,
    sin(2theta)=cos(2delta)>4/5,
    cos(theta)>9/20.

For the last inequality, cos(theta)>=cos(pi/4+|delta|)
> (1-9/200-3/10)/sqrt(2) > (131/200)*(7/10)>9/20,
using sqrt(2)<10/7. Choosing the negative odd deck term in (3) gives

    u<4-7/5+6/5-4*(9/20)-2*(7/5)*(4/5)
      =-6/25<0.

This excludes every opposite-sign case and proves the claim.

The order-four support branch therefore supplies no positive norm.
This does not yet exclude the other six-term branch with h odd and
a=+/-9h modulo N, nor provide an original-lattice optimizer.


## 6. Excluding the unit-nine support in every remaining degree

Use the primitive mean-four shape restriction and the binary-trinomial
support classification. After the two-even and order-four exclusions,
the remaining six-term branch has h odd and

    a=+/-9h modulo N, N=n/4.

The six-term family requires n>=32. Apply the Galois automorphism with exponent
9a^(-1) modulo2n. The odd lag becomes9. The congruence makes h become
+/-1 modulo N, so the unique 4-divisible actual lag becomes +/-t_4
after folding modulo n. The binary equation is now

    (1+y+y^(-1)) B=B_9.

Its unique solution is B=B_1+B_5+B_7, by the exact identity

    (1+z^2+z^(-2))(T_1+T_5+T_7)=T_9
       in characteristic two, T_j=z^j+z^(-j).

The actual even lags are2,10,14, with all original signs retained.
Thus the remaining value is conjugate to

    u=4+2 epsilon t_9+s t_4+H,
    H=b t_2+c t_10+d t_14,
    epsilon,s,b,c,d in {+1,-1}.                     (1)

Here t_j=x^j+x^(-j), x=zeta_(2n). This normalization fixes the odd
lag exactly, not merely modulo N, avoiding any lost cosine/sine phase.

### 6.1. Positivity gives a strict weighted inequality

Put K_0=Q(x^4), E=4+s t_4, f=2 epsilon t_9. Under x->ix,
E is fixed and H is negated. Normalized relative trace kills f and
all its mixed terms, and sends f^2 to8 because t_18 is not retained.
Consequently the strictly positive element u(9-u) has relative trace

    Tr_(K/K_0)(u(9-u))/4
       =E(9-E)-H^2-8=12+s t_4-t_4^2-H^2>0.        (2)

Multiply by H^2 and take normalized rational trace. Since H is a
nonzero element of a number field, H^2 is positive at every embedding,
so the resulting inequality is strict:

    av(H^4)<12 av(H^2)+s av(H^2 t_4)-av(H^2 t_4^2). (3)

### 6.2. Exact moments contradict the bound for n>=64

Assume n>=64 and work in K'=Q(x^2), whose degree n'=n/2 is at least32. Its three
frequencies in H are1,5,7. Every exponent in the needed products
has absolute value at most28<n', so nonzero exponents have zero trace.
Put p=cd and q=bc. The exact moments are

    av(H^2)=6,
    av(H^4)=90+24p,
    av(H^2 t_4)=2+4p,
    av(H^2 t_4^2)=12+4q.                           (4)

For detail, the three fourth powers contribute18 and the three
square-square terms contribute72. The sole additional fourth-order
frequency relation is2*1+5-7=0. Its contribution is24cd. In H^2 the
coefficient at the half-field lag2 is1+2cd, and the coefficient at
lag4 is2bc. The latter two identities and t_2^2=2+t_4 in half-field
notation give the last two moments in (4).

Substituting (4) into (3) requires

    90+24p < 60+s(2+4p)-4q.                        (5)

If p=1 the left side is114 and the right side is at most70.
If p=-1 the left side is66 and the right side is at most66.
Both contradict the strict inequality. Thus (1) cannot be positive
with u<9 at every embedding.

### 6.3. The folded n=32 moments and its remaining sign cases

Keep the ORIGINAL t_j notation when n=32. In particular,

    t_16=0, t_20=-t_12, t_24=-t_8, t_28=-t_4.

With p=cd, q=bc and bd=pq, the exact square is

    H^2=6+2p t_4+2(q-p)t_8+[2q(1+p)-1]t_12.

Orthogonality of the real coefficient basis gives

    av(H^4)=78+16p-8q-24pq,
    av(H^2 t_4)=4p,
    av(H^2 t_4^2)=12+4(q-p).

Thus the still-strict inequality(3) requires

    78+16p-8q-24pq < 60+4sp-4q+4p.                 (6)

For (p,q)=(1,-1) the left side is126 and the right side at most72;
for (-1,1) they are78 and at most56. For (1,1), the left side62
leaves only s=1. The pair (-1,-1) leaves either sign s. These are
the only cases that need a further embedding test.

Use the actual embedding x=exp(3pi i/32), and abbreviate

    A=cos(3pi/8), B=cos(3pi/16), C=cos(pi/16),
    D=cos(5pi/16), Z=cos(5pi/32).

The following strict rational bounds suffice:

    3/8<A<2/5, 4/5<B<21/25, C>49/50,
    11/20<D<3/5, Z>7/8.                           (7)

For completeness, A^2=(2-sqrt(2))/4 lies between1/7 and3/20,
using7/5<sqrt(2)<10/7. This proves the A bounds. The identities
B^2=(1+A)/2 and D^2=(1-A)/2 give the B bounds and D<3/5.
Also A^2<3/20<(39/100)^2, so D^2>61/200>121/400 and D>11/20.
Finally cos(t)>1-t^2/2 and pi<16/5 give C>49/50 and Z>7/8.

At this embedding t_4=2A,t_2=2B,t_10=-2C,t_14=-2D. The deck
partner fixes these terms and reverses t_9=-2Z. The two values are
therefore E+/-4Z, whatever the original sign epsilon.

If p=q=1 and s=1, then b=c=d=beta and

    E=4+2A+2beta(B-C-D).

For beta=1, the lower value is negative because

    2(C+D-A-B)+4Z
      >2(49/50+11/20-2/5-21/25)+7/2
      =102/25>4.

For beta=-1, the upper value exceeds9 because

    2(A+C+D-B)+4Z
      >2(3/8+49/50+11/20-21/25)+7/2
      =563/100>5.

If p=q=-1, then c=-b,d=b. Write beta=b; now

    E=4+2sA+2beta(B+C-D).

Here B+C-D-A>4/5+49/50-3/5-2/5=39/50. For beta=1,
even the smaller choice of s makes

    E+4Z>4+2(39/50)+7/2=453/50>9.

For beta=-1, even the larger choice of s makes

    E-4Z<4-2(39/50)-7/2=-53/50<0.

Every case left by(6) contradicts0<u<9. This excludes the n=32
unit-nine family under the local hypotheses alone; no class-number
or full-discriminant fallback is needed.

### 6.4. Consequence and limits

For every dyadic n>=8, combine the mean-four support lemma, the two-even
exclusion, the binary-trinomial classification, the order-four
exclusion and this section: NO mean-four primitive one-odd-lag value
survives the local condition delta<n/2. At n=8 there is no A-pair;
at n=16 the six-term branch is absent and the two-even exclusion
already applies. Subsections 6.2--6.3 cover all remaining degrees.

The already published mean-six theorem gives the only remaining
primitive branch:

    u=6-t_(2a)+2 epsilon t_a,
    9-u=(t_a-epsilon)^2.

In particular, for n>=8 a NONSPLIT quadratic value algebra with
delta<n/2 has no odd Fourier lag in its integral profile-six norm.
Here the local square approximation already makes d square modulo2;
the prior positivity and fourth-moment argument then allows at most
one odd lag. The proof above excludes that last primitive possibility.
Such a norm lies in the next smaller standard dyadic field.

This is a field-descent restriction, not an original-word optimizer.
It does not yet show that the same discriminant hypothesis survives
repeated descent, classify all even-only values, or prove a uniform
quasipolynomial bound for arbitrary minimum levels.


## 7. Acquisition, exact checks, and the remaining task

The proof requires no enumeration over field elements or original words.
The real integral coefficient basis is acquired in the dyadic power basis;
its trace mean, parity supports and binary identity (B) are exact
polynomial written-bit calculations. Section 3 gives at most O(n)
possible supports before the analytic exclusions, with a constant number
of sign choices per support. Finite-ring arithmetic uses degree<n
polynomials over F_2. Thus the coefficient filter and field-membership
conclusion have polynomial written-bit cost with a fixed exponent on
original coefficient height. The proof excludes these cases uniformly;
it does not execute mathematical instances as evidence.

When the actual order discriminant D is already acquired, the full
strict gate is an exact integer-power comparison. The local theorem
instead assumes the stated maximal dyadic discriminant condition;
its use does not assert a free global factorization or order computation.

The [integral-value menu](RESIDUE_SUPPORT_PROFILE_READOUT.md) and
[conductor-free allocation readout](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md)
retain their hypotheses and costs. This theorem removes all primitive
odd-lag candidates in the nonsplit small-dyadic regime; it does not
realize a surviving value in the original ideal. One descent into
Q(x^2) does not imply membership in a field of degree O(log log n),
as required by the fixed-profile
[low-subfield readout](LOW_SUBFIELD_NORM_PROFILE_READOUT.md).
A repeated descent must still transport a valid discriminant or
square-defect hypothesis, retain the actual value and word module,
and charge every branch. No repeated-descent theorem is claimed here.

The [projected-image minimum descent](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md)
continues to preserve all original minima with its stated metric and
trace inverse. Optimizing that same-dimensional image remains separate.
Split value algebras, nonintegral relative norms and arbitrary numerical
minimum levels are not resolved by this coefficient theorem. No new
quasipolynomial exact-SVP or subset-moment acquisition claim is made.

## Prior and review scope

The exact real basis, variance bound, square-defect reduction, at-most-one
odd lag, binary product test, and mean-six square identity are credited
to [DYADIC_SPARSE_NORM_RIGIDITY](DYADIC_SPARSE_NORM_RIGIDITY.md).
The contribution assembled here is the complete mean-four exclusion:
relative-trace support reduction, the explicit sparse trinomial inverse,
the two-even and order-four embedding exclusions, and the exact fourth-
moment argument with its degree-32 folded completion. They establish
one-level necessary norm descent under (A). The arguments are written
in full; no external classification or experiment replaces a proof.

All four full saved-copy reviews are complete. No execution
status, experimental artifact, or global-goal completion is changed.
