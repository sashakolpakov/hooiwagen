# Sparse positive corrections of actual Schur metrics

Author, root, proof auditor and results auditor completed full saved
final repository-copy reviews through (12), Sections 1--7: all PASS.
The mathematical body is frozen for the reviewed publication batch.
Prior frozen mathematical bodies remain unchanged.
No mathematical program, experiment, verifier, build, import or replay.

An acquired determinant clears the actual Schur image. Multiplying it by
an integral absolute square preserves that integrality and can greatly
reduce its embedding maximum. The finite factor banks below acquire and
compare every proposed correction at their written cost. The dense
monotone profile family is a completely checked special class. Section 7
proves a scoped failure of the fixed bank of short root-difference
products, even when applied to an original minimum. It does not obstruct
input-derived general polynomials, joint frame choices or other metric
normalizations.

## 1. The actual image and an arbitrary integral correction

Let n>=2 be dyadic, zeta=zeta_(2n), K=Q(zeta), R=Z[zeta], and let (L,H) be a
positive integral projective R-lattice. Write q(x)=av_K H(x,x).
For scalars write q0(u)=av_K(u bar(u)).
Supply K-independent ORIGINAL anchors a_1,...,a_t in L, let W be their
K-span, Q=(H(a_i,a_j)), d=det Q>0, and P the orthogonal projector onto
W^perp. The actual image is L'=P L, without saturation or replacement.
The previous Schur identity proves

    d H(L',L') subset R.                                    (1)

For any nonzero p in R put c=d p bar(p). This is a totally positive
integral scalar and c H(L',L') subset R. Thus (L',cH) is again an
acquired positive integral projective marked input, of rank rank(L)-t.
If a written number M bounds the house of c, then every original word
through cap B projects into its corrected ball through M B:

    av_K(c H(Px,Px))<=M q(x)<=M B.                         (2)

All original fibers are still read by the integral anchor readings and
original membership tests in
[the Schur-recursion readout](HS_FRAME_SCHUR_RECURSION.md). No splitting
of the original lattice or enumeration of its gluing quotient occurs.

## 2. A finite sparse-factor bank with an exact certified bound

For a list S of s exponents in {1,...,2n-1}, allowing repetitions, set

    p_S=product_(k in S)(1-zeta^k),
    V_S=||d p_S||_(coefficient,1),
    M_S=2^s V_S.                                           (3)

The empty list is allowed, with p=1. Every displayed factor is nonzero
in the field. The coefficient norm is computed in the degree-n power
basis, with the relation zeta^n=-1. Triangle inequality gives

    house(d p_S bar(p_S))
      <=house(d p_S) house(p_S)<=2^s V_S=M_S.              (4)

This is an exact integer certificate for the full projected cap M_S B.
There is no numerical search over embeddings. The exponents k+n include
the factors 1+zeta^k, so the bank does not silently exclude that sign.

Enumerate all lists of lengths at most s_max, compute (3), and retain
a minimizer of M_S. The number of trials is (2n)^{O(s_max)}. Coefficients
of p_S have total absolute value at most 2^s, so written coefficient
heights, products and corrected Gram entries are polynomial in the
input bits, n and s_max. Failed trials are charged. In particular
s_max=O(log log n) is affordable; if some retained V_S is polylogarithmic
and B is polylogarithmic, (2) gives a polylogarithmic corrected cap.
Section 7 shows that this fixed short-product bank need not contain a
passing correction on every input, even when selection within the bank
is adaptive.

A plain integral sum c=d sum_j p_j bar(p_j) does not improve the
existence question: every nonzero summand is already an integral positive
correction and is pointwise at most c. A rationally weighted sum whose
aggregate alone is integral requires separate arithmetic and is outside
this observation.

## 3. Correct the diagonal profiles separately before taking the determinant

Put h_i=H(a_i,a_i). Suppose a bank supplies p_i in R nonzero and a
certified bound house(h_i p_i bar(p_i))<=M_i. Hadamard gives

    c=d |product_i p_i|^2
      <=product_i(h_i |p_i|^2)<=product_i M_i
      at every embedding.                                 (5)

Thus the original projected cap is B product_i M_i. This avoids bounding
a high moment of the uncorrected determinant profile.

The choices are independent. For each h_i enumerate its bank (3), with
d replaced by h_i, and choose p_i minimizing its certified M_i. These
individual minima minimize the product bound. The total search cost is

    sum_i (2n)^{O(s_i)} poly(written bits)
      <=t(2n)^{O(max_i s_i)} poly(written bits),             (6)

not a required Cartesian product of the banks. Constructing the final
p=product_i p_i has polynomial cost in the total factor length. Include
p_i=1 among every bank's choices. If t is fixed and B and all selected M_i
are polylogarithmic, the corrected cap remains polylogarithmic. This is
a conditional success criterion for a fully acquired correction bank,
not a uniform existence theorem.

## 4. Monotone and bounded-variation anchor profiles

For a totally positive real integral profile write

    h=b+sum_(j=1)^m a_j(zeta^j+zeta^(-j)),
    b=av_K h,  a_(m+1)=0,  m<=n/2-1,
    V=sum_(j=1)^m |a_j-a_(j+1)|.

The Laurent exponents after multiplication by 1-zeta lie in [-m,m+1],
whose width is at most n-1, so negacyclic reduction identifies no two
of them. Directly subtracting adjacent coefficients gives

    ||(1-zeta)h||_1
      =2|b-a_1|+2V,
    M=2||(1-zeta)h||_1=4(b-a_1+V)<=4b+8V.              (7)

Here |a_1|<b follows from positivity and the strict triangle inequality
in its normalized Fourier coefficient; V>=|a_1| by telescoping. If the
coefficients are nonnegative and decreasing, V=a_1, so M=4b exactly.
The constant-profile case uses a_1=V=0 and has the same conclusion.
The same argument works after a supplied or enumerated Galois
reindexing; its factor is one of 1-zeta^k in Section 2.

In particular, if every anchor has such a monotone profile, (5) gives
the complete projected cap B product_i(4q(a_i)). With the acquired HS
frame q(a_i)<=C^6 and fixed t, this is at most B(4C^6)^t. The hypotheses
are checked from the acquired profiles; they are not consequences of
shortness or positivity alone.

The [prior positive-profile note](POSITIVE_PROFILE_SUPPORT_LOWER_BOUND.md)
already gives monotone/difference-sparse profile compression, complete
banks and signed Prony recovery, crediting earlier difference methods.
Here the same coefficient difference is used for a DIFFERENT operation:
an integral positive multiplier of an actual projected metric. No new
profile-acquisition theorem is claimed.

## 5. The prior dense family: raw blowup and two explicit repairs

Use the Belov--Konyagin family already recorded in that prior. For m>=3
there is a nonnegative cosine polynomial

    T_m(theta)=a_0+sum_(j=1)^m a_j cos(j theta),
    a_1>=...>=a_m>=1,  a_j integral,
    a_0=O(log^3 m).

Round a_0 upwards if needed. Take dyadic n>4m, put b=2+2a_0 and
h=2+2T_m(pi/n), interpreted as an element of K. Then h>=2 at every
embedding, av h=b, and Parseval without aliasing gives

    av_K(h^2)=b^2+2 sum_j a_j^2>=2m.                       (8)

The free original binary lattice R^2 with Hermitian Gram
[[h,1],[1,h]] is positive and integral. Both e_1,e_2 have ordinary
energy b, and F=e_1 e_1^T is an integral pure-square tensor of HS norm b.
For anchor e_1, d=h; the actual projected module is R Pe_2 with metric
(h^2-1)/h. The raw determinant correction therefore gives Pe_2 energy
av(h^2)-1, superpolynomial in b.

Among INTEGRAL scalar multipliers c in R, the exact clearing ideal is
(h), because (h,h^2-1)=R. Nevertheless p=1-zeta and (7) give the integral
clearing multiplier c=h|1-zeta|^2 with house at most 4b. Equation (2)
then carries the ENTIRE original cap-b ball into corrected cap 4b^2.
This is not merely a bound on the one word e_2.

This particular free unary image also admits a simpler inverse-metric
normalization outside the integral-scalar restriction: multiply by
h/(h^2-1). Its metric becomes the coefficient metric on R Pe_2. Since
the original binary Gram is at least the identity at every embedding,
every original cap-b word has its second coefficient of coefficient
energy at most b. This normalization thus also retains cap b. The family
only refutes a polynomial RAW determinant/moment estimate; it does not
refute inverse-metric normalization or sparse integral corrections.

Primary credit: Belov--Konyagin, Izvestiya: Mathematics 60:6 (1996),
1123--1182, definitions pp1125--1126 and Theorem 0.5(2), p1129. Corollary
0.2, p1128 gives an explicit weaker log^5 construction. The primary
statements were read; no construction is executed or new efficient
construction claimed. See the [official primary page](https://www.mathnet.ru/eng/im95)
and its [English PDF](https://www.mathnet.ru/php/getFT.phtml?jrnid=im&option_lang=eng&paperid=95&what=fullteng).

## 6. Shortestness by itself does not reduce the profile class

For ANY totally positive integral h of mean b, let alpha=h+b. On the
free unary lattice R with metric alpha, signed monomials have energy
2b. Every other nonzero element u has coefficient energy q0(u)>=2, and
alpha>b at every embedding. Therefore

    q_alpha(u)>b q0(u)>=2b.

The exact minima are consequently the signed monomials, all with the
same Hermitian profile alpha. Adding the constant b changes no nonconstant
Fourier support and increases the mean only by a factor two. Applying
this to (8) gives actual minimum profiles with superpolynomial house
and second moment in their mean: house(alpha)>=av(alpha^2)/av(alpha).
This is a statement about the minimum
profile itself, not about all positive multiples of it.
The constructed input is free and integral; it is not asserted selfdual
or equipped with the canonical coefficient metric. Additional such
restrictions remain separate. The transfer concerns shortestness on
arbitrary integral inputs.

For every p, pointwise h|p|^2<=alpha|p|^2. Thus a uniform theorem that
every minimum profile admits a sparse multiplier of polynomial house
would imply the corresponding theorem for every positive profile, at
twice the mean. Minimum-profile hypotheses alone do not make that
existence problem narrower. In the monotone example the one-factor
repair still works. The next section rules out a uniform polynomial
bound for a particular root-difference-product bank, without ruling out
general sparse polynomial corrections.

## 7. A scoped failure of the short root-difference-product bank

Fix any depth constant kappa>0. For sufficiently large dyadic n, put
s=floor(kappa log log n) and m=n/8. Use Section 5's primary family to choose

    h_0=2+2a_0+sum_(j=1)^m a_j(zeta^j+zeta^(-j)),
    b_0=av_K h_0=O(log^3 n),  h_0>=2.

At the identity embedding, cos(j pi/n)>=cos(pi/8)>1/2 for j<=m.
Since every a_j>=1, this gives h_0>=m=n/8 at that embedding.

Let p be any product of j<=s factors 1-zeta^k, allowing all
1<=k<2n and repetitions. It is a nonzero algebraic integer, and
house(p)<=2^s. Its integer norm implies av_K log|p|>=0. If a fraction
q of the n embeddings has |p|<n^(-1/4), then

    0<=av_K log|p|
      <=-q (log n)/4+(1-q)s log 2,
    q<=q_s:=s log 2/(s log 2+(log n)/4).                 (9)

The empty product has no such bad embeddings. There are at most
(2n)^(s+1) products represented by lists of length at most s. Choose t
independent uniform Galois conjugates of h_0, regarding the inverse
of each chosen automorphism as its designated peak embedding. These
designated embeddings are uniform, whether or not some conjugates
coincide. For a fixed p, the probability that all t peaks are bad is
at most q_s^t. Thus

    t=1+floor((s+1)log(2n)/log(1/q_s)),
    (2n)^(s+1) q_s^t<1                                 (10)

ensures that some choice of conjugates has a good designated peak for
EVERY product in the bank. This is an existence argument, not an
executed construction. For the stated s, t=O_kappa(log n). Their sum h
is totally positive integral, with

    b=av_K h=t b_0=O_kappa(log^4 n).

For every product in the bank, at least one embedding has both
h>=n/8 and |p|>=n^(-1/4). Consequently

    house(h |p|^2)>=sqrt(n)/8.                           (11)

All summands are positive, so another chosen conjugate cannot cancel
the designated peak. The assertion holds simultaneously for the whole
bank and therefore also for adaptive selection from it.

There is an original-minimum version which rules out a small ACTUAL
corrected cap, not only a small house certificate. Put g=h+b+2 and
consider the free integral binary lattice with Gram [[g,1],[1,g]]. Its
mean diagonal energy is M=2b+2. At every embedding its smallest
eigenvalue is g-1=h+b+1>b+1=M/2. Every vector of total coefficient
energy at least two therefore has ordinary energy greater than M.
The exact minima are the signed coordinate monomials, of energy M.

Take the original minimum e_1 as anchor. The supplied tensor
F=e_1 e_1^T is its pure square, with HS norm M; no claim is made that
F is a global HS minimizer in a tensor parity class. Here d=g and the
actual quotient is R Pe_2 with metric (g^2-1)/g. For c=g p bar(p), the
projection of the other original minimum has corrected energy

    q_c(Pe_2)=av_K((g^2-1)|p|^2)>=sqrt(n)/128.          (12)

Indeed at the good embedding g>=n/8, and for n>=16 we have
g^2-1>=n^2/128. Its one contribution to the normalized average proves
(12). Since M=O_kappa(log^4 n), no polynomial in M bounds these corrected
energies uniformly over this family and this short-product bank.

The certificate (3) has a further precise limitation. A product of any
length j satisfies 2^j||gp||_1>=2^j, because gp is a nonzero integral
element. Fix constants A>0 and k>=0. The putative certificate bound
2^j||gp||_1<=A M^k forces

    j<=log_2(A M^k)<=(4k/log 2)log log n+O_kappa,A,k(1).

Choose kappa>4k/log 2 and then n sufficiently large. Every potentially
passing length is then at most s and already excluded by (11) and g>=h, while
longer lengths fail by 2^j alone. Thus this particular certificate has
no uniform polynomial-in-mean guarantee even if arbitrary product
lengths are nominally allowed. This does NOT exclude small true house
for longer products with a sharper certificate.

The scope remains narrow. The rational multiplier g/(g^2-1) normalizes
this free unary quotient to the coefficient metric and carries every
original cap-M word into coefficient cap M, exactly as in Section 5.
The full original frame e_1,e_2 is also already available. Thus (12)
does not give a lower bound for joint corrections, input-derived frame
choices, general polynomial families or general short-word acquisition.
It concerns the specified one-anchor image and the fixed universal
family of short root-difference products. The next positive obligation
is to exploit additional input structure or actual metric denominators,
rather than assume a uniform guarantee from this bank. The global goal
remains open.
