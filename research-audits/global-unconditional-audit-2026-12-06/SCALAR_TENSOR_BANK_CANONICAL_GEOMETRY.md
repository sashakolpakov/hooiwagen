# Canonical geometry of the four-column tensor correction

This analytic check concerns the fixed bank in
[tensor resaturation](TENSOR_CORRECTION_OF_SCALAR_SLOPE_MODULES.md)
on the FREE canonical binary module. A common-variable power succeeds
at relative degree eight. A Fourier bound limits its new fractional
coset at larger conductor. No experiment was run, and neither result
concerns arbitrary tensor dictionaries or unary ideals.

## Exact scalar reduction of the sharp norm

Let e=4r and q=(1/e)*sum_sigma(|x_sigma|^2+|y_sigma|^2). Put
a=mean|x_sigma|^2, b=mean|y_sigma|^2, and let A_j be the coefficients
of product_sigma(x_sigma+T*y_sigma). Cauchy-Schwarz on this subset
expansion and Maclaurin's elementary-symmetric inequality give

    |A_j|<=binomial(e,j)*a^((e-j)/2)*b^(j/2).          (1)

Equality holds simultaneously for aligned identical embedding inputs
x_sigma=sqrt(a), y_sigma=sqrt(b). Triangle inequality for F=sum U_i
is then also sharp. Thus max |F/rho|^2 on q<=1 is one half the
square of the maximum, over a,b>=0 with a+b=1, of

    Phi_e=binomial(e,r)/4*(ab)^(3r/2)*(a^r+b^r)
          +binomial(e,2r)/2*(ab)^r*(a^(2r)+b^(2r)).    (2)

This bounds the full continuous ball, not only integral words.

## Relative degree eight: a proved powered pass

For e=8, p=ab lies in [0,1/4], and (2) is

    Phi_8=7*p^2*(5-19*p+8*p^2)
         <=7*p^2*(5-17*p)
         <=59500/132651 <1/2.                         (3)

The last cubic has maximum at p=10/51. Hence the corrected
integer-valued P=F/rho has sharp squared capacity less than 1/8.
Its raw product-space Fock norm before division is

    binomial(e,r)/(8*2^(3r))
           +binomial(e,2r)/(2*2^(2r)).                (4)

The four total bidegrees are distinct, and every selected xy block
has squared monomial norm 1/2, proving (4). At e=8 the corrected
first-power score is 287/256>1. Nevertheless the product-sphere
identity, with local degree 2d in complex dimension two, gives

    ||P^d||^2_Fock <=(2d+1)^8*(1/8)^d.                (5)

At d=13 this is 27^8/8^13<1, since 3^8=6561<8192=2^13. Thus
local degree 26, global degree 208, proves P=0 through cap one.
This is a symbolic inequality, not an evaluated kernel. A finite-line
readout of this post-norm equation on other inputs remains separate.

## Larger conductor: a quantified limit for this fixed bank

Its full free-source integer-valued coefficient lattice is

    Lambda=Z[i]^4+(1/rho)*Z[i]*(1,1,1,1).             (6)

Every nonzero coordinate of c in Lambda has squared modulus at least
1/2. On identical embeddings with x=sqrt(a) and
y=exp(i*theta)*sqrt(b), the four terms have distinct phase frequencies
3r,5r,2r,6r. Fourier orthogonality implies

    max_theta |sum c_i U_i|^2 >= |c_3|^2*U_3(a,b)^2.

If c_3!=0, take a=3/4,b=1/4. Since
U_3=binomial(e,e/2)*3^(3e/4)/2^(2e+1), the sharp squared capacity
is at least

    (27/16)^(e/2)/(16*e).                            (7)

Here binomial(e,e/2)>=2^e/sqrt(2e). An elementary proof is induction
on m in binomial(2m,m)/4^m>=1/(2*sqrt(m)), using
(2m+1)/(2m+2)>=sqrt(m/(m+1)). For every dyadic e>=32, (7) exceeds
one: at e=32, (27/16)^4>8 gives a lower bound greater than eight,
and the bound increases under doubling. Swapping a,b treats c_4!=0.

Every passing linear mixture from this fixed bank at these conductors
and canonical cap one must therefore have c_3=c_4=0. Equation (6)
then forces c_1,c_2 to be Gaussian integral: the new fractional coset
cannot pass. This includes all later ray normalization, since a divided
integer-valued mixture remains in Lambda. Pure powers cannot repair a
sharp capacity at least one; their exact ray value ideals raise
multiplicatively.

The conclusion preserves larger mixed banks, later joint tensor
corrections, affine/nonholomorphic conditions and restricted domains.
Other already known products give canonical axis covers. No general
tensor or SVP obstruction follows from (7).

## A fixed four-embedding block escapes this particular limit

The [small-block arithmetic theorem](SMALL_BLOCK_SCALAR_TENSOR_VALUE_MODULES.md)
permits a different bank: restrict the canonical free binary E-module
to a subfield F with [E:F]=4. At each F-embedding the source has complex
dimension eight and metric

    h_F=(1/4)*sum_(four E-embeddings)(|x_sigma|^2+|y_sigma|^2).

This has the correct global normalization q=av_F(h_F). Let F_block
be the UNDIVIDED four-term correction for that degree-four block. With
p=ab in [0,1/4], formula (2) becomes

    Phi_4=p^(3/2)+3*p-6*p^2 <=1/2.

Indeed its derivative is (3/2)*sqrt(p)+3-12*p>=0. Consequently
max_(h_F<=1)|F_block|^2=1/4. The homogeneous sphere identity in
complex dimension eight bounds its degree-8s Fock norm by

    ||F_block^s||^2_Fock <=binomial(8*s+7,7)*4^(-s).

For s=32, this is strictly less than

    288^7/4^32=3^14/2^29<1.

Writing m=[F:Q(i)], the exact outer-norm score at cap one is therefore
less than (3^14/2^29)^m even before dividing by the exact value ideal
(pi_F)^32. That division strengthens the bound. This supplies a
uniform symbolic pass for this free canonical family with a fixed
four-embedding block, although (7) prevents the stated mixtures in the
single growing block. It does not supply a finite-child readout of the
resulting hypersurface by itself; the additional canonical isometries
give such a readout below. Canonical axis covers are already known;
neither arbitrary ideal geometry nor uniform SVP coverage follows.
No power kernel or candidate score was numerically evaluated here.

## A finite isometry orbit supplies the canonical child cover

Write x=sum_(j<4) zeta^j*x_j and y=sum_(j<4) zeta^j*y_j.
Orthogonality of the four relative embeddings gives

    h_F=sum_(j<4)(|x_j|^2+|y_j|^2).

The source is O_F^8 in these coordinates. Hence every coordinate
permutation and every independent coordinate multiplication by a root
of unity in F is an integral F-linear isometry. Suppose F contains
mu_8, and write the eight coordinates as z_1,...,z_8. These are
verified symmetries of this canonical free source, not inferred
symmetries of a general input.

When only the first x/y coordinates are nonzero, the passed relation is

    F_block=x^5*y^3+x^3*y^5+3*x^6*y^2+3*x^2*y^6.

For every unordered coordinate pair a,b, permute it into these two
positions. Let eta be a primitive eighth root in F and let F_ab be
the permuted polynomial. Extract the two-variable phase coefficient

    (1/64)*sum_(u,v=0)^7 eta^(-6u-2v)
        F_ab(...,eta^u*z_a,...,eta^v*z_b,...)
       =3*z_a^6*z_b^2.                              (8)

Indeed degree-eight homogeneity and the two phase characters force
the exponents to be exactly six and two, leaving degree zero on all
other variables. Each of the 64 polynomials in (8) vanishes on every
through-cap word: its input transform is an actual lattice isometry,
so the already certified relation applies. Division by 64 here is an
exact zero-relation consequence, not a new integer-valued normalization.

Thus all 28 pair monomials vanish, forcing at most one nonzero
coordinate. This yields eight explicitly saturated F-lines. At most
64*28=1792 constant-size transforms suffice, and the original certificate
is transported rather than reacquired. The axes are themselves paired
by available coordinate isometries if further pruning is desired.
For the fixed exceptional base F=Q(i), cap one already forces at most
one nonzero Gaussian coordinate by the displayed sum of squared norms.

This closes the finite-child readout for the stated canonical appendix.
The precise next question is whether an arbitrary unary input can
acquire a small collection of separately certified transformed relations
whose common zero set has a comparable proper-child cover when these
coordinate isometries are absent. Exact tensor resaturation of the
[intrinsic quartic pencil](INTRINSIC_QUARTIC_PENCIL_VALUE_MODULES.md)
is one concrete acquisition step; it does not yet prove that such a
collection passes its geometric tests.

The peer derived these exact inequalities, and the parent completed a
full-text review of the sharp reduction, powered pass and scoped Fourier
bound. The final fixed-block comparison was separately checked by the
parent and peer. The proof auditor completed an independent full-text
review, including the fixed-block metric and sphere factor, and separately
checked the finite isometry-orbit readout (8). No numerical or frozen
artifact was run or changed.
