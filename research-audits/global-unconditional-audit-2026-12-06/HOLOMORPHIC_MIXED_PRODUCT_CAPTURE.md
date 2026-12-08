# Mixed holomorphic products can acquire a union certificate

This is a concrete sufficient certificate derived from the
[relative-norm product kernel](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md#written-products-and-same-variable-tensor-powers).
It illustrates a strict benefit from same-variable tensor symmetrization.
It neither promises a successful bank on every metric nor modifies any
frozen acquisition experiment.

Let E contain Q(i), let [E:Q(i)]=m, and let h be a positive Hermitian form
on E^R in the linear-first convention. Write q=av(h), H for its matrix,
and F=E^+. Choose nonzero E-linear forms ell_1,...,ell_k. Let D>0 make
D*ell_j(x) integral in O_E for every integral lattice word x. Such a D
is acquired by rational chart arithmetic. Put

    eta_ij = ell_i H^(-T) conjugate(ell_j)^T,
    P(x) = Norm_(E/Q(i))( product_(j=1)^k D*ell_j(x) ).

P is Gaussian-integer-valued. The exact local holomorphic symmetric-tensor
contraction of the product of k linear forms is perm(eta)/k!. Consequently
the product-reference bound gives

    |P(x)|^2 <= kappa q(x)^(km),
    kappa = D^(2km) Norm_(F/Q)(perm(eta)/k!).           (1)

The permanent is real and positive at every embedding: it is k! times the
squared norm of a nonzero product polynomial in a positive Hermitian
space. Ryser's identity computes it in 2^k times a polynomial in k field
operations, with exact cancellations and controlled bit heights. A field
norm and the explicit chart denominator complete the acquisition price.
Fixed or polylogarithmic k gives the corresponding polynomial or
quasipolynomial structural cost. Numerical k and the written forms are
charged; this is not a generic permanent oracle.

If B>0 and the exact rational inequality

    kappa B^(km) < 1                                 (2)

holds, integrality forces P(x)=0 for every through-B word. A field norm
vanishes only at zero, and a product in a field vanishes only if one factor
does. Thus the certificate directly acquires the cover

    {x:q(x)<=B} subset union_(j=1)^k ker(ell_j).

Every kernel is a known proper E-subspace. Integer intersection, original
metric transport, and the existing child-height refresh give actual child
inputs. This is a union conclusion; it does NOT prove every ell_j vanishes
individually.

## Explicit two-factor gain

For k=2, formula (1) becomes

    kappa = D^(4m)
      Norm_(F/Q)((eta_11 eta_22 + |eta_12|^2)/2).       (3)

Multiplying the two separate linear-norm bounds would instead give
D^(4m) Norm_F(eta_11 eta_22). Their exact ratio is

    product_sigma (1+rho_sigma^2)/2,
    rho_sigma^2=|eta_12,sigma|^2/(eta_11,sigma eta_22,sigma).

Each rho_sigma lies in [0,1]. Independent forms give strict inequality at
each embedding; orthogonal forms give the factor 2^-m.

On the free metric module O_E^2 with H=I and D=1, the endpoint relative
norms A_0=Norm(z1) and A_m=(-1)^m Norm(z2) each have squared dual norm one.
Neither passes the strict test at B=1. Their mixed product has norm 2^-m,
so it proves the exact two-axis cover z1=0 or z2=0 at that cap. This
recovers useful zero-set information by multiplying two individually
unaccepted polynomial columns and reacquiring their same-variable norm.
The elementary free lattice is not a difficult SVP instance; the example
establishes the certificate mechanism and its normalization.

More generally k orthogonal coordinate forms in the free metric have
kappa=(k!)^-m. The resulting cover is certified when B<(k!)^(1/k).
This is weaker than the elementary coordinate-energy bound B<k, but it
is obtained uniformly by the exact compact tensor contraction.

## Pure powers and the integer lattice must be distinguished

For a single family C_a=Norm(ell_a), its pure powers satisfy exactly

    Gamma_s(a,b)=Gamma_1(a,b)^s.

This follows because the local degree-s pairing of ell_a^s and ell_b^s
is eta_ab^s. There is no missing factorial gain in this specific entrywise
identity. It does not identify arbitrary mixed-product norms with products
of old norms, nor does it fix the integer lattice of coefficient columns.

For free O_E^2, the NATURAL unscaled coefficients of C_a^s have diagonal
Gram entries binomial(ms,j), so their Gaussian-integer span has no strict
relation at cap one. This is only a statement about that raw lattice.
Proved coefficient-content divisions enlarge it: already at E=Q(zeta8),
the middle coefficient of Norm(z1-Z z2) is coefficientwise divisible by
two. Dividing it by two yields an integral-valued column with norm 1/2.
The relative-norm note separately prices universal divided coefficients.

Conditioning on previously certified zeros can also reduce quotient
norms while preserving candidate integrality. Neither such divisions nor
zero-lock conditioning is ruled out by the Hadamard-power kernel identity.
Uniform successful capture, including below-minimum exclusions, remains
a separate obligation.

## Stronger pointwise corrections than the inherited holomorphic norm

The parent identified a further strict improvement. Formula (3) is the
inherited holomorphic Hilbert-space norm, not the optimal pointwise bound.
For orthogonal forms, local weighted AM--GM gives

    h^2 - 4*a*b*|z1*z2|^2 = (a*|z1|^2-b*|z2|^2)^2

when h=a|z1|^2+b|z2|^2. Tensoring these local inequalities and applying
AM--GM across the embeddings yields the stronger rational constant

    kappa_point = D^(4m)/(4^m Norm_F(a*b)).             (4)

Thus the free endpoint-product constant improves from 2^-m to 4^-m.
Hermitian LDL over E can produce diagonal local forms on any rank-two
metric; their actual integer-clearing denominators must then be charged.
For h=a|ell1|^2+(det H/a)|ell2|^2, the denominator-cleared version of (4)
uses Norm_F(det H). It does not silently preserve the old integer bank.

For arbitrary two forms set A=eta_11 eta_22 and b=|eta_12|^2. At each
embedding the optimal squared product constant is

    c_sigma=(sqrt(A_sigma)+sqrt(b_sigma))^2/4.         (5)

To see this, normalize both covectors to length one and phase-align their
inner product rho. Their sum-of-squares operator has largest eigenvalue
1+rho. Weighted AM--GM bounds the product by half that sum. An equal-angle
unit vector attains the bound. This proves (5), including the orthogonal
and collinear endpoints.

One must not assume that the product of the independently positive square
root branches in (5) is a rational field norm of polynomial degree. A
priced rational upper certificate avoids that issue. If eta_12 is zero,
use c=A/4 exactly. Otherwise A*b is totally positive. Given rational
epsilon>0, acquire t in F satisfying at EVERY embedding

    sqrt(sigma(A*b)) <= sigma(t)
                       <= (1+epsilon)*sqrt(sigma(A*b)).

This has polynomial bit cost in the field/input sizes and log(1/epsilon).
Indeed, isolate the cyclotomic embeddings to sufficient rational precision,
approximate the displayed positive target values, invert their embedding
matrix, round its coefficients rationally, and add a positive rational
constant bias. The real cyclotomic cosine basis has bounded conjugates;
root separation and the nonzero norm give a lower bound
min_sigma sqrt(sigma(A*b)) >= 2^(-poly(input size)). Hence the needed
absolute accuracy and coefficient sizes have polynomial bit length.
In fact, the basis 1,e_j=zeta^j+zeta^-j for 1<=j<m has trace Gram
diag(m,2m,...,2m). The inverse embedding transform of target values
r_sigma is a_0=sum r_sigma/m and a_j=sum sigma(e_j)r_sigma/(2m).
Approximating each coefficient within delta/(4m), then adding delta to
the constant coefficient, puts every embedding between r_sigma+delta/2
and r_sigma+3delta/2. A certified rational delta no greater than
2*epsilon*min(r_sigma)/3 gives the claimed enclosure. Thus no unpriced
ill-conditioned interpolation step is needed.
The resulting certificate is checked exactly by positivity of t and
nonnegativity of t^2-A*b and (1+epsilon)^2*A*b-t^2 at all embeddings.
No numerical sign is accepted without those exact checks.

Now C=(A+b+2t)/4 lies in F, dominates (5), and gives the exact rational
bound kappa=D^(4m) Norm_F(C). It is within (1+epsilon/2)^m of the optimal
product constant, since 2sqrt(A*b)/(A+b+2sqrt(A*b))<=1/2. Choosing epsilon
of order 1/m gives a constant relative loss with polynomial acquisition
cost. This is a supplied exact upper certificate, not a claim to compute
the exact branch product in (5).

There is also an explicit local SOS-compatible version. Acquire positive
nu,lambda in F for which

    lambda*h - nu*|ell1|^2 - nu^-1*|ell2|^2 >= 0

at every embedding, verified by exact Hermitian LDL. With
s=nu|ell1|^2+nu^-1|ell2|^2, the identity

    lambda^2*h^2-4|ell1*ell2|^2
      =(lambda*h-s)(lambda*h+s)
        +(nu|ell1|^2-nu^-1|ell2|^2)^2

is a compact nonnegative proof. Positive rational field-square descent and
the existing sum/product/congruence proof operations apply. Embeddingwise
rational approximation can choose nu close to sqrt(eta_22/eta_11) and
lambda just above the largest eigenvalue of the weighted two-covector
operator, approaching (5) to any prescribed relative accuracy with
polynomial bit cost. The exact LDL test is the acceptance certificate.

These stronger corrections improve a concrete cover test. They do not
prove that some affordable input-derived coordinate or covector bank
passes it on every lattice.
