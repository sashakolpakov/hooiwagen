# Input-derived Hermitian norm kernels in every ring rank

This extends the acquired [rank-one norm kernel](GLOBAL_NORM_TENSOR_KERNEL.md)
to arbitrary marked ring rank. It is an exact polynomial construction and a
priced contraction operation. It does not assert that the resulting integer
polynomials certify every shortest-vector threshold.

## The integer polynomial, including its sign

Let n>=2 be dyadic, m=n/2, d=rn, and let integral G,J satisfy G>0,
J^T G J=G and J^n=-I. Put K=Q(zeta), zeta^n=-1, F=K^+, and

    h(x,y)=sum_(k=0)^(n-1) <x,J^k y> zeta^k.

This convention is K-linear in its first argument and conjugate-linear
in its second. It has h(y,x)=conjugate(h(x,y)) and av_F h(x,x)=q(x).
For an integral shift u define

    P_u(x,t)=Norm_(F/Q) h(x+t u,x+t u).                  (1)

It is an integral degree-n polynomial. For rational x+t u nonzero its
value is strictly positive. For arbitrary real x it can vanish on a
proper embedding subspace; strict positivity on all nonzero real x is
neither asserted nor needed. In particular P_u(x,1) is a positive
integer whenever x,u are integral and x+u is nonzero. Unlike the unary
orbit determinant, it need not be odd on every primitive coset.

Let X(v)=[v,Jv,...,J^(n-1)v] and let J0 be the standard negacyclic
matrix, so J X(v)=X(v)J0. Then

    P_u(x,t)=epsilon_n Pf(X(x+t u)^T G J^m X(x+t u)),
    epsilon_n=(-1)^(m(m+1)/2).                          (2)

The skew matrix is C J0^m, with C=X^T G X. Negacyclic Fourier
diagonalization gives det C=Norm_(K/Q) h(v,v)=P_u^2. On the cone of
positive definite real symmetric C commuting with J0, its Pfaffian has
constant sign, fixed at C=I by Pf(J0^m)=epsilon_n. Continuity extends
the identity to semidefinite C. This proves (2) with its normalization.
An exact Pfaffian circuit or the degree-m field norm gives polynomial
acquisition cost; no principal ideal chart is required.

## Single-polynomial dual tensor kernel

For the augmented quadratic Q=q+lambda t^2, lambda>0 rational, let
< , >_* denote the degree-n dual symmetric-tensor pairing, normalized
so that <a_1...a_n,b_1...b_n>_* is the permanent of the linear-form
pairing matrix divided by n!. Then

    <P_u,P_v>_* = 1/n! sum_(j=0)^n j! [z^j] Norm_(F/Q)(
        n^2 r + n(h(u,v)+h(v,u)) z/lambda
                +h(u,u)h(v,v) z^2/lambda^2 ).           (3)

To check the factors, diagonalize the real metric into its m embedding
blocks. In one block, of real dimension 2r, h_sigma(x,x)=m||x||^2.
The unnormalized differential pairing of two quadratic terms is
2 tr((mI)^2)=n^2 r. The linear shift terms pair to
n(h_sigma(u,v)+h_sigma(v,u)); the constant terms pair to
h_sigma(u,u)h_sigma(v,v). Different embedding blocks do not contract.
If j total t factors are chosen, their contraction contributes
j! lambda^(-j). The final normalization is n!, giving (3).

At n=2, F=Q and d=2r, this becomes

    <q(x+t u),q(x+t v)>_*
       =d+2<u,v>/lambda+q(u)q(v)/lambda^2.

This also checks that a factor 2 must not be inserted or removed from
the n^2 r term before the final n! division.

## Explicit product closure with local dimension 2r

Let s factors be written explicitly on each side:

    A=prod_(a=1)^s P_(u_a),   B=prod_(b=1)^s P_(v_b).

Both degrees are N=sn. Obtain a K-basis e_1,...,e_r by greedy rational
linear algebra on integral vectors and their J-orbits. The full orbit
matrix is nonsingular and has polynomial written size. Set
H_ij=h(e_i,e_j), and write shifts as field-coordinate columns U_a,V_b.
Our orientation is

    h(x,y)=z^T H conjugate(w),   H=conjugate(H)^T.

Use 2r *formal independent* variables X=(z_1,...,z_r,w_1,...,w_r),
with w representing the conjugates of z after complexification. Their
local dual covariance is the symmetric matrix

             [ 0              n H^(-T) ]
    W =      [ n H^(-1)       0        ].               (4)

The transpose in the upper right follows from the stated linear-first
convention. Form the polynomial over K

    f_U(X,t)=prod_a (z+t U_a)^T H(w+t conjugate(U_a))
            =sum_(k=0)^(2s) f_(U,k)(X)t^k,

and likewise f_V. Define the exact local differential contractions

    L_k = f_(U,k)(W partial_X) f_(V,k)(X)|_(X=0),
    L(z)=sum_(k=0)^(2s) L_k z^k.                        (5)

All L_k lie in F: conjugation exchanges the z,w variables and preserves
both polynomials and their pairing. The product kernel is

    <A,B>_* = 1/(sn)! sum_(j=0)^(sn)
                    j! lambda^(-j) [z^j] Norm_(F/Q) L(z).   (6)

Indeed, within a given embedding block only equal x-degree terms can
contract. They have the same local t-degree k on the two sides, giving
L_k. Multiplying the local polynomials over the m real embeddings is
exactly their field norm. The remaining shared t contractions contribute
j!, and the ordinary degree-N differential normalization contributes
1/N!. There is no additional binomial or multinomial factor.
For s=1, (5) is the quadratic inside (3) before its lambda rescaling.

## Acquisition and exact bit cost

There are at most binomial(2r+2s,2r) local monomials of degree at most
2s in X. Build each f by multiplication, apply the linear substitution
W to one coefficient polynomial, then pair equal monomials with their
multi-index factorials. A straightforward dense implementation takes
binomial(2r+2s,2r)^O(1) field operations. Thus the local work is
(s+1)^O(r), with polynomial additional factors in n,r,s and the written
input bit length. The field norm in (6) has degree at most sn; an exact
resultant or norm determinant followed by polynomial interpolation
computes it in polynomial bit time in this output degree and height.

Rational linear algebra and inversion of H have polynomial bit cost.
During local multiplication/substitution the degrees are at most 2s;
coefficient bit lengths grow polynomially in n,r,s and the original
written heights. Factorials contribute O(sn log(sn)) bits. Exact
kernel values therefore have polynomial coefficient bit length in
these parameters. This charges s, not merely log s when exponentially
many implicit factors are supplied by repeated squaring.

For r=polylog(n) and s=poly(n), a written quasipolynomial-size portfolio
of these products has quasipolynomial kernel acquisition cost, without
materializing the ambient degree-sn symmetric tensor. Arbitrary odd
products still have a generic permanent obstruction; the present
algorithm uses the actual local Hermitian block structure.

The root, critical peer, and proof auditor independently checked the
single-kernel normalization. The separately frozen
[product controls](product-and-floor-controls/README.md) directly expanded
the ambient Pfaffian polynomials and matched (6) at two written factors:
n=2,r=2 with a nonorthogonal Hermitian metric gave 1556/81, and n=4,r=1
with nonconstant field metric gave 147163/210. The former checks the
imaginary off-diagonal covariance orientation; the latter checks the
real-field norm and global factorial. These are finite normalization
controls, not coverage tests. The separate
[single-polynomial panel](all-rank-norm-kernel/README.md) passed 42 kernels,
450 independent norm evaluations and 24 explicit small tensor contractions
in 1.926 seconds, including startup and all checks.
The missing global step remains acquisition of a successful arithmetic
certificate, retaining the shared integral vector, above the scalar
determinant floor. The kernel construction alone is not that step.
