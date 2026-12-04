# What affine repair can read from a native sign cube

An input may specify a cube containing a shortest vector although its corners need not be native. Taking the integer affine hull of the cube and then imposing native membership can lose nearly all the information in those corners. The following calculation determines exactly which lower split sites can still transfer the native check through that hull.

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\) a power of two, and \(P=\{x:x(\omega)=0\bmod p\}\), where \(\omega\) has order \(2n\) at the odd prime \(p\). Write \(Y=X^d\), \(S=\mathbb Z[Y]\), \(m=n/d\), and \(\theta=\omega^d\). At a lower site \(t^m=-1\bmod p\), let \(b[t]\) denote the vector of \(d\) slot evaluations of \(b\). The original evaluation is \(b(\omega)=\sum_{i<d}\omega^i b[\theta]_i\).

## A target before choosing the switches

For any integer switches \(v_j\) and affine base \(b\), put \(c_j=v_j(\omega)\). Let \(A_t\) have columns \(v_j[t]\). In the affine family \(b+\sum_j\mathbb Z v_j\), the precise attainable projection after imposing native membership is

\[
 b[t]+A_t\{e\in\mathbb F_p^s:c e=-b(\omega)\}.
\]

Every field tuple has an integer lift, which proves the formula for this hull. Its projection contains all genuine binary corners. If \(c\ne0\), this image loses one dimension in \(b[t]+\operatorname{im}A_t\) exactly when \(c\) belongs to the row space of \(A_t\). In that case linear algebra produces \(\lambda A_t=c\) and the proper named equation

\[
               \lambda x[t]=\lambda b[t]-b(\omega).
\]

Otherwise the projected image is the entire prior affine image. For \(c=0\) the native test either excludes the hull or accepts it in full. All \(m\) local tests cost polynomially many field operations. Stacking several \(A_t\)'s makes the same calculation on their joint image. Every transferred equation originates from the one native scalar check on the switch coefficients.

## Exact lower-ring span for sign switches

Let the supplied nonzero magnitudes be \(b_j>0\) on a nonempty set \(J\) of physical positions \(j\), with \(p\nmid b_j\). The sign cube has all \(2^{|J|}\) choices \(\pm b_j\). Set

\[
 V=\sum_{j\in J}\mathbb Z b_jX^j,\qquad
 U=SV=\bigoplus_{i\ \mathrm{occupied}} X^i g_i S,\qquad
 g_i=\gcd_{j\in J,\ j\equiv i\bmod d} b_j .
\]

The formula for \(U\) follows because \(Y\) is a unit. The positive corner \(b=\sum_j b_jX^j\) gives affine hull \(b+2V\). Intersecting it with \(P\) gives some \(x_0+M\) with \(M=2(P\cap V)\), since \(p\) is odd. A native basepoint exists by changing an integer coefficient of any one switch. Define

\[
 \gamma=\gcd\!\left(m,\left\{(j-k)/d : j,k\in J,\ j\equiv k\bmod d\right\}\right).
\]

Use \(\gamma=m\) if there are no nonzero within-slot differences. Then

\[
                 [U:S(P\cap V)]=p^\gamma .
\]

More precisely, in \(U/pU\) its image has codimension one at exactly the \(\gamma\) sites \(t=\theta r\) with \(r^\gamma=1\), and is full at every other lower site.

**Proof.** Write \(W=S(P\cap V)\). It contains \(pU\) since \(pV\subset P\cap V\). Thus the relative quotient is an elementary abelian group of exponent dividing \(p\). Compute the remaining index in \(U/pU\), using the actual generators \(X^i g_i\) as the free \(S\)-basis of \(U\). At \(t\), the column for \(j=i+d k_j\) has one nonzero entry \((b_j/g_i)t^{k_j}\) in row \(i\). The native value of that switch is \(c_j=b_j\omega^i\theta^{k_j}\). These columns span the full local coordinate space, and every tuple in \(\ker c\) lifts to integer coefficients of a member of \(P\cap V\). The image of \(W\) at \(t\) consequently has codimension one iff \(c\) belongs to the row space of this matrix. Within each occupied slot this requires

\[
           \lambda_i=g_i\omega^i(\theta/t)^{k_j}
           \quad\text{for every occupied }j\equiv i\bmod d .
\]

All the divisions here are by units at \(p\). For \(r=t/\theta\in\mu_m\) these choices exist iff \(r^\gamma=1\). CRT for \(S/pS\) permits independent scalar multiplication at the \(m\) sites, so the codimensions add for the full \(S\)-span. This proves both statements.

If \(\gamma>1\), the known support gives a smaller field directly. In each occupied slot fix \(k_i\) from its support. Its physical polynomial lies in \(Y^{k_i}\mathbb Z[Y^\gamma]\), with at most one occupied component per old slot over degree \(m/\gamma\). Adjust \(k_i\) to its residue in \([0,\gamma)\). This power-basis rewriting preserves energy. The extra linear checks above are homogeneous on the given physical support, even though the sign coset is translated. Costs of the resulting lower-dimensional problem still depend on its surviving slots.

If every slot is occupied, all \(g_i=1\), and \(\gamma=1\), the two inclusions \(W\subseteq P\subseteq R\) and the equal index \(p\) imply **\(SM=2P\)**. For every \(S\)-linear map \(T\), a written translation \(r_0\) can put \(Tx-r_0\) in \(P\) on the hull \(x_0+M\) only if \(TM\subset P\). This forces \(2T(P)\subset P\). Hence translations of this hull cannot repair any new odd-order obstruction in \((P+T(P))/P\). For maps to a degree-one simple quotient \(\mathbb F_\ell\) of odd characteristic, the additive image of the native increments equals the full original image: either both are zero, or each contains a nonzero element and hence the entire group. For a simple quotient of higher residue degree this argument is about the \(S\)-span of the image. Actual binary restrictions on the corners can still provide smaller target lists.

## Five supplied magnitudes at degree 64

Take \(p=70657,\ \omega=315,\ d=2\) and unit magnitudes at \(J=(0,5,20,46,60)\). All slots are occupied and \((46-0)/2=23\) gives \(\gamma=1\). The all-positive corner has native residue 1889. Of the 32 sign corners only \((-1,-1,-1,+1,-1)\) and its antipode are native. They attain the independently verified minimum five. In general, if a sign cube contains a minimum, two native sign assignments differing on a nonempty proper subset give a shorter nonzero native word by taking their half-difference. The example supplies the magnitudes as structural input; acquiring them from an arbitrary native lattice is a separate problem. [Independent first-shell verification](NATIVE_EXTERIOR_DONORS.md)

This direct check also computes the index from a full integer Hermite form. It uses python-flint.

~~~python
from itertools import product
from flint import fmpz_mat

n, p, w = 64, 70657, 315
sites = (0, 5, 20, 46, 60)
def ev(signs):
    return sum(c * pow(w, i, p) for i, c in zip(sites, signs)) % p

assert ev((1,) * len(sites)) == 1889
assert [s for s in product((-1, 1), repeat=5) if ev(s) == 0] == [
    (-1, -1, -1, 1, -1), (1, 1, 1, -1, 1)]
rows = []
for i in sites:
    for k in range(0, n, 2):
        v = [0] * n
        if i == 0:
            v[k] = p
        else:
            v[k] = -pow(w, i, p)
            v[(i + k) % n] += 1 if i + k < n else -1
        rows.append(v)
basis = [v for v in fmpz_mat(rows).hnf().tolist() if any(v)]
assert len(basis) == n and abs(fmpz_mat(basis).det()) == p
~~~

The rows are all \(Y\)-rotations of \(p\) and the four \(X^i-\omega^i\bmod p\) generator rows, using the integer representative of \(\omega^i\bmod p\) for the constant coefficient. Thus the determinant checks \(S(P\cap V)=P\) before the factor of two in the sign increments.

## Further results on the individual switches

A Boolean path graph lets one list unknown linear readings with few residual values at a specified conductor site. Two independent cancellations on a minimum's sign choices then give a sparse native word or restrict its possible support to classes in a smaller field. Both searches preserve the original prime congruence. [Learning the readings](BOOLEAN_CONDUCTOR_PROJECTIONS.md) · [The support restriction and its cost](BOOLEAN_SWITCH_FIELD_CUT.md)

Donor pairs supply additional candidates by exact binomial division and exclude parity classes by midpoint inequalities. For a tree of Boolean choices, integral moment lattices can also exclude assignments before listing complete words. [Degree-32 midpoint recovery](NATIVE_CUBE_MIDPOINT_PIVOT.md) · [Moment tests on Boolean choices](BOOLEAN_CRT_BAG_READOUT.md)
