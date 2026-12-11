# Unrestricted search inside two prescribed half-field phases

For every fixed module rank r, exact shortest-word search for all dyadic marked lattices reduces deterministically in polynomial time to the same problem with the following additional data. The output field has four times the input degree. Every shortest word satisfies one of two explicit half-field semilinear equations. Both signs occur. There is a single known noncentral Hermitian circle whose intersection with its reciprocal gives exactly the two phases. The two orthogonal phase projectors fail to preserve the output integral lattice. The transformation preserves the full first shell up to four explicit copies and preserves the original squared minimum.

This strengthens the four-packet ramified cost comparison in the [positive half-field form construction](HERMITIAN_CIRCLES_FROM_POSITIVE_HALF_FIELD_PACKET_FORMS.md). It applies to an arbitrary input metric and projective module. The circle and its phases depend only on the degree.

## The metric and the four packets

Let M have scalar mark ω of order 2d with minimal polynomial Xᵈ+1, d ≥ 2 dyadic. Its original positive rational form is q; multiplication by ω preserves q. Introduce ζ with ζ⁴=ω, giving a dyadic field K of degree 4d. Scalar extension N consists of four copies of M in coordinates 1,ζ,ζ²,ζ³. Give its rational span the packet norm Q(Σ ζ^j y_j)=Σ q(y_j). Multiplication by ζ shifts the packets cyclically and acts by ω at the wrap, so it is an isometry. The extended module is projective of rank r since scalar extension preserves a direct summand of a free module. These same coordinates work without finding any free basis over the integers of the field.

Output N with the metric Q'(x)=Q(x/(1−ζ)) and the mark ζ. Multiplication by (1−ζ)⁻¹ is a rational map computed from the signed block shift. It commutes with the mark. Its entries and the output Gram have polynomial bit height by matrix inversion or the identity (1−ζ)⁻¹=(1+ζ+ζ²+ζ³)/(1−ω). All membership and output computations use the four original integer bases. A requested integral Gram can instead be obtained by clearing the output denominator and accounting for this known overall scale.

Consider Λ=(1−ζ)⁻¹N in the packet norm. For y=Σ ζ^j y_j in Λ, the coordinates of (1−ζ)y show that y₁−y₀, y₂−y₁, y₃−y₂, and y₀−ω y₃ belong to M. Thus all four y_j agree modulo M and (1−ω)y_j belongs to M for each j. If y is outside N then every y_j is outside M, and all four (1−ω)y_j are nonzero. In the physical metric of M the operator norm of 1−ω is strictly below 2. Indeed ω is orthogonal with finite spectrum, and −1 is absent from Xᵈ+1. Writing μ for the original minimum gives

    Q(y) ≥ 4μ / ||1−ω||² > μ      for y in Λ outside N.

Within N, equality Q(y)=μ holds exactly for one nonzero packet occupied by an original first word. Therefore the complete output first shell consists of

    x=(1−ζ)ζ^j w,       j=0,1,2,3,       q(w)=μ,  w∈M.

The four representations are disjoint. Dividing an output first by 1−ζ and reading its nonzero packet returns an original first. This maps nonzero vectors to nonzero vectors and requires no oracle beyond the one promised search call.

## The occupied circle and the integral projectors

Let τ act by ζ ↦ −ζ and fix all input vectors. This rational semilinear map is explicit in packet coordinates. Put a=(1−ζ)/(1+ζ). Every output first satisfies x=(−1)^j a τx. This is a vector identity for rank r, including any zero coordinates in a chosen field basis. In rank one it says that the phase z=x/τx is ±a. For all r the promise can be supplied directly as the two vector equations. The semilinear involution S=aτ is an isometry for Q', since division by 1−ζ intertwines S with the packet sign operator τ for Q.

For the scalar form of the promise choose λ=ζ+ζ⁻¹, so τλ=−λ. The equation

    z bar(z) + i λ bar(a) z − i λ a bar(z) − a bar(a) = 0

is a circle with nonzero center and positive radius at every complex place. Using τz=1/z and τa=1/a gives a second equation in which λ is replaced by τλ. Subtraction forces z/a to be real, and substituting gives z=±a. In higher rank every nonzero coordinate ratio has this property with the same sign, which the two vector equations specify. The promise even identifies individual known lifted subspaces, regardless of the arithmetic difficulty of finding a shortest word in them.

Since |Norm(1−ω)|=2, multiplication by 1−ω has index 2^r on M. Choose v∈M outside its image. In Λ the element y=v/(1−ζ) has all four packet coefficients equal to h=v/(1−ω), which lies outside M. Its projection onto the two even packets has residues (h,0,h,0) modulo M and therefore does not belong to Λ. The same holds for the odd projection. Transport back by 1−ζ to see that (1±S)/2 both fail to preserve N. Each integral phase section is exactly two orthogonal copies of M in the packet metric: projecting to a single parity leaves two zero coordinates, and the common-residue condition forces the other two coordinates into M. Their direct sum is (1−ζ)N in the output coordinates and has index 2^r. Indeed [Λ:N]=2^r, since multiplication by 1−ζ has absolute determinant 2^r on the scalar extension. In unscaled metrics the ratio of minimum to squared determinant scale changes by the factor 2^(1/(2d)). Thus the reduction also preserves linearly large normalized minimum up to the fixed expansion in ordinary dimension.

Ignoring the extra promise gives the converse complexity implication. Consequently a strict quasipolynomial algorithm for exact search on this restricted family, given even its lifting subspaces and metric formulas, would give a strict quasipolynomial algorithm on every original fixed-rank input. The degree change d ↦ 4d and the polynomial bit transformation preserve the required complexity class. This is a reduction between search problems. It establishes no super-quasipolynomial lower bound. A phase for the different automorphism ζ ↦ ζ⁵ can give a Gaussian section of ordinary rank at most two when an entire projective pair is recovered. [One-embedding scalar readout](ONE_REAL_PROJECTIVE_READING_AT_ONE_EMBEDDING.md)
