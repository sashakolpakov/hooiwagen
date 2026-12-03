# Fixed-rank reflection cuts down the real conductor tower

A shortest vector of a rank-$r$ module has coordinates of polynomial absolute height in a computable field basis, for fixed $r$. This holds for every minimum even when the metric has widely separated scales. It also holds afresh after each cut down the real conductor tower. Bounded coordinate height makes a proposed reflection affordable to test. A separate coverage condition determines whether successive tests retain an original minimum.

Let $K=\mathbb Q(\zeta_{2n})$, where $n\ge2$ is a power of two, and let $L$ be a full $O_K$-lattice in $K^r$. The original squared norm is the normalized trace of a positive Hermitian form. An invariant rational Gram and the integral scalar action give such coordinates by field linear algebra and the trace pairing. Write $D=nr$ and $H$ for absolute multiplicative projective height, with the maximum norm at every place. In particular $H(x)=H([1:x])$. Fractional, projective modules are allowed throughout.

## An adapted basis bounds the height of every minimum

Write $d_j(L)$ for the $j$th successive normalized determinant. Theorem B(b) produces $D$ rationally independent vectors $u_1,\ldots,u_D$ of norms at most $\Phi_D d_j(L)$ in this order, where $\Phi_D\le16D$. Its output need only span over $\mathbb Q$. Use an integral multiple of a rational Gram for the call and undo its scale. [Released theorem and cost](PUBLISHED_BOUNDARY.md)

The canonical filtration is preserved by multiplication by $\zeta_{2n}$. The rational span of each term is therefore a $K$-space. Its dimension over $\mathbb Q$ is a multiple of $n$, so the successive normalized determinants are constant on each block of $n$ indices. Put $p_j=d_{(j-1)n+1}(L)$ for $1\le j\le r$. The defining slopes of the canonical polygon are nondecreasing and their sum is the logarithm of the covolume. Consequently $p_1\le\cdots\le p_r$ and $\prod_j p_j=\operatorname{covol}(L)^{1/n}$.

Greedily take the first $K$-independent rows of the ordered output. The $j$th selected row $b_j$ occurs by row $(j-1)n+1$, since a $(j-1)$-dimensional $K$-space has rational dimension $(j-1)n$. Thus $\|b_j\|\le\Phi_D p_j$, and every minimum $f$ satisfies $\|f\|\le\|b_1\|\le\Phi_D p_1$. Write $f=\sum_j z_j b_j$. Then
$$
                  H([1:z_1:\cdots:z_r])\le(\sqrt2\,\Phi_D)^r.       \tag{1}
$$

To see this, choose any reference field basis, let $A$ be its Hermitian Gram, and write $J=\bigwedge^r_{O_K}L$ as a fractional ideal in these coordinates. Cramer's determinants $c_0=\det(b_1,\ldots,b_r)$ and $c_j$ with column $j$ replaced by $f$ all belong to $J$, and $z_j=c_j/c_0$. The normalized coefficient metric on the dyadic power basis has identity Gram. Hence
$$
 \operatorname{covol}(L)^{1/n}=|N_{K/\mathbb Q}\det A|^{1/(2n)}(NJ)^{1/n}.
$$
This determinant formula follows by changing the metric on $O_K^r$ at the embeddings and multiplying by the relative covolume $NJ$. Clearing a rational denominator reduces the fractional case to the integral index formula. At each embedding $\sigma$, Hadamard bounds $\sqrt{\det A_\sigma}\max_i|\sigma c_i|$ by $\prod_j\max(\|b_{j,\sigma}\|_{A_\sigma},\|f_\sigma\|_{A_\sigma})$. For each $j$ the geometric mean of this maximum is at most $\sqrt{\|b_j\|^2+\|f\|^2}$. The projective height divides the product of the archimedean maxima by $N((c_0,\ldots,c_r))\ge NJ$ before taking the $n$th root. Thus its upper bound is $\prod_j\sqrt{\|b_j\|^2+\|f\|^2}/\operatorname{covol}(L)^{1/n}$, which gives (1).

## A fresh basis at a real node

Let $F$ be the maximal real field of a dyadic cyclotomic field $K_c=F(i)$, with $[F:\mathbb Q]=m$. A node has lattice $M$ of rank $k\le r$ over $O_F$ and squared norm $\operatorname{Tr}_F(x^{\mathsf T} A x)/m$, with $A$ positive symmetric at every embedding. The original form restricted to a real child has this description by taking the relative trace of the restricted coefficients and their symmetric part.

Extend $M$ to $M_c=M O_{K_c}$ and $A$ to its Hermitian form. The identity $O_{K_c}=O_F\oplus\zeta O_F$ follows from the quadratic equation for a primitive root $\zeta$ over $F$. Thus this extension and its rational Gram are computable from any integral basis of $M$. With $J_F=\bigwedge^k M$ in fixed $F$-coordinates, its covolume satisfies
$$
 \operatorname{covol}(M_c)^{1/(2m)}
       =|N_F\det A|^{1/(2m)}(N_F J_F)^{1/m}.                       \tag{2}
$$
Here the determinant ideal extends to $J_F O_{K_c}$ and its absolute norm squares.

Apply B(b) in dimension $2mk$. For every output row $w$ use both $w+\bar w$ and $iw+\overline{iw}$, omitting zeros. These lie in $M$ by integrality of the relative traces and have real norm at most $2\|w\|$. Their $K_c$-span contains $w$. The traces from the first $(j-1)2m+1$ output rows consequently span dimension at least $j$ over $F$. Greedy selection in this order gives an $F$-basis $b_j\in M$ with $\|b_j\|\le2\Phi_{2mk}p_j$, using the $2m$-index blocks of $M_c$. Every minimum of $M$ has length at most $\|b_1\|$. The same Cramer argument now takes embedding maxima over $F$, uses the content ideal in $F$, and divides by (2). It gives
$$
              H([1:z_1:\cdots:z_k])\le(2\sqrt2\,\Phi_{2mk})^k.      \tag{3}
$$
In particular the bound is independent of the previous choices of real lines.

## Coordinate phases and the physical child

At the original CM root use $Y_j=z_j$ in the adapted basis. At a real node of degree $m\ge2$ take the index-two real subfield $F_0$, put $\theta=\zeta+\zeta^{-1}$, and take the generator $\tau$ of $F/F_0$, which sends $\theta$ to $-\theta$. For that edge use the $F_0$-linear isomorphism
$$
 T(z)=\frac{z+\tau z}{2}+i\frac{z-\tau z}{2\theta}\quad(F\longrightarrow F_0(i)),
 \qquad Y_j=T(z_j).
$$
The common denominator $2\theta$ and numerator $(\theta+i)z+(\theta-i)\tau z$ give $H(Tz)\le8H(z)^2$ by the local height bounds. The identity map plays the role of $T$ at the CM root. Its child field is $K^+$. Set $Z=(100nr)^r$ and $H_*=64Z^4$. By (1) and (3), every nonzero $Y_j$ of every node minimum has $H(Y_j/\bar Y_j)\le H_*$. [Real packing and rank-one reflection](CM_REFLECTION_TARGETS.md)

Try every nonempty subset of coordinates for the support. For each guessed nonzero coordinate take one listed $h_j$ in the current auxiliary CM field satisfying $h_j\bar h_j=1$ and $H(h_j)\le H_*$. Both tests are exact because the height of a unitary element to the field degree equals the norm of its denominator ideal. Write $E$ for the next real field. The solutions of $y=h_j\bar y$ are $c_j E$, with $c_j=1+h_j$ if $h_j\ne-1$ and $c_j=i$ otherwise. With $s_j=T^{-1}(c_j)$, the actual child is
$$
        L_{\rm original}\ \cap\ \bigoplus_{j\ \rm guessed\ nonzero} b_j s_j E.   \tag{4}
$$
The displayed space is inside its parent, so intersecting the parent gives the same lattice. The sum is direct, each summand has dimension $[E:\mathbb Q]$ over $\mathbb Q$, and the saturated intersection has full rank in the sum. Compute it by exact integer linear algebra, restricting the original metric. The rank over $E$ equals the number of retained coordinates. Cross terms between coordinates are carried into that restricted metric. Equivalently one may average the parent form with its transform under coordinatewise reflection on the intersection of the parent and its reflected lattice. Fixed vectors have their original energies. Every word whose nonzero phases appear together in the lists lies in its chosen child.

## Coverage, sizes and total cost

For concreteness the lists can use the rational-span phase search. At each coordinate take an input-computable pool of field elements of polynomial height, try subsets of size at most $a$, and allow an unmatched positive ideal of norm at most $2^b$. A nonzero $Y$ is covered if some nonzero $g$ in one tested rational span satisfies that the coprime numerator ideal of the element $(g/Y)/\overline{g/Y}$ has absolute norm at most $2^b$. The bounded rational-kernel enumeration and norm-one correction then list $Y/\bar Y$. They use only the height bound on that phase and the heights of the chosen sources. One possible pool is the nonzero entries of the adapted-coordinate vectors of the prepared rows (trace rows at a real edge), after applying $T$ and filtering by a chosen polynomial height bound. The field element $1$ can always be included. The source-height filter can use the denominator ideal and the product of the squared embedding magnitudes exceeding one. These squared magnitudes belong to the real cyclotomic field and permit exact comparisons. Additional explicitly generated sources are charged. A different phase construction with proved coverage and cost may be used instead. [Rational-span enumeration and unmatched-ideal cost](CM_REFLECTION_TARGETS.md) · [Product-phase option](PRODUCT_PHASE_DESCENT.md)

The sufficient hypothesis is that **one original minimum** has this coverage in every nonzero coordinate at the root and at each successive node retaining it through $E=\mathbb Q$. The bases and pools are the ones actually constructed. For a promise independent of the randomness of B(b), require coverage for every valid choice of its output on the retained path, or account explicitly for the probability of a covered choice. Bounded height alone gives neither these source spaces nor the coverage hypothesis.

There is a uniform size bound even for unsuccessful choices. Work in the original integer basis. Suppose the current node contains a rationally independent spanning family of integral physical vectors of lengths at most $R$, initially the input basis. Every complex anchor has norm at most $\Phi_D R$ by the successive-minimum bound in B(b). At a real node the original spanning family and its multiples by $i$ span the complex extension and have the same lengths. The real anchor bound is therefore at most $2\Phi_{2mk}R$. For a retained phase, $H(c_j)\le2H_*$, and $H(s_j)\le 8H(c_j)^2$ follows from $T^{-1}(c)=(c+\bar c)/2+\theta(c-\bar c)/(2i)$, or from the identity map at the root. In a field of degree at most $n$, multiplication by an integer $d_j\le H(s_j)^n$ clears its denominator ideal (take the absolute norm of that ideal), and every $|\sigma s_j|\le H(s_j)^n$. The physical vectors $d_j s_j b_j$ multiplied by algebraic integers forming a rational basis of $E$ span (4) over $\mathbb Q$. Use $1$ and the real power sums $\zeta_E^l+\zeta_E^{-l}$, $1\le l<[E:\mathbb Q]$, for a root $\zeta_E$ generating the dyadic field $E(i)$ with its standard conductor. These elements are integral, bounded by two at every embedding and independent by the monic Chebyshev recurrence. Every displayed vector belongs to the original lattice. Thus a valid bound on the next spanning lengths is
$$
              R'\le 64nr\,[8(2H_*)^2]^{2n}R .
$$
Each step adds $O(n\log H_*+\log(nr))$ to $\log R$. There are at most $\log_2 n$ steps. The inverse original Gram bounds the original integer coordinates by $R\sqrt{(G^{-1})_{ii}}$ at coordinate $i$. Hadamard bounds all minors needed for canonical subspace coordinates. Refresh each retained lattice by saturating that subspace in the original basis and compute the current field action and Gram in that basis. The physical bit bound is polynomial in the original input on every branch. Field bases for computation may likewise be selected from these spanning vectors, with coordinate changes bounded by the same minor estimates.

If one coordinate has at most $M$ candidates and costs at most $U$ to list, per-node branching is at most $(1+M)^r$ and the depth is at most $\log_2 n$. The calls for fixed-rank B(b), the $r$ phase lists and the exact subspace intersections are charged at every node. At $E=\mathbb Q$ the physical lattice has integer rank at most $r$. Exact SVP there is polynomial in the bit length for fixed $r$. For example, use LLL and enumerate to the first reduced vector's length. Every Gram–Schmidt length is at least $2^{-(r-1)/2}$ times that length, giving $2^{O(r^2)}$ nodes. Retain an input basis vector as an incumbent and return the best verified vector seen. If coverage holds, it is globally shortest. Amplify the bounded-error subroutines against the a priori total call count. For fixed $r$, polynomial-size polynomial-height pools, and $a,b=\operatorname{polylog}(2+S)$ for original input length $S$, both $U,M$ and the total cost are quasipolynomial. Uniform selection of the phases for arbitrary inputs remains open already at rank one.
