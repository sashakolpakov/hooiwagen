# Which ideal classes admit a short integral scalar image?

Let \(n\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb Q(\zeta_{2n})\), and \(q\) the squared length in the power basis. For every fixed \(0<\epsilon<1/2\), a proportion tending to one of the ideal classes of \(R\) has the following property. For **every** representative \(I\), every nonzero \(R\)-linear map \(I\to R\), and every nonzero \(f\in I\), its image \(w\) has
\[
                          q(w)>n^{3/2-\epsilon}.                 \tag{1}
\]
There are odd-index integral representatives with polynomial-bit presentations and \(\mu(I)=O(n^2)\) in these classes. This is an existence result. It bounds the energy parameter of methods that explicitly search a ball of integral scalar images.

## Exact divisor criterion

Each \(R\)-linear functional on \(I\) is multiplication by some \(\theta\in I^{-1}\), by extension of scalars to \(K\). For fixed \(0\ne w\in R\),
\[
 \exists\, f\in I,\ \theta\in I^{-1}:\ w=\theta f
 \quad\Longleftrightarrow\quad
 (w)\text{ has an integral ideal divisor in the class }[I].      \tag{2}
\]
Indeed \(J=\theta I\) is integral and \((w)=J((f)I^{-1})\). Conversely, write a divisor \(J\) in that class as \(\theta I\). The inclusion \(w\in J\) gives \(f=w/\theta\in I\). The map and the point may both depend on \(w\).

For a proposed list of image words, (2) characterizes class compatibility. Feasibility at a prescribed energy for \(f\) still requires its metric. A point minimizing \(q(\theta f)\) can have a larger \(q(f)\) than the input minimum.

## Counting ideal divisors

Suppose \(q(w)\le T\), with \(T=n^{O(1)}\). Parseval on the cyclotomic embeddings and AM–GM give \(|N(w)|\le T^{n/2}\). Each odd prime ideal has norm at least \(2n+1\), because reduction of \(\zeta_{2n}\) retains order \(2n\) at odd residue characteristic. The sum of their exponents in \((w)\) is therefore \(O(n)\). They contribute at most \(2^{O(n)}\) divisors. The exponent at the unique prime over two is \(O(n\log n)\), giving only \(O(1+n\log n)\) further choices. A single \(w\) consequently accounts for at most \(\exp(O(n))\) classes.

The disjoint interiors of the unit cubes centered at integer words of length at most \(\sqrt T\) lie in the Euclidean ball of radius \(\sqrt T+\sqrt n/2\). Its volume bounds the number of words by
\[
                      [C(1+\sqrt{T/n})]^n
\]
for an absolute constant \(C\). With \(T=n^{3/2-\epsilon}\) the logarithm of the number of classes in (2) is at most
\[
               (1/4-\epsilon/2)n\log n+O(n).
\]
The total class number is at least the relative class number. In this tower the latter has logarithm \((1/4+o(1))n\log n\). In Louboutin's asymptotic the absolute discriminants are \(n^n\) for \(K\) and \(n^{n/2}/2\) for its maximal real subfield. Division by the class number proves (1). [Louboutin, Corollary 26](https://www.impan.pl/shop/en/publication/transaction/download/product/82761#page=16) · [Washington, Theorem 4.20](https://link.springer.com/chapter/10.1007/978-1-4612-1934-7_4)

The same count gives a support bound at larger energies. At \(q(w)\le n^b\) for fixed \(b>0\), all words with support at most \(s\le n\) number at most \(2^n(1+2n^{b/2})^s\). For every fixed \(0<\alpha<\min(1,1/(2b))\), the fraction of ideal classes represented by any such word with \(s\le\alpha n\) tends to zero. This bound allows the map to be chosen separately for each shortest vector.

## Height and algorithmic scope

Counting real Hermitian values in the embedding mean norm gives a metric-uniform consequence. Almost every ideal class has squared minimum at least a constant times the degree in every integral invariant metric. The same estimate holds within the subgroup represented by canonical unimodular ideals. [Minimum and mean-distance bounds](IDEAL_CLASS_MINIMUM.md)

Minkowski's ideal-class bound supplies an integral ideal of norm at most \(\exp(O(n))n^{n/2}\) in each class. Dividing out the power of the principal prime \((1-\zeta_{2n})\) gives an odd-index integral representative of at most the same norm. Its integer HNF has \(O(n^3\log n)\) bits. Applied to the coefficient lattice, Minkowski's cube bound gives \(\mu(I)\le n\,N(I)^{2/n}=O(n^2)\). These arguments establish existence at small input height.

For a promised primitive YES example, write \(\pi=1-\zeta_{2n}\). One has \(\pi^{n/2}I=(1-\zeta_{2n}^{n/2})I\), since the two principal ideals have the same dyadic valuation and norm. Its minimum is \(2\mu(I)\). Choose the first \(j\) with \(\mu(\pi^{j+1}I)>\mu(I)\). Then \(\pi^j I\) still has minimum \(B=\mu(I)\), its dyadic kernel has minimum greater than \(B\), and it represents the same class. Its index grows by a factor of at most \(2^{n/2}\). Its unique nonzero residue modulo its dyadic kernel supplies the specified primitive coset.

On the intended line of a compiled graph, any scalar expression in its two coordinates that takes integral values on the whole line restricts to a map \(I\to R\). The preceding count applies to every nonzero such restriction, including the cancelling choice \(e-a_0x\). A restriction that vanishes on the line leaves the input minimum to be determined inside its kernel. The same argument applies to each nonzero row of a map to several copies of \(R\).

The native single-prime ideals already contain a vector of squared length \(O(n)\), so the identity map places them outside the class family in (1). There the published compiler puts a large component in the specific difference \(e-x\). For general ideals (1) limits all globally integral scalar changes that seek a short nonzero word. Smaller-field projections, affine choices, or processing a dense set of labels implicitly require other arguments. [Exact strip solver and native bounds](WEIGHTED_GRAPH_STRIP.md)
