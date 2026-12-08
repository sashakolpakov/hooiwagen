# Source minima orthogonal to explicitly constructed rational roots

Alexander Kolpakov

Let \(L\) be even unimodular of ordinary dimension \(D\), with a written positive Gram and a fixed-rank dyadic marking. Let \(B\) be a squared-length cutoff. After the published quasipolynomial short-frame preparation, the following constructions are deterministic. At \(B=D\) they cover every shortest vector by Minkowski's theorem. All orthogonality statements concern the original metric.

* A polynomial-size bank of rational vectors of squared length two spans \(w^\perp\) **using only members perpendicular to \(w\)**, for every nonzero \(w\in L\) with \(\|w\|^2\le D\). All the bank vectors can be chosen outside \(L\). Each gives an explicit, polynomial-index even unimodular neighbor with a known root.
* A second menu contains a single root perpendicular to any prescribed tuple of \(t\) source words through \(B\), using input-independent coverage of all such tuples. With \(2t+4\le D\), the size and postprocessing work are \((D(1+B))^{O(t+1)}\operatorname{poly}(\beta)\), where \(\beta\) is the input bit length. The root denominators are polynomial in \(D,1+B\) with an absolute exponent, including when \(t\) grows. Thus \(t=O(\log D)\), \(B=D\) gives a strict \(2^{O(\log^2 D)}\) bound after preparation.

The first assertion concerns simultaneous coverage by a common bank of individually computable neighbors. The perpendicular subbank for an unknown shortest \(w\) has to be identified before its span can be used to recover \(w\). Neither construction requires numerical evaluations of theta series.

## Four-dimensional calculation

A basis \(v_1,\ldots,v_4\) of a positive rational four-dimensional space taken from \(L\) has integral Gram \(H\). Consider
\[
           a^\top H a-2d^2=0 .
\]
Meyer's indefinite-form theorem in five variables guarantees a rational nonzero zero. Cassels's bound gives an integral solution with \(\max(\|a\|_\infty,|d|)\le[3(2+\sum_{ij}|H_{ij}|)]^2\). Positivity forces \(d\ne0\). Enumeration in this fixed five-dimensional box therefore finds a rational vector \(u_0=\sum_i a_iv_i/d\) of squared length two. The cost is polynomial in the numerical height of the Gram. [Serre, *A Course in Arithmetic*, Chapter IV, Corollary 2](https://www.math.purdue.edu/~jlipman/MA598/Serre-Course%20in%20Arithmetic.pdf#page=53) · [Fukshansky, Cassels's bound, equation (3)](https://www1.cmc.edu/pages/faculty/lenny/papers/cassels.pdf#page=2)

Choose rational \(c_2,c_3,c_4\) forming a basis perpendicular to \(u_0\) inside this space by ordinary elimination. Only fixed-size systems are involved. In each of the three planes spanned by \(u_0,c_i\), the following vectors have squared norm two:
\[
        u_i(h)=\frac{(1-h^2\|c_i\|^2/2)u_0+2h c_i}
                       {1+h^2\|c_i\|^2/2},\qquad h=1,\ldots,100 .
\]
The positive parameters give different non-antipodal directions within each plane. At most \(3^4=81\) original lattice points of length at most \(\sqrt2\) lie in the four-space by packing. Test membership in \(L\) and take two surviving directions from the first plane and one from each other plane. These four nonintegral roots span the four-space. Their coefficients in the \(v_i\) basis still have polynomial numerical heights in the entries of \(H\).

Reduce each \(u=z/d\) to lowest positive denominator in the written \(L\)-basis. Here \(d>1\) and \(\|z\|^2=2d^2\). The content of \(z\) divides \(d\), since the norm divided by two is integral on \(L\); reduction thus makes \(z\) primitive. For \(C=\{x\in L:\langle x,z\rangle=0\bmod d\}\), both indices of \(C=L\cap(C+\mathbb Zu)\) are \(d\) by unimodularity and primitivity. The new Gram is integral and even because \(u\) has norm two and pairs integrally with \(C\). HNF computes the neighbor and both inclusions. In particular if \(\langle w,u\rangle=0\), the actual source word \(w\) belongs to the common intersection. [Neighbor index calculation](SOURCE_SHELL_ROOT_NEIGHBOR.md)

## A polynomial bank spanning each perpendicular

Acquire \(D\) rationally independent **integral** words \(b_i\) of length at most \(10D\) by Theorem B(b). An integral unimodular lattice has all normalized determinant slopes one, so success is verifiable by rational rank and length tests. Set \(\Delta=\max(1,\lceil10D\sqrt B\rceil)\). Every affordable word has integral readings \(h_i=\langle b_i,w\rangle\) with \(|h_i|\le\Delta\). [Pinned frame bound](../../PUBLISHED_BOUNDARY.md)

Visit every set of five distinct frame indices and every row in \([-\Delta,\Delta]^5\cap\mathbb Z^5\). For a nonzero row, its kernel has four integral independent columns bounded by \(2\Delta\), obtained by eliminating one nonzero pivot. Use the procedure above on their images in \(L\). For the zero row visit the five coordinate four-spaces, whose sum is the entire local five-space. This is polynomial numerical work in \(D,1+B\), including unused and duplicate branches.

To prove the global spanning assertion choose any index \(p\) with \(h_p\ne0\). For every \(j\ne p\), the vector \(h_p b_j-h_j b_p\) belongs to the kernel on some visited set of five indices containing \(p,j\), using the true row there. It is therefore spanned by retained bank roots orthogonal to \(w\). Those \(D-1\) vectors are independent and span \(w^\perp\). This proof uses the readings only to certify coverage. The bank itself was computed without them.

## One root perpendicular to many source words

Use \(s=2t+4\) of the independent frame words. For the coverage proof put the \(t\) unknown rows of readings in an integer matrix \(M\) with entries bounded by \(\Delta\). If \(M\) has rank \(h\le t\), its integral kernel in \(\mathbb Z^s\) has dimension \(k=s-h\ge t+4\) and covolume at most \((\sqrt s\,\Delta)^t\). The covolume equals that of the primitive row saturation by Euclidean exterior duality. Independent rows from \(M\) bound the latter by Hadamard's inequality.

Nonzero integer vectors have ordinary length at least one. For the successive lengths of the kernel, Minkowski's second theorem gives
\[
 \lambda_4^{k-3}\le\prod_i\lambda_i\le(2\sqrt{k})^k(\sqrt s\,\Delta)^t .
\]
Since \(k\ge t+4\), \(V=(2s)^5(1+\Delta)\) bounds four independent integral kernel vectors in coefficient supremum norm. Their images \(v_i\) in the source have length at most \(10DsV\). The four-dimensional calculation supplies a root outside \(L\) in their span. Its rational coefficients relative to the original \(s\) columns have polynomial numerical height in \(D,1+B\) with an absolute exponent. The root search, perpendicular basis and circle parameterizations use fixed dimension after the four vectors have been found.

Enumerate quadruples of columns in \([-V,V]^s\cap\mathbb Z^s\), discard dependent quadruples and apply the four-dimensional procedure to the rest. At most \((2V+1)^{4s}\) trials include the required unknown quadruple, and the same polynomial bounds pay for all fixed-size computations. This algorithm never enumerates the \(t\) unknown rows of \(M\). Its polynomial bit factors include the sizes of the original basis coordinates.

## What retention gives

Each source section \(L\cap u^\perp\) is computed by a saturated integer kernel. A nonzero word found there is a valid source word. Taking the minimum over the sections would recover the original minimum. The neighbor's own perpendicular section can acquire extra short vectors, even on a branch preserving a source minimum. [A strict example and a small-field refinement](SHORT_ORTHOGONAL_SUBFIELD_ROOTS.md)

A single ordinary section has rank \(D-1\). The original degree \(n>1\) dyadic field cannot act on that rational space since \(n\mid D\) and \(n\nmid D-1\). The bank roots spanning \(w^\perp\) need not be roots of one common integral neighbor. Intersecting every bank kernel discards candidate words. The unresolved step is to identify a winning incidence pattern or optimize in a minimum-bearing section at quasipolynomial cost. [Uniform prescribed-shell sampling](PRESCRIBED_SHELL_ORTHOGONALITY.md)


## A finite check in dimension eight

In the standard \(E_8=D_8\cup((1/2,\ldots,1/2)+D_8)\) model, enumerate integer \(z\) with at most five nonzero entries, \(\|z\|^2=18\) and \(z\not\equiv0\bmod3\). This gives 14,784 signed words. Each belongs to \(D_8\) since its coordinate sum is even. Each \(z/3\) is a rational root outside \(E_8\). Testing the 240 signed \(E_8\) roots by exact products gives either 1,680 or 3,624 perpendicular candidates per root. Their coordinate rows have rank seven modulo 101 in every case, hence rational rank seven by orthogonality. This check uses a single denominator three and the stated support bound. The general four-dimensional argument allows varying denominators.
