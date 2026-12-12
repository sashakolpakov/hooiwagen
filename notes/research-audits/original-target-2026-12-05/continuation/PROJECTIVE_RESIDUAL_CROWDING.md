# Cheaper residual directions after rational scaling and units

If the target ball contains a nonzero word, the exact two-track construction can force at least \(2^h\) distinct residual directions with smaller projected cost than the cheapest direction of **any** nonzero target word through its cap. A direction identifies two nonzero elements of the actual row-image ideal when their ratio belongs to \(\mathbb Q^\times R^\times\). Its price is the least projected squared norm of any nonzero representative in that ideal. This allows both additive primitivization and minimization over the full unit group; it does not allow a representative outside the ideal. The deterministic polynomial-bit construction retains the complete exact-grade bijection and the single exceptional Fourier pair. [Underlying construction](../../../EXACT_TWO_TRACK_METRIC.md)

In the original proof the rational denominator \(Q\) puts every retained residual \(u\) in \(Q\mathcal J\), for the actual image ideal \(\mathcal J\). Its Bézout identity gives an explicit integral lift of \(u/Q\). Saturating the plane of a primitive divisor and its rotation then gives at least \((Q-2)/n\) different cheaper field norms. This remains valid after minimizing over unit associates of all winning residuals because units preserve \(Q\mathcal J\) and additive primitivity. Dividing the winner by its rational-integer content can, however, lower its own projected cost by a factor of at least \(Q^2\). We change the denominator to address this extra operation.

## Preserve the graph and identify the image ideal

Use the notation of the underlying construction. The source is the ideal \(I\subset R=\mathbb Z[\zeta]\), for \(\zeta\) of order \(2n\), \(n\ge2\) dyadic. The slope \(F\ne0\), integer scale \(A\), and \(w=\Delta/(F\bar F)>0\) are already constructed. The integral points of \(y=Fx\) have \(x\in I\), and \(D=R+FR=I^{-1}\). Set \(T=A^2B\). For every \(U\in K\), the row \(a=(-UF,1+U)\) sends every graph word to \(u=Fx\). Thus the graph identity \(q_H(x,Fx)=A^2q_\alpha(x)\) holds also for complex \(U\). Every retained \(u\) has coefficient norm at most \(\sqrt T\), since \(H=I_2+wa^*a\) dominates the coefficient metric.

Use the published filter \(U_0=T_0/d_0\), \(T_0\in R\), \(d_0\) a positive rational integer, with \(\ell+1\) in place of \(\ell\). Its hot value is at least \(2^{\ell+1}\), and all ordinary values are at most \(2^{-(\ell+1)}\). For \(n=2\) use the sole value \(2^{\ell+1}\). Choose \(d>0\) with \(dF\in R\), and set
\[
 C=d_0^2 d\,|N_{K/\mathbb Q}(dF)|,\qquad
 \beta=C(M+\zeta),\qquad U=U_0+\beta^{-1},\qquad
 Z=\beta U_0,\quad V=1+Z .
\]
Require \(M-1\ge2M_F\), with \(M_F\ge\max(1,\max_\sigma|\sigma F|)\) as in the published proof. Every embedding has \(|\sigma\beta|\ge M-1\). Hence the hot value satisfies \(|\sigma_0 U|\ge2^\ell\). At ordinary places \(|\sigma U|\le1/M_F\). The excess there is at most \(5w_\sigma\), since \(|\sigma UF|\le1\) and \(|1+\sigma U|\le2\). The hot determinant is at least \(\Delta_\sigma|\sigma U|^2\ge2^{2\ell}\). The published graph-domain and Schur-complement bounds now give exactly the original entire-ball bijection.

For the genuine row image \(\mathcal J=a(R^2)\), one has
\[
                 \beta\mathcal J=(VF,V+\beta)=D .
\]
Indeed \(Z\) and \(Z^2/\beta\) are integral. At every prime dividing \(\beta\) we have \(Z=0\) and \(V=V+\beta=1\) in the residue field. In particular \(V,V+\beta\) are coprime. Every prime where \(F\) has nonzero valuation divides \(C\). A negative valuation requires a prime of \(d\), and a positive valuation gives a prime of the integral \(dF\), whose underlying rational prime divides \(N(dF)\). At these primes the valuation of \((VF,V+\beta)\) is \(\min(v(F),0)\). At other primes \(F\) is a unit and coprimality gives valuation zero. These are the valuations of \(D\). The displayed construction needs no prime factorization. Usual rational-integer row clearing scales every image point and \(\mathcal J\) together.

## Control primitive representatives independently of the new denominator

Choose an integral-lattice basis of \(D\), with rational power-coordinate matrix \(S\). Multiplication by \(\zeta\) has an integral matrix \(J_D\) in this basis and no rational eigenline. Write \({\rm cont}_D\) for the gcd of the integer coordinates. For primitive \(v\in D\) put \(g={\rm cont}_D((M+\zeta)v)\). It divides every minor
\[
          v_i(J_Dv)_j-v_j(J_Dv)_i
           =v_i((MI+J_D)v)_j-v_j((MI+J_D)v)_i .
\]
Some minor is nonzero. Therefore \(g\le2\|v\|_\infty\|J_Dv\|_\infty\) in \(D\)-basis coordinates, uniformly in \(M\).

For a nonzero retained residual \(u=Fx\), let \(v=u/{\rm cont}_D(u)\). In ordinary power coordinates both \(v\) and \(\zeta v\) have Euclidean length at most \(\sqrt T\), so
\[
      g\le G=\max(1,\lceil2\|S^{-1}\|_\infty^2 T\rceil).
\]
Here the matrix norm is maximum absolute row sum. In addition to the spectral requirement choose \(M-1\ge G(n2^h+3)\). These bounds require only polynomially many **bits** of \(M,C,\beta\). Inverting \(M+\zeta\) uses denominator dividing \(M^n+1\). Field arithmetic yields the output in the claimed bit cost.

Identify \(\mathcal J\) with \(D\) via multiplication by \(\beta\). For \(c=UF\overline{UF}+(1+U)(1+\bar U)\), the transported projected norm \(\|\cdot\|'\) on \(D\) has totally positive weight \((w+c^{-1})/(\beta\bar\beta)\). The primitive representative of the rational line of \(\beta u\) is \(z=(M+\zeta)v/g\). The integer factors \(C\) and \({\rm cont}_D(u)\) disappear. Multiplication by each ring unit maps \(D\) onto itself, so it preserves additive content. Thus two primitive points differ by a rational scalar and a unit exactly when they are unit associates. The minimum price of a direction is attained at a primitive unit associate by discreteness.

If the retained nonzero ball is nonempty, choose \(ez\) of least norm over the primitive representatives of the directions of all its residuals, for a unit \(e\). The point \(v'=ev\) is primitive, and at every embedding \(|M+\sigma\zeta|\ge M-1\). Regardless of the dependence of the positive transported weight on \(M\), this gives
\[
                \|v'\|'\le \frac{G}{M-1}\,\|ez\|' .
\]
The content bound computed at \(v\) still applies because multiplication by \(e\) commutes with \(M+\zeta\) and is unimodular on \(D\).

## Count cheaper directions by actual projected cost

In \(D\cap\operatorname{span}_{\mathbb Q}(v',\zeta v')\), extend \(v'\) to an integral basis \((v',b)\). The perpendicular projection of \(\zeta v'\) on the line normal to \(v'\) in that plane is a nonzero integer multiple of the projection of \(b\). Its length is at most \(\|\zeta v'\|'=\|v'\|'\). Subtracting an integer multiple of \(v'\) reduces the parallel component of \(b\) to length at most \(\|v'\|'/2\), giving \(\|b\|'\le\sqrt5\,\|v'\|'/2\). For each \(0\le j<n2^h\), the point \(b+jv'\) is primitive in the saturated plane and hence in \(D\). Its norm is at most \((j+\sqrt5/2)\|v'\|'<\|ez\|'\).

The polynomial \(N(b+Yv')\) has degree \(n\) and nonzero leading coefficient. Its values on these integers are positive since \(K\) is totally imaginary and all points are nonzero. At least \(2^h\) distinct norms occur. The corresponding primitive points are inequivalent under rational scaling and units, and each direction has minimum price below that of every retained direction. No integral lift of any representative in one of the counted directions belongs to the physical target ball.

The comparison uses the real-fiber projected cost in the specified row. It gives an output-size obstruction to enumerating directions in this order. The best integral physical lift along a rational direction is a different cost. The construction also supplies the graph on which the full low-energy ball lies.
