# Conditioning physical energy moments on a conjugate product

Consider the native lattice \(P=\ker(x\mapsto x(\omega)\bmod p)\) in \(R=\mathbb Z[X]/(X^n+1)\), where \(n\ge4\) is a power of two, \(p\ne3\) is a split odd prime, and energy is the sum of squared coefficients. One can compute low-degree physical moments on the simultaneous condition
\[
                uv=h,\qquad u=x\bmod\mathfrak q^t,\quad v=\bar x\bmod\mathfrak q^t
\]
in quasipolynomial time for polylogarithmic moment degree and precision exponent \(t\), for any specified unit \(h\). Here \(\mathfrak q\mid3\). There are two conjugate primes of residue degree \(f=n/2\), since \(3\) has order \(n/2\) modulo \(2n\) and its powers exclude \(-1\) modulo eight. Their common quotient ring is \(O_t=W_t(k)\), where \(k=\mathbb F_{3^f}\). Write \(M=3^t\) and \(Q=3^f\). The pair \((u,v)\) determines \(x\bmod MR\) by CRT. Signed rotations preserve \(uv\). If \(uv=0\bmod3\), either \(u=0\bmod3\) or \(v=0\bmod3\), so two explicit index-\(Q\) sublattices cover that case.

## Reducing a physical moment to a short list of characters

Take an integral basis \(U\) of \(P\) and \(x=Uz\) with each \(z_j\) in an integer interval of length a multiple of \(M\). Choose intervals covering the desired ball by the coordinate dual norm bounds. Every record satisfies the original prime constraint. The calculation allows an affine origin and any jointly surjective pair of affine readings to \(O_t^2\), with the rank condition on its linear part. In the native case this follows from CRT and the index \(p\) being prime to three. [Common covering box](COMMON_AFFINE_BOX_MOMENTS.md)

Expand a polynomial mark of physical degree \(k_1\) in the integer basis coordinates. Each monomial uses a set \(S\) of at most \(k_1\) coordinates. Fix their residues modulo \(M\) in \(M^{|S|}\) trials and sum their integer powers over their progressions. The other residues have uniform multiplicities. Their image in the two readings is an affine coset \(c+D\) with constant fiber size, both computed by Smith form. The index of \(D\) in \(O_t^2\) is at most \(M^{|S|}\), since adding the deleted columns restores surjectivity. If the original map has index \(I\), this bound becomes \(I M^{|S|}\) and enumeration pays that extra factor.

Put \(\psi_t(z)=\exp(2\pi i\operatorname{Tr}(z)/M)\), using the unramified ring trace. Its pairing is perfect by unramifiedness. Expand the indicator of \(c+D\) by its annihilator, including the translation phase and the factor \(1/[O_t^2:D]\). Each term on the product fiber reduces to
\[
               K_t(A,Bh)=\sum_{u\in O_t^\times}\psi_t(Au+Bh/u).
\]
Here \(A,B\) inside character formulas are frequency coefficients. For one physical monomial the list has at most \(n^{O(k_1)}M^{O(k_1)}\) terms. A written sum pays for each monomial, including all products in a signed Gram test. Integer power sums over the intervals use their bit lengths. Cyclotomic arithmetic has degree at most \(M\). Arbitrary physical prefix clipping can change the image index or break uniform residue multiplicities and requires separate accounting.

## Evaluating the character terms

At precision one the all-zero frequency gives \(Q-1\), and one zero coefficient gives \(-1\) if the other is nonzero. With \(ABh\ne0\), the answer is
\[
           \#E_{ABh}(k)-Q-1,\qquad E_c:\ y^2=x^3+x^2-c,
\]
where the point count is projective. This elliptic count takes polynomial time in \(f\), for instance by fixed-characteristic point counting of the affine equation and adding its point at infinity. [Moisio, Lemmas 8.1–8.2](https://arxiv.org/pdf/0706.2112) · [Lauder and Wan, Theorem 1](https://arxiv.org/pdf/math/0612147)

For general \(t\), remove the common factor \(3^s\) from the frequencies, using valuations capped at \(t\). If \(s=t\) return \((Q-1)Q^{t-1}\). Otherwise reduce to primitive frequencies at precision \(m=t-s\) and multiply by \(Q^s\). At \(m\ge2\), partition units as \(a+3^{\lceil m/2\rceil}z\). Orthogonality in \(z\) kills each part unless \(A-Bh/a^2=0\bmod3^{\lfloor m/2\rfloor}\). Both coefficients must then be units. The surviving parts arise from the two Hensel roots \(r^2=Bh/A\bmod3^m\) if there are roots at all. For \(m=2j\) each root contributes \(Q^j\psi_m(2Ar)\). For \(m=2j+1\ge3\) it contributes
\[
       Q^j\psi_m(2Ar)\sum_{z\in k}\psi_1\big((A/r)z^2\big).
\]
Expanding about \(r\) kills the linear term and the cubic terms vanish at this precision. Diagonalize the trace quadratic form over \(\mathbb F_3\) to evaluate the last sum. Finite-field square roots can be found in randomized polynomial time and verified. No step scans the \(Q\) residue classes.

## Exact checks and selection

In degree eight, \(p=337,\omega=191\), all 80 nonzero products and 45 moments through physical degree two agreed with direct evaluation on the 6,561 integral basis-box records. The degree-64 check at \(p=67073,\omega=1266\) priced 2,145 basis-coordinate moments at a selected product over \(\mathbb F_{3^{32}}\) using 2,556 distinct elliptic traces. The recovered sum of physical energies was 518845648787894010. Higher-precision checks compared 14,186 exact sums over unramified rings in residue degrees one and two through \(t=4\), and 98 bin counts obtained by Fourier inversion. [Field replay](../code/experiments/native_kloosterman_moments.py) · [Unramified-ring replay](../code/experiments/unramified_kloosterman.py)

Full-field product conditioning gives two distinct ways to seek a target. A positive signed energy moment on an affordable window can be followed to a single word. A few relative traces of the product can also be priced jointly before choosing either factor or a full product value. [Positive-price digit selection](PRODUCT_DIGIT_SELECTION.md) · [Relative trace conditions](RELATIVE_PRODUCT_TRACES.md)

The remaining uniform question is whether the input supplies a condition with a detecting energy mark at the first shell and a way to exclude every lower shell at affordable total cost. Exact conditional sums provide the tests. Their detection degree may grow with the dimension even on a genuine first-shell product. A separate degree-eight experiment certifies the first shell and selects one rotation class from joint trit moments. [Width bounds](MOMENT_SOURCE_WIDTH.md) · [Native joint-trit selector](NATIVE_JOINT_TRIT_GRAMS.md)

## A whole-product selector on the degree-eight input

Use the same ternary native basis box as the joint-trit replay and test **every** product in \(\mathbb F_{81}\), including zero by the union of its two axes. Each shortest word has 16 signed rotations of the same product. For a proposed energy \(e\) and product \(h\), subtract their required contribution \(16v(e)v(e)^t\) from the conditional Gram of \(v(q)=(1,q,q^2,q^3)^t\). A negative direction certifies that this class cannot occur at \(e\). At each grade 1 through 5 every product failed. Only \(h=\eta\) survived at grade 6, for \(\eta\) a root of \(T^4+T^2+2\). Pooling the same degree-three moments solely by energy modulo three left all six grades unresolved.

For this product the 80 possible first factors have five signed-rotation classes. The coset of \(1+\eta\) generates the order-five quotient, as \((1+\eta)^{16}\ne1\). Taking its five powers times \(\eta\) and applying CRT in the ternary basis box gives energies 6, 15, 21, 36 and 42 in sorted order. The first gives \(2X-X^2-X^5\). Here the centered basis box itself is bijective modulo three, so the small precision suffices for reconstruction. The replay charges all 81 proposed products and all five final representative checks. An independent enumeration verified all 567 moment entries. [Exact whole-product selector](../code/experiments/native_product_shell.py)

At larger precision, a few relative traces can be priced before naming any full product, including the absolute trace forced by the input energy. [Lifted relative product traces](LIFTED_PRODUCT_TRACES.md)

The winning product can also be selected on this input using only three prescribed scalar trace probes and the forced energy trace, for 27 joint bins. At higher precisions the same kind of trit exclusion can learn the next norm digit when the observed lists suffice. [Norm-digit selector and its total cost](NATIVE_NORM_DIGITS.md) · [Selecting both factors on a positive relative-trace window](RELATIVE_PRODUCT_READOUT.md)
