# Exact boundary optimization and the remaining whole-track move

Alexander Kolpakov

In a one-delay graph, a boundary input and both incident outputs can be optimized jointly in polynomial bit time once their outer neighbors are fixed. On the unrestricted compiler's outputs, however, the public least-energy axis cannot improve under any nonincreasing sequence of updates that fixes even one first-track coefficient. This holds even when each update optimizes all remaining inputs and all outputs exactly. The obstruction is to that update rule and incumbent, not to an arbitrary global optimizer.

## A joint local operation, with the crossing relation retained

For the unary graph \(y_i=a x_i+b x_{i-1}\pmod Q\), fix \(p=x_{j-1}\) and \(q=x_{j+1}\). The part of the physical squared norm affected by changing \(x_j=t\) is
\[
 t^2+\operatorname{dist}(at+bp,Q\mathbb Z)^2
       +\operatorname{dist}(aq+bt,Q\mathbb Z)^2.             \tag{1}
\]
One exact affine CVP in the ordinary three-dimensional lattice with basis
\[
 \begin{pmatrix}1&0&0\\a&Q&0\\b&0&Q\end{pmatrix},
             \qquad\text{target }(0,-bp,-aq)
\]
minimizes (1) and returns the physical input and both outputs. Seam signs change only the corresponding fixed matrix entries or offsets. If every other physical coordinate is zero, enforce a nonzero result by fixed-dimensional SVP in the zero-containing homogeneous case. Otherwise no extra nonzero restriction is needed.

At fixed track rank \(r\), the same operation has dimension \(2r+1\): the current \(r\) inputs, current \(r\) outputs, and the next first output. All other terms are constant. This prices a genuine coupled update and skips an arbitrarily long list of coarse inward output moves. It does not optimize the outer neighbors jointly with whole arc interiors. [One-delay graph and transfer](ONE_DELAY_DYADIC_FIRST_MINIMUM.md) · [Existing boundary-price algorithms](ONE_DELAY_BOUNDARY_PHASES.md)

## The public axis traps every proper first-track update

Use the compiler's notation. Its odd-modulus numerator is
\[
 N=m\mathbb Z^{rn}+\mathbb Z u,\qquad
       u_{j,i}=a_j\xi^i\pmod m,
\]
where every \(a_j\) and \(\xi\) is a unit modulo \(m\). It guarantees \(\mu(N)<B=m^2\). The compiled graph has an exact rational map \(T\), constants
\[
 c_-=1+(D-K)^2,\qquad c_+=1+(D+K)^2,\qquad L=c_+B,
\]
and the following proved properties through its public cap \(L\):
\[
 x\in N,\quad y=Tx,\quad
 c_-q_0(x)\le q_0(x)+q_0(y)\le c_+q_0(x),
 \qquad c_+s<c_-(s+1)\quad(1\le s\le B).                  \tag{2}
\]
In particular a word through \(L\) has \(q_0(x)\le B\); otherwise the last inequality at \(B\) excludes it.

If the scalar numerator label is zero, then \(x\in m\mathbb Z^{rn}\). The only nonzero such inputs through \(L\) are therefore the signed axes \(\pm m e_i\). Let \(E_0\) be the least actual graph energy among these axes, over all tracks. Every axis has energy at most \(L\), so this is an explicit incumbent. The compiler's public recovery of its integer parameters also makes this incumbent available from its written graph.

Start at any axis attaining \(E_0\). Consider an update that leaves at least one first-track coefficient unchanged, while freely optimizing any other inputs and all outputs. Every old first-track coefficient is zero modulo \(m\). If the new word has energy at most \(E_0\), (2) applies. Its unchanged coefficient is still zero modulo \(m\). Since the corresponding multiplier \(a_1\xi^i\) is a unit, the new scalar label must be zero. The new nonzero input is consequently another signed axis. By the definition of \(E_0\), no strict decrease is possible.

This argument iterates without a bound on the number of steps. The fixed coefficient may differ at every update; arbitrary ties and exact optimization of all outputs are allowed. Every nonincreasing sequence of nonzero words remains among axes of energy \(E_0\).

Nevertheless a numerator minimizer has integral grade \(s\le B-1\). Its lift has energy at most \(c_+s<c_-(s+1)\le c_-B\le E_0\). Thus the genuine graph minimum is strictly lower. This is a corollary of the all-input compiler and its grade separation, not an additional hypothesis on the original source. [Compiler proof and parameter recovery](ONE_DELAY_DYADIC_FIRST_MINIMUM.md)

## Naming the whole boundary residue is sufficient, but does not acquire it

For a prescribed first-input coefficient \(k=x_{1,0}\pmod m\), put \(\lambda_j=a_j/a_1\pmod m\) and form
\[
               c(k)_{j,i}=[k\lambda_j\xi^i]_m.
\]
The odd modulus gives unique centered representatives, hence the unique minimum of \(q_0\) in this entire numerator residue class. If \(q_0(c(k))>B\), no word of the class occurs through \(L\). Otherwise (2) shows that every other input in the class has strictly larger physical graph cost: its coefficient grade is at least one larger. The exact affordable class price and an attaining word are therefore
\[
                  E(k)=q_0(c(k))+q_0(Tc(k)),
                    \qquad (x,y)=(c(k),Tc(k)).              \tag{3}
\]
For \(k=0\), handle the nonzero condition with the public axes instead of the zero centered vector. Computing (3) takes polynomial bit time and retains every crossing relation at once. Different labels at the minimum numerator grade may have different \(E(k)\); the graph metric can break these ties.

Thus neither naming a class nor jointly optimizing a small boundary neighborhood requires scanning the coarse decoys. Selecting an unspecified minimizing \(k\) still asks for the original coupled cyclic-numerator minimum. The block trap does not cover moves changing the entire first track, changes of coordinates, temporary increases in cost, or other uses of the full input.

## Cheap distinct syndromes still fail after input-arm repricing

Here restrict to a unary compiler output and the ambient coarse product \(P=\mathbb Z^{2n}\). Suppose an algorithm takes true cheapest nonzero representatives of distinct fine syndromes, then retains the input and replaces the output by its exact cheapest fine completion. Merely counting different cheaper outputs over one winning input would not obstruct this rule. The following count instead puts **every** optimal representative of many initial syndromes below the required input grade.

The earlier [output-projection decoy argument](PHYSICAL_OUTPUT_PROJECTION_DECOYS.md) already distinguishes losing input labels from many lifts of one input. Here the count is deterministic on every unary compiler output and applies to optimal representatives of fine syndromes, with the postprocessing scope stated below.

The integral numerator ideal has index \([R:N]=m^{n-1}\): its residues modulo \(mR\) form a cyclic subgroup of order \(m\). For every nonzero \(z\in N\), ideal inclusion \((z)\subseteq N\) and AM–GM give
\[
                 q_0(z)\ge |\operatorname{Norm}_{\mathbb Q(\zeta_{2n})/\mathbb Q}(z)|^{2/n}
                            \ge m^{2-2/n}.                  \tag{4}
\]
Set \(t=m^{1-1/n}/\sqrt n\). All nonzero integer inputs in the one-sided cube \(0\le x_i<t\) satisfy \(q_0(x)<m^{2-2/n}\le\mu(N)\). There are exactly \(\lceil t\rceil^n-1\) such inputs. The ambient words \((x,0)\) have that same cost and pairwise distinct nonzero fine syndromes \(-Hx\pmod Q\). Indeed \(H\equiv1\pmod2\) is a unit in \(R/QR\), and coordinate differences have size less than \(2m<Q\).

Every true cheapest nonzero representative \((x',y')\) of any syndrome with cost below \(\mu(N)\), including every tie, has \(q_0(x')<\mu(N)\). Replacing its output by \([Hx']_Q\) cannot yield a graph minimum: all graph minima have numerator input grade exactly \(\mu(N)\). Dividing the input by an ordinary integer gcd before repricing only decreases that input grade. If \(x'=0\), repricing gives the excluded zero word.

For \(x'\ne0\), the repriced pair is also off the single field line \(y=Tx\) containing all graph minima. In unary the compiler has \(T=D+1+2X+(M/m)(X-\omega)\), with \(\omega=\xi^{-1}\pmod m\). Equality would imply that \((M/m)(X-\omega)x'\) is integral; since \(\gcd(M,m)=1\), it would force \(x'\in\ker(X-\omega\bmod m)=N\), contradicting its grade. Consequently even exact minimization within the repriced pair's saturated field line cannot recover a graph minimum. This last assertion is only a limit of line-preserving postprocessing, not a free call to a line optimizer.

The count is uniformly superquasipolynomial in degree on legal compiler outputs. Dyadic \(n\) and \(\xi^n=-1\pmod m\) imply that \(\xi\) has order \(2n\), so \(m\ge2n+1\). Since \(2^{n-1}\ge n\) for \(n\ge2\), one has \(t>\sqrt n\). Thus at least
\[
                            n^{n/2}-1                       \tag{5}
\]
distinct syndromes have strictly cheaper optimal records and fail the stated repricing operations. A cost-ordered cheapest-syndrome enumeration must process them before acquiring a winning input from one of its optimal records. This conclusion does not apply to choosing higher-cost representatives of a syndrome, changing the coarse parent, or generating new input arms by other operations. [Exact distinct-syndrome enumeration](CHEAPEST_DISTINCT_SYNDROMES_ON_LATTICE_PATHS.md)

To compare this count with a running time allowing polynomial dependence on the input bit length, take a fixed prescribed prefix and any polynomial-bit source family. The compiler has polynomial-bit output on that family, so (5) excludes a uniform \(n^{O(\log n)}\operatorname{poly}(\beta)\) bound for the stated enumerating rule. Deliberately padding the input with a much larger prefix is unnecessary. This does not make the source family hard for other methods.

The local operation, block trap, and repricing argument were independently checked algebraically. No numerical experiments or published-manuscript edits were made.
