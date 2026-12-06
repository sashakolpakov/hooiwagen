# Eliminating binary product gates with private input directions

On an explicitly parameterized affine space of dimension \(m\) over \(\mathbb F_2\), impose \(t\) equations
\[
                  a_i(x)b_i(x)=\ell_i(x)
\]
with affine readings \(a_i,b_i,\ell_i\). For a set \(I\) of \(k\) gates let \(V_{\rm out}\) be the span of the linear parts of every reading of the other gates. Include any other linear readings whose values must be preserved. Call \(I\) private if its \(2k\) input rows are independent modulo \(V_{\rm out}\). Outputs of gates in \(I\) may depend on all private inputs and on all exterior coordinates.

## Finding and solving the largest private block

Start with \(I\) equal to the gate set. Form the indexed row family containing **all input rows**, the output rows of gates currently outside \(I\), and the additional protected readings. If removing either input row of a candidate gate leaves the row rank unchanged, move that gate outside \(I\). Repeat until stable. All operations are Gaussian elimination. Every genuinely private subset survives: as long as it remains in the candidate set, the tested outside outputs form a subset of the rows modulo which its inputs must be independent. A failed rank-drop test persists on adding outside rows. At termination every remaining input row is independent of all the others, so they are jointly independent modulo the outside rows. This proves that the surviving set is the unique largest private block.

Linear elimination provides a \(2k\)-dimensional space annihilating the outside readings and mapping bijectively to the private input coordinates. Choose the kernel of the private input rows as a complementary space. In these coordinates the outside equations depend only on \(y\in\mathbb F_2^{m-2k}\), and the private input bits \(z=(a_i,b_i)_{i\in I}\) run freely at each fixed \(y\). Affine constants are incorporated in the coordinate change. The private outputs have the form \(L_i(y)+\lambda_i\cdot z\).

**Every exterior solution extends constructively.** At fixed \(y\), choose an unprocessed gate \(i\), and let \(\beta\) be the coefficient of \(b_i\) in its current output row. Set \(a_i=1+\beta\). Its equation now solves uniquely for \(b_i\) as an affine function of the other private input pairs. Substitute in all remaining output rows. Their input pairs remain free coordinates, so iteration and back-substitution complete the entire block in polynomial time. An empty exterior instance therefore gives a solution directly. For example, if the independent input pairs are the original coordinates and \(\ell_i=a_{i+1}\) around a cycle of length at least two, no single gate is private and the full cycle is private.

The resulting existence problem has \(t-k\) gates and dimension \(m-2k\). Any further constraint checked after completion must be invariant on the eliminated directions or included in the system. In particular this operation alone need not preserve an uncompiled cost minimizer.

## Multiplicities and signed counts

The number of extensions is always odd and can depend on \(y\). Already \(ab=y\) has three solutions at \(y=0\) and one at \(y=1\). An exact shortcut modulo higher powers of two keeps this dependence.

For \(S\subseteq I\), put \(J=I\setminus S\) and \(\gamma=\sum_{i\in J}\lambda_i\). Write \((\gamma_{a_i},\gamma_{b_i})\) for its pair at gate \(i\). The number of private completions at \(y\) is
\[
 \sum_{\substack{S\subseteq I\\
           (\gamma_{a_i},\gamma_{b_i})=(0,0)\ \forall i\in S}}
       2^{|S|}(-1)^{\sum_{i\in J}
                      [L_i(y)+\gamma_{a_i}\gamma_{b_i}]} .                 \tag{1}
\]
Indeed the indicator of a gate is \([2+\sum_{r,s}(-1)^{rs+ra_i+sb_i+\ell_i}]/4\). Choose its constant summand on \(S\) and sum over all \(2^{2k}\) private input assignments. Character orthogonality cancels the denominator and forces the unique active character pair to equal the corresponding pair of \(\gamma\); it forces zero on inactive pairs. This proves (1), including its parity claim.

For precision \(2^h\), use only \(|S|<h\). Each surviving term asks for a signed count on the exterior, twisted by the known affine character in (1), modulo \(2^{h-|S|}\). In the ordinary gate Fourier expansion such a twist shifts the required XOR of input and output characters. With \(d=2t-m\), the exterior has the same \(d\). Inactive-subset enumeration therefore tests at most
\[
    \sum_{j=0}^{\min(k,h-1)}\binom{k}{j}
       \sum_{\substack{0\le l\le t-k\\l<d+h-j}}\binom{t-k}{l}
\]
exterior Gauss sums, with polynomial arithmetic and the additional cost of generating the private subsets. If \(d+h-j\le0\), the signed exterior count already vanishes at the required precision. For existence, solving the exterior and extending directly also works when its solution count vanishes at the chosen precision.
