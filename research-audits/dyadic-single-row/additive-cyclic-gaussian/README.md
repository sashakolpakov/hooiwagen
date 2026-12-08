# An exact rank-two Gaussian quotient

Alexander Kolpakov

For \(L=\mathbb Z[i]^2\) with squared cost \(q(z)=|z_1+z_2|^2+|z_2|^2\le2\), the experiment constructs a cyclic quotient of order **1,192,343,883,349** in the original metric. All 32 nonzero capped words generate its additive group. Rational coordinate rounding recovers all 33 capped words, including zero. The unit labels \(1\) and \(-1\) both have empty capped fibers. [Construction](../ADDITIVELY_CYCLIC_ROUGH_PENCIL.md) · [Runnable Python](check.py) · [Exact transcript](verified.out)

Use \(c=Uz\) with \(U=\left(\begin{smallmatrix}1&7\\7&50\end{smallmatrix}\right)\). In the independent Gaussian variables \(a=z_1+z_2,\ b=z_2\), the two readings are \(a+6b\) and \(7a+43b\). Cauchy–Schwarz bounds their squared norms by 74 and 3,796. The first reading can vanish on a nonzero word only from squared cost 37 onward. The kernel of the second consists of \((a,b)=(43v,-7v)\), with nonzero squared cost at least 1,898.

The fixed scan used the first two \(t\in[1024,2048]\) with distinct prime \(t^2+1>3796\), in increasing order. Exact trial division selected 1036 and 1054. In \(R/(t+i)\), the image of \(i\) is \(-t\). Applying this evaluation to each reading and using ordinary CRT gives the label. The pair of scalar representatives \((1,1)\) maps to label 1. The word before mixing is \(U^{-1}(1,1)\). The integral kernel matrix \(F\) consists of the columns of \(U^{-1}\operatorname{diag}(t_1+i,t_2+i)\) in real coefficient coordinates. Its determinant equals the order of the cyclic target. Evaluation on the four ordinary basis vectors gives \(\mathrm{label}(iz)=283538233939\,\mathrm{label}(z)\pmod{1192343883349}\).

The four leading principal minors of \(F^{\mathsf T}GF-8I\) are strictly positive. For a representative \(v\), any affordable \(v-Fh\) therefore has \(\|F^{-1}v-h\|_2<1/2\). The code rounds \(F^{-1}v\) coordinatewise and tests the original cost. Exhausting the dimension-four ball in \((a,b)\) gives 1, 8 and 24 words at squared costs 0, 1 and 2. Their labels are distinct and every positive-cost label has gcd 1 with the target order. Exhaustion proves the other 1,192,343,883,316 labels have empty capped fibers.

Run the linked Python script with SymPy installed. It uses integer and rational arithmetic and records every attempted value. This measures one fixed assembly. The asymptotic sampling probability is addressed by the construction linked above.
