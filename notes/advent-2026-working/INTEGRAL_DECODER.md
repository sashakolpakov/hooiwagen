# The summand circuit and the strict half-radius integral decoder

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT CHAPTER — 10 December 2026.** We now choose the parameters of the preceding state-preparation and subgroup-recovery chapters simultaneously. This gives a complete unimodular-summand circuit **given short dual advice**. A concrete integral embedding then yields an always-safe decoder for a rational target at distance strictly less than one half. The next [Fourier/bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md) obtains that short advice from an arbitrary input Gram.

Throughout this chapter \(\log\) means \(\log_2\), while \(\ln\) is the natural logarithm. A norm bound refers to length unless its square is displayed.

## 1. A simultaneous parameter choice

Let \(J\) be an integral lattice of rank \(r\geq1\), supplied with \(r\) independent vectors \(\chi_i\in J^\#\) satisfying
\(\|\chi_i\|^2\leq R\), where \(R\geq2\) is rational. All coordinates and Gram entries are written in binary; let \(\beta\) bound their total height, the dimension and the height of \(R\). Use the following parameters, in the displayed order:
\[
\begin{aligned}
 \lambda&=\lceil\log(4rR)\rceil,& d&=16\lambda^2,\\
 \kappa&=\min\{a\in\mathbb Z:2^a\geq2dR\},&
 s^2&=dR,\\
 s_*^2&=\tfrac13s^2(r+2d),& \nu&=4rd,\\
 w&=r^2+1,& \mu&=r^2+\lceil\log(16\kappa(r+1))\rceil,\\
 \mathcal N&=2\mu w^{\kappa-2}.&&
\end{aligned}
\tag{1}
\]
Square roots in Gaussian notation specify positive widths; their squares and every arithmetic comparison in this table are rational. The integer ceilings can be computed by exact rational comparisons. There is no numerical real-root oracle in this parameter choice.

**Lemma 1.** These parameters satisfy
\[
 d\geq9+4\ln r,\qquad 2^{\kappa-2}>R,\qquad
 \log\mathcal N\leq7\lambda^2,\qquad
 \sqrt{3(\nu+r+r\nu)e^{-d}}\leq\frac1{16\mathcal N}.
 \tag{2}
\]

**Proof.** Since \(R\geq2\), we have \(\lambda\geq3\),
\(\log r\leq\lambda-3\) and \(\log R\leq\lambda-2\).
These give \(16\lambda^2\geq9+4\ln r\) directly; for instance
\(\ln r\leq\log r\leq\lambda-3\).
Also \(2^{\kappa-2}\geq dR/2>R\).

Minimality of \(\kappa\) gives
\[
 \kappa\leq\log(4dR)\leq\lambda+2\log\lambda+4\leq4\lambda.
\]
Here \(\log\lambda\leq2\lambda/3\) for \(\lambda\geq3\): the inequality holds at three, and the derivative of its right side minus its left side is positive thereafter. Consequently
\[
 \log(16\kappa(r+1))\leq\lambda+\log\lambda+4.
\]
It follows that
\(\mu\leq2^{2\lambda-6}+\lambda+\log\lambda+5\leq2^{2\lambda}\);
the last elementary inequality holds at integer \(\lambda=3\) and is preserved when \(\lambda\) increases by one, since the exponential term grows by a factor four. Moreover \(\log w\leq2\lambda-5\). Therefore
\[
 \log\mathcal N
 \leq1+2\lambda+2\lambda(\lambda+2\log\lambda+2)
 =2\lambda^2+4\lambda\log\lambda+6\lambda+1
 \leq7\lambda^2.
\]
For the last step use \(\log\lambda\leq2\lambda/3\) and
\(6\lambda+1\leq7\lambda^2/3\), valid for \(\lambda\geq3\).

Because \(\nu\geq r\geq1\),
\(3(\nu+r+r\nu)\leq9r\nu=576r^2\lambda^2\).
The bounds \(\log576<10\), \(\log e>7/5\), and the preceding logarithmic inequalities yield
\[
 \log\!\left(3(\nu+r+r\nu)e^{-d}\right)
 \leq4+\tfrac{10}{3}\lambda-\tfrac{112}{5}\lambda^2
 \leq-8-14\lambda^2.
\]
The last inequality follows from
\(12+10\lambda/3\leq42\lambda^2/5\) for \(\lambda\geq3\).
For completeness, \(\log e>7/5\) follows from
\(e>1+1+1/2+1/6=8/3\) and \((8/3)^5>2^7\).
Taking a square root gives at most \(2^{-4-7\lambda^2}\), which is at most \(1/(16\mathcal N)\). \(\square\)

Choose the finite Gaussian circuit accuracy
\(\varepsilon_{\mathrm G}=1/(16\mathcal N)\).
The class-state chapter then gives preparation error
\(\varepsilon_1\leq1/(8\mathcal N)\). The subgroup chapter recovers generators of \(H\) with probability at least \(13/16>3/4\). The second inequality in (2) is exactly the bound needed for centered projection lifting using the supplied dual frame.

All numerical parameters and \(\log\mathcal N\) have polynomial height in \(\beta\). The Gaussian and reversible arithmetic circuits therefore have per-copy size \(\operatorname{poly}(\beta)\), with an absolute polynomial exponent. The total cost is
\(\mathcal N(r,R)\operatorname{poly}(\beta)\).
The factor \(\mathcal N\), including all copies, remains explicit.

A useful dimensional estimate will later control the decoder. If
\(r\leq m+1\) and \(R\leq145m^2\), then
\[
 \mathcal N(r,R)\leq
 m^{\,4\log m+4\log\log(4m)}(4m)^C
 \tag{3}
\]
for an absolute constant \(C\). Indeed
\(\lambda=O(\log(4m))\),
\(\kappa-2\leq2\log m+2\log\log(4m)+O(1)\),
\(\log w\leq2\log m+O(1)\), and
\(\log\mu=O(\log(4m))\). Multiplying the two bounds in the exponent of \(w^{\kappa-2}\) gives (3), absorbing the remaining linear and logarithmic terms into \(C\log(4m)\). This is a bound on the dimension dependence; original bit height remains in a fixed polynomial factor.

## 2. From a group output to always-valid summands

For clarity we spell out the final classical stage in the same input convention. Let \(x\in\Gamma\) be one of the \(r\) group elements returned by the subgroup circuit, and let \(X\in\operatorname{Hom}_{\mathbb Z}(J^\#,J)\) be the map represented by any integer mixed-matrix lift of \(x\). For every pair \(i,j\), compute the integer
\(b(X\chi_i,\chi_j)\) modulo \(2^{\kappa-1}\).
Let \(n_{ij}\) be the centered representative of its negative in
\((-2^{\kappa-2},2^{\kappa-2}]\), and define the unique rational linear map \(p\) by
\[
 b(p\chi_i,\chi_j)=n_{ij}\quad\text{for every }i,j.
 \tag{4}
\]
The \(\chi_i\) form a rational basis, so this is an exact rational linear system.

Retain \(p\) only after testing
\(p^2=p=p^\dagger\) and \(pJ^\#\subseteq J\).
These finite tests do not depend on quantum correctness. If \(x\) is the class of \(-p_0\) for a genuine Boolean projection, then
\[
 |b(p_0\chi_i,\chi_j)|
 \leq\|\chi_i\|\|\chi_j\|\leq R<2^{\kappa-2},
\]
so centered lifting gives exactly \(p=p_0\).

Refine the retained projections by their Boolean intersections and differences, as proved in the classical chapter, to obtain pairwise orthogonal nonzero projections. Return the corresponding lattices \(pJ^\#\), each in an actual HNF basis and in a deterministic order. The output consists of valid unimodular summands on **every** run. When the group generators are correct, the retained projections generate the entire Boolean algebra and refinement gives all its atoms, hence all indecomposable unimodular summands.

This proves a uniform circuit with cost
\(\mathcal N(r,R)\operatorname{poly}(\beta)\),
always-valid output, and completeness probability at least \(3/4\).
Lists and intermediate operations can be padded to fixed lengths. The parameters depend on \(r,R,\beta\), while the actual Gram and dual vectors are circuit inputs. Matrix inversion, lattice containment and HNF have polynomial written-bit cost.

To raise completeness to \(1-\epsilon\), repeat independently
\[
 a=\left\lceil\tfrac12\log(1/\epsilon)\right\rceil
 \tag{5}
\]
times and choose a list with the largest number of members. Each output member is a sum of a nonempty set of Boolean atoms, and different members use disjoint sets. Thus no list has more members than the full atom list, and equality forces the full list itself. The chance that every run is incomplete is at most \(4^{-a}\leq\epsilon\). This amplification does not require recognizing a correct quantum group output.

## 3. A rational coset embedded in an integral lattice

Let \(\Lambda'\) be an integral lattice with bilinear form \(b\). Suppose
\(x_0\in\Lambda'^\#\), and choose a rational \(\vartheta>0\) with
\(b(x_0,x_0)+\vartheta\in\mathbb Z\).
Extend the rational space by an orthogonal vector \(e_0\) of squared norm \(\vartheta\), and define
\[
 J=\Lambda'\oplus\mathbb Z(x_0+e_0).
 \tag{6}
\]
The displayed direct sum is an abelian-group statement. In the actual basis consisting of a basis of \(\Lambda'\) followed by \(x_0+e_0\), the Gram is integral: its mixed entries are \(b(y,x_0)\in\mathbb Z\), and the last diagonal is integral by choice of \(\vartheta\).

The map \(x\mapsto x+e_0\) identifies
\[
 \{x\in x_0+\Lambda':\|x\|^2=1-\vartheta\}
 \quad\text{with the unit vectors in }x_0+e_0+\Lambda'.
 \tag{7}
\]
This is a fixed coset inside \(J\); not every unit vector of \(J\) is asserted to have vertical coordinate one.

Short dual advice is transported explicitly. Suppose \(\chi_i\in\Lambda'^\#\) are independent. Put \(\chi_0=e_0/\vartheta\), choose an integer \(a_i\) nearest to \(b(\chi_i,x_0)\), and set
\[
 \chi_i'=\chi_i+(a_i-b(\chi_i,x_0))\chi_0.
 \tag{8}
\]
For \(y\in\Lambda'\) and \(a\in\mathbb Z\),
\[
 b(\chi_0,y+a(x_0+e_0))=a,\qquad
 b(\chi_i',y+a(x_0+e_0))=b(\chi_i,y)+aa_i.
\]
Thus these \(m+1\) vectors lie in \(J^\#\) and are independent. Orthogonality gives
\[
 \|\chi_0\|^2=1/\vartheta,\qquad
 \|\chi_i'\|^2\leq\|\chi_i\|^2+1/(4\vartheta).
 \tag{9}
\]
This is the full advice cost of the extra dimension.

## 4. Rounding a general target without changing the decoder's metric

Fix a rational error bound \(0<\epsilon\leq1/2\). Let \(\Lambda\) be an integral lattice of rank \(m\), with independent
\(\chi_i\in\Lambda^\#\) of lengths at most \(12m\), and let \(t\in\Lambda_{\mathbb Q}\) be rational. We seek a residual
\(z\in t+\Lambda\) with \(\|z\|<1/2\), in the original metric \(b\).
There is at most one: the difference of two such residuals is a lattice vector of length less than one, while every nonzero integral-lattice vector has squared norm at least one.

Reduce \(t\) modulo the submitted basis if desired; this leaves \(t+\Lambda\) unchanged and can keep its coordinates in \([0,1)\). Set
\[
 q=\lceil48m^{3/2}\rceil.
 \tag{10}
\]
This integer can be found by comparing integer squares, and is polynomial in \(m\). Apply exact nearest-plane rounding in the basis \(\chi_1/q,\ldots,\chi_m/q\). If \(\widetilde\chi_i\) are its unscaled Gram--Schmidt vectors, the resulting point
\(t'\in q^{-1}\sum_i\mathbb Z\chi_i\) satisfies
\[
 t-t'=q^{-1}\sum_i a_i\widetilde\chi_i,\quad |a_i|\leq1/2,
 \qquad
 \|t-t'\|\leq\frac{12m\sqrt m}{2q}\leq1/8.
 \tag{11}
\]
This follows directly from the orthogonal expansion and
\(\|\widetilde\chi_i\|\leq\|\chi_i\|\).
All dot products and nearest-integer choices are exact rational operations.

Define the actual sublattice
\[
 \Lambda'=\{y\in\Lambda:b(y,t')\in\mathbb Z\}.
 \tag{12}
\]
Since \(qt'\in\Lambda^\#\), the map \(y\mapsto b(y,t')\bmod\mathbb Z\) embeds \(\Lambda/\Lambda'\) in \(q^{-1}\mathbb Z/\mathbb Z\).
The quotient is cyclic of order dividing \(q\). Integer normal forms acquire its kernel basis and a vector \(v\in\Lambda\) whose residue generates it. Consequently the list
\[
 x_j=t'-jv,\qquad 0\leq j<q
 \tag{13}
\]
covers all cosets in \(t'+\Lambda\), allowing harmless repetitions if the quotient order is smaller than \(q\).

For every \(j\), \(x_j\in\Lambda'^\#\): its pairing with \(\Lambda'\) is integral by (12) and integrality of \(\Lambda\).
Also \(\Lambda^\#\subseteq\Lambda'^\#\), so the original advice vectors remain dual vectors of this smaller lattice.
Choose the unique
\(\vartheta_j\in[1/2,3/2)\) with
\(\|x_j\|^2+\vartheta_j\in\mathbb Z\), and form \(J_j\) by (6).
Formula (8) supplies a full dual frame of squared norms at most
\[
 \max\{2,144m^2+1/2\}\leq145m^2.
 \tag{14}
\]
Every auxiliary lattice is integral, has rank \(m+1\), and is given in an actual basis. Normal forms, the centers, the rational \(\vartheta_j\), Gram entries and transported dual coordinates have polynomial height in the original written input. The number \(q\) is polynomial; there is no quotient of unpriced cardinality.

## 5. The strict half-radius decoder

For each \(j<q\), run the summand circuit of §2 on \(J_j\), with
\(r=m+1\) and \(R=145m^2\), independently \(a\) times as in (5).
Inspect its rank-one summands. An actual generator of such a summand has squared norm one. Test both signs and retain it only if its vertical coefficient is exactly one, so it is \(x+e_0\) with \(x\in x_j+\Lambda'\). Compute
\[
 z=x+t-t',
 \tag{15}
\]
and return the first candidate whose original squared norm is strictly less than \(1/4\). If there is none, return “none”. All tests use exact rational arithmetic. Even a quantum failure cannot produce an invalid accepted residual: its actual membership and original norm are checked.

Suppose a true \(z\in t+\Lambda\) with \(\|z\|<1/2\) exists. Then
\(z_+=z+t'-t\in t'+\Lambda\) has length less than \(5/8\).
For some \(j\), it belongs to \(x_j+\Lambda'\).
Since \(x_j\in\Lambda'^\#\),
\(\|z_+\|^2-\|x_j\|^2\) is an integer. Thus
\(1-\|z_+\|^2\) differs from \(\vartheta_j\) by an integer.
But
\[
 39/64<1-\|z_+\|^2\leq1,
\]
and both quantities lie in \([1/2,3/2)\); they are equal.
Equation (7) makes \(z_++e_0\) a unit vector of \(J_j\).
Its span is an indecomposable rank-one unimodular summand, so each complete run returns it. The chance that all \(a\) runs for this particular \(j\) omit it is at most \(4^{-a}\leq\epsilon\).
No union bound over all \(q\) cosets is needed for recovering the unique desired residual; all their computational costs are still charged.

**Theorem 3.** Given an integral rank-\(m\) lattice, a full independent dual frame of lengths at most \(12m\), and a rational target \(t\), there is a uniform circuit that always returns either “none” or the unique residual \(z\in t+\Lambda\) of length strictly less than \(1/2\). If that residual exists it is returned with probability at least \(1-\epsilon\). Its size is
\[
 \mathcal N(m+1,145m^2)\operatorname{poly}(\beta,\log(1/\epsilon)),
 \tag{16}
\]
where \(\beta\) is the original written input height and the polynomial exponent is absolute. Equivalently the corresponding nearby lattice word is \(t-z\in\Lambda\).

The rational-target rounding and cyclic sublattice cover are part of the circuit. They neither scale the original decoding radius nor change the final norm test. The boundary \(\|z\|=1/2\) is intentionally excluded. This theorem is not the later closed radius-one list theorem.

Uniformity follows because dimensions, sample counts and repetition counts are fixed by the declared parameters. Targets and auxiliary lattice data enter as input registers; all loops are padded to their bounds. The advice is still supplied. The next task is to use the actual decoder coherently inside the dual-Gaussian step and then acquire the short dual frame from the original Gram, with its full width, normalization and bootstrap budget.

## Sources and exact scope

This chapter supplies a fresh exposition of complete primary §5.1--§5.3 and §6.1--§6.2, read in full for this draft. The parameter proof uses elementary bounds slightly different from the primary's numerical presentation, with the same constants and final interface. The integral embedding, transported advice, rational target rounding and complete coset list are proved above. The subgroup and Gaussian chapters remain separate frozen dependencies.

The primary is pinned at [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf); readable extraction SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. Historical reviewed private predecessor hashes are acea8d5fc7ad30fb91fa6b6b1597bbbc381332e3136e422962e3ba3b31692e36 ([classical](CLASSICAL_FOUNDATIONS.md)), e88134cd27787e01cc828d4094298b12ad30a3747e6e527c5a57b3c42b3a1fb1 ([Gaussian](GAUSSIAN_CLASS_STATE.md)) and 5175b98c2f739d6821896d3d1c7ddf14b8ec23636ab76dfbbba7f2d0229cc82e ([subgroup](SUBGROUP_RECOVERY.md)).

This is a working proof chapter. No mathematical program, experiment, test or build was used.

