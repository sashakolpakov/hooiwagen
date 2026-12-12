# The scalar extension has the same minimum in this fixture

Starting from the supplied degree-four CM field and its maximal quaternion order, the rank-six pure Gram G has determinant 1/2. Its rank-12 integral scalar extension 2G_K has determinant 16 and an isometric scalar action J satisfying J⁴=−I. Both determinant predictions were frozen before evaluation. The unimodular HNF and the integral left inverse certify that the written pure basis is saturated in the original order. Its two copies likewise form a saturated basis of the corresponding extension inside M⊕M. [Exact matrices and results](../../../../code/research-audits/cm-packet-audit/complexification/results.json) · [Frozen protocol](PROTOCOL.md)

The complete 2G_K-ball through two contains zero and 120 signed vectors, all of scaled energy two. The original pure lattice has minimum one and 18 signed minimizers. The frozen raw projections a=2u+S₀v and b=S₀v gave the following energies. Here S₀ denotes multiplication by s=√2 and (u,v) denotes a word in the integral basis 1,ζ of O_K over O_F.

| q(a) | q(b) | Extended words |
|---:|---:|---:|
| 0 | 0 | 1 |
| 0 | 4 | 18 |
| 2 | 2 | 84 |
| 4 | 0 | 18 |

Every word satisfied q(a)+q(b)=4q_K(u,v). The 36 distinct nonzero raw projections attained source energies two and four. None of the 18 source minima was among them. An independent reverse calculation used all 651 source vectors through energy four. Of 20,597 ordered pairs meeting the energy cut, 20,476 failed the integral parity tests and 121 reconstructed an extended word. The direct and reverse word sets agreed. The two exact LDL enumerations visited 645 and 1,153 nodes, respectively. The complete calculation took 0.100 seconds locally, with zero incomplete stages. [Replay](../../../../code/research-audits/cm-packet-audit/complexification/replay.py)

## A degree-four extraction consequence

The raw counts above follow the frozen rule. A separate algebraic observation explains how to recover a source shortest vector from every extended shortest vector in this degree. For any pure D-lattice U with self-adjoint scalar s and s²=2, the two projections in fact belong to sU. Dividing by s gives su+v and v in U. Their two squared energies sum to 2q_K(u,v). If both are nonzero, at least one has source energy at most q_K(u,v). If v=0, the extended word equals u. If su+v=0, then v=−su and the extended word equals (1−sζ)u=−ζ²u, so u again has exactly the extended energy. Since the integral source U embeds as the first summand in the extension, this proves equality of the two unscaled minima in the present degree. For the observed shell, the 84 mixed words therefore give a source minimum after division by s, and the 36 remaining words give u. This deduction uses the exact degree-four identities s²=2 and sζ=1+ζ². It is separate from the measured raw-projection counts.

The frozen manifest SHA-256 is `884883b89e84571086a34b5c7635d5fc3425aeb3e0232b4d5a1db1aa074326c3`. To reproduce, copy the folder to a new sibling directory, omit `results.json` in the copy, and run `python3 -B replay.py --run` with python-flint. The source hashes and dependency paths are verified before evaluation. This single supplied-order calculation concerns neither the large-degree minimum-6/minimum-22 families nor their hidden-frame algorithms. [Manifest](../../../../code/research-audits/cm-packet-audit/complexification/manifest.json)
