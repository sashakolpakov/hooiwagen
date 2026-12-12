# Refinement of the dyadic tag at fixed Hermitian norm

At degrees 8 and 16, all 240 prescribed pair comparisons gave the valuation predicted by the local formula. Each of the 16 words per degree had the same full Hermitian norm. Their tag residues all separated by precision π²⁷ in degree 8 and π³⁵ in degree 16. Quotienting the residues by multiplication by every global root of unity left every count unchanged. [Frozen cases and checks](../../../../code/research-audits/sparse-prime-charts/local-tag-refinement/protocol.json) · [Per-precision results](../../../../code/research-audits/sparse-prime-charts/local-tag-refinement/results.json)

Let x=ζ₂ₙ, π=1−x, τx=−x and jx=x⁻¹. Set t=x−x⁻¹, H=Fix(j,τ), λ=−t²=2−x²−x⁻². With vπ(π)=1 we have vπ(2)=n, vπ(t)=2 and vπ(λ)=4. The degree-four extension K/H is totally ramified at two, so λ is a uniformizer of H. The panel uses every c=∑ᵢ₌₁⁴ bᵢλⁱ for bᵢ∈{0,1}; it includes zero and all four choices of first nonzero position. With w=1+cx and u=w/j(w), write h_c=c/(1−c²). Direct conjugation gives

    v(c) = u/τ(u) = (1+t h_c)/(1−t h_c).
    h_c−h_d = (c−d)(1+cd)/((1−c²)(1−d²)).
    v(c)−v(d) = 2t(h_c−h_d)/((1−t h_c)(1−t h_d)).

Every displayed denominator and 1+cd is a unit at two. Thus vπ(v(c)−v(d))=n+2+4v_H(c−d). This says exactly when a pair collides in a finite residue ring, with strict separation starting one digit beyond the valuation.

| Degree | Pair valuations vπ, with multiplicities | Number of tags modulo 2R, 4R, 8R | Absolute norm of each word |
|---:|---|---|---:|
| 8 | 14 × 64, 18 × 32, 22 × 16, 26 × 8 | 1, 2, 8 | 49 |
| 16 | 22 × 64, 26 × 32, 30 × 16, 34 × 8 | 1, 8, 16 | 2,209 |

The printed primary tags are r_c=z_c/τ(z_c) for z_c=f u and f=1+x−x²=x(1−t). The full Hermitian norm equals F=z_c j(z_c)=f j(f)=1−t²=1+λ as an actual field element for every c. Since τF=F and F is a fixed dyadic unit, the mixed tag used for folded values is y_c=z_c j(τz_c)=F r_c. Multiplying all tags by F preserves all the reported valuations, residue counts, and identifications by roots of unity. The relative τ-norm and Hermitian norm of y_c are both F²; those of r_c are both one. The absolute norms in the table are for z_c.

For precision πᵏ, the full low-digit count in this panel is 2 to the power #{j∈{1,2,3,4}: n+2+4j<k}. The program computes digits by successive division by π in the rational power basis. It independently takes valuations from the Taylor polynomial at x=1−π and checks ordinary coefficient residues at moduli 2,4,8 using odd-denominator inversion. It also computes absolute norms by resultants. All 32 words, 240 unordered within-degree pairs, and every prespecified precision completed in 1.48 seconds with python-flint 0.9.0. The protocol SHA-256 before evaluation was e0bbf89f457e12a538aa73058409e5abd8b9e17817f9cc962a07bb47391cd9be. Reproduce with `python -B replay.py`. [Source](../../../../code/research-audits/sparse-prime-charts/local-tag-refinement/replay.py)

These checks concern local phase ambiguity at fixed norm. A global rational field expression z_c can have denominators at odd primes. The experiment does not certify membership in one common prescribed ideal, simultaneous global realization of a chosen collection of local conditions, or shortestness of these words. Separate large-degree fixtures certify the actual shortest shells of particular fractional ideals. [Large-degree examples](../EXCEPTIONAL_MINIMA.md)
