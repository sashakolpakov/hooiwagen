# Rounded tensor certificate for the dense quartic graph

The fixed n=4,Q=4 graph has exact minimum six. This follows by composing
saved data with an energy congruence, without rerunning an optimizer.
Every earlier cap-five failure remains unchanged.

The original Gram has energy content two, so q<=5 implies q<=4.
The [saved diagnostic](mixed-tensor-pointwise-diagnostic/PROTOCOL.md)
has exact normalized orthogonal-product constant 1/512. Its score is
625/512 at five, but only 1/2 at four.

In the verified integral unimodular E-chart, E=Q(zeta_8), put

    r=zeta-zeta^3=sqrt(2),
    w=1+zeta+zeta^2+zeta^3=2/(1-zeta),
    alpha=4-2r.

The chart metric is exactly

    h=alpha*|z1|^2+2*|w*z2-z1|^2.                    (1)

Its entries are H11=6-2r, H12=-2+2zeta+2zeta^2+2zeta^3,
H22=8+4r. Define P=Norm_rel(z1*(w*z2-z1)). This is Gaussian-integral
and primitive since P(1,0)=1. Because Norm_rel(w)=2+2i, it is precisely
the Gaussian-normalized polynomial in the diagnostic.

At each relative embedding,

    h^2-8*alpha*|z1*(w*z2-z1)|^2
      =(alpha*|z1|^2-2*|w*z2-z1|^2)^2.

Both embeddings of alpha are positive and Norm_F(alpha)=8. Tensoring
this local SOS inequality and applying AM--GM gives |P|^2<=q^4/512.
At q<=4, Gaussian integrality forces P=0. Thus all candidates lie on
z1=0 or w*z2-z1=0.

The first child has saturated generator (0,1), scalar metric 8+4r,
coefficient Gram diagonal 8/off-diagonal 0,±4, and energy grid 8. Its
basis vector of energy 8 proves minimum 8; its determinant is 1024.
The second child has saturated generator (w,1), since its second
coordinate is a unit. As |w|^2=4+2r, its scalar metric is
alpha*|w|^2=8, so its minimum is 8 and determinant is 4096.

Both children exclude nonzero energy through 4. The original graph
therefore excludes energy through 5. The first column of the verified
normalization transport is (-1,1,1,0,1,0,0,0), of original energy 6.
This proves the exact minimum and supplies a shortest witness.

The diagnostic's single run took 3.367339 seconds; its source/input
hashes remain unchanged, and all its written-cap-five tests remain FAIL.
Results SHA256:
`23628d29e606fab5f6e613422e78bd29050c4dc59db1dffe67c6fc4295159c4a`.
The rounded certificate is a subsequent exact composition, not a retuned
benchmark. The separate [exact verification record](../../../code/research-audits/global-unconditional-audit-2026-12-06/energy_rounded_graph_verification.json)
now certifies these identities, both saturated children, and minimum six in
0.137550 seconds. Its [source](../../../code/research-audits/global-unconditional-audit-2026-12-06/verify_energy_rounded_graph.py) was reviewed
independently without rerunning it. The duplicate producer/checker drafts
under rounded-pointwise-graph-certificate were stopped before execution.

This is a concrete successful use of mixed tensoring, Gaussian value
normalization, local SOS and an energy congruence. It supplies no uniform
capture theorem for arbitrary inputs.
