"""Fixture construction only. Parameters never appear in solver records."""
import sympy as sp
import field as f
def build():
    r=f.sub(f.E[1],f.E[3]);alpha=f.add(f.O,r);g=f.add(f.elem(3),r);q=2**60
    h=[[f.scale(g,q),f.scale(f.mul(g,alpha),-q)],
       [f.scale(f.mul(g,alpha),-q),f.mul(g,f.add(f.scale(f.mul(alpha,alpha),q),f.O))]]
    cases=[dict(id='non_gaussian_local_cubic',gram=f.fr(f.gram_from_h(h)),action=f.fr(f.action()),cap=2**22),
           dict(id='isotropic_complete_bank_decline',gram=f.fr(sp.eye(8)),action=f.fr(f.action()),cap=2)]
    return f.encode(dict(cases=cases,bank=['x^2*y','x*y^2']))
