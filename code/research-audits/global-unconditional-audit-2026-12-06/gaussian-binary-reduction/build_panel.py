"""Fixture arithmetic only: no reduction, shortest-vector search, or screening."""
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
from solver import enc, realify, eye, mm, transpose, inverse_det, J0

HERE=Path(__file__).resolve().parent

def hc(name,a,b,c,**extra):
    return dict(id=name,kind="hermitian",a=str(a),b=str(b),c=[str(x) for x in c],**extra)
def graph(name,a,b,q,**extra):
    return hc(name,1+a*a+b*b,q*q,(q*a,-q*b),provenance=dict(graph_h=[a,b],graph_modulus=q),**extra)
def hashed(bits,label):
    tag="gaussian-binary-reduction-v1:"+str(bits)+":"+label+":"
    raw=b"".join(hashlib.sha256((tag+str(i)).encode()).digest() for i in range((bits+255)//256))
    return int.from_bytes(raw,"big")&((1<<bits)-1)
def dense_transport(t):
    lower=eye(4);upper=eye(4)
    for i in range(4):
        for j in range(4):
            if i>j:lower[i][j]=F(t+2*i+j+1)
            if i<j:upper[i][j]=F(t+3*i+j+2)
    return mm(lower,upper)
def marked(name,h,t,**extra):
    v=dense_transport(t);vi,det=inverse_det(v);assert det==1
    g0=realify(h);g=mm(transpose(v),mm(g0,v));j=mm(vi,mm(J0,v))
    assert all(x.denominator==1 for row in j for x in row)
    return dict(id=name,kind="marked",G=enc(g),J=[[int(x) for x in row] for row in j],provenance=dict(source_hermitian=enc(h),transport=enc(v),transport_parameter=t),**extra)

def build():
    rational=(F(7,3),F(11,5),(F(2,7),F(3,11)))
    boundary=(F(4),F(3),(F(2),F(2)))
    panel=[hc("identity",1,1,(0,0),independent_box=True),
           hc("closed_boundary_ties",*boundary,independent_box=True),
           hc("coupled_rational",*rational,independent_box=True),
           graph("graph_1_plus_4i_q16",1,4,16,independent_box=True),
           graph("graph_2_plus_3i_q13",2,3,13,independent_box=True)]
    for bits in (64,256,1024):
        q=(1<<bits)-189
        vals=[(hashed(bits,s)+q//2)%q-q//2 for s in ("real","imag")]
        panel.append(graph("unscreened_graph_"+str(bits),*vals,q,hash_bits=bits))
    scale=1<<192;tr=(1<<512)+1;ti=(1<<511)-1;den=(1<<127)+1
    a,b,c=rational;aa=a*scale*scale;cc=(c[0]+aa*tr,c[1]+aa*ti)
    bb=b/F(scale*scale)+2*(c[0]*tr+c[1]*ti)+aa*(tr*tr+ti*ti)
    high=(aa/den,bb/den,(cc[0]/den,cc[1]/den))
    panel.append(hc("high_rational_dilation_shear",*high,provenance=dict(base=enc(rational),dilation_bits=192,shear=[tr,ti],scalar_denominator=den)))
    panel.extend([marked("marked_dense_boundary",boundary,2),
                  marked("marked_dense_rational_128",rational,(1<<128)+51),
                  marked("marked_dense_high_metric",high,3)])
    panel.append(hc("reject_indefinite",1,1,(2,0),expected_status="rejected"))
    bad=marked("reject_bad_marking",rational,2,expected_status="rejected");bad["J"][0][0]+=1;panel.append(bad)
    panel.append(hc("zero_work_incumbent",*rational,work_limit=0,expected_status="incomplete"))
    for case in panel:case.setdefault("expected_status","complete")
    return dict(protocol="gaussian-binary-reduction-v1",cases=panel)

if __name__=="__main__":
    with (HERE/"panel.json").open("x") as f:json.dump(build(),f,indent=2);f.write("\n")
