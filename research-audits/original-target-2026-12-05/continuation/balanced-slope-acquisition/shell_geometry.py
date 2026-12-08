"""Post hoc summarization of independently enumerated shells. Never used by selection."""
from pathlib import Path
import json
from run import P,read,save,rotate,ev,det
def shortest_arc(v):
    n=len(v)
    if not any(v):return 0
    return min(1+max(i for i,a in enumerate(rotate(v,j)) if a) for j in range(n))

def main():
    result=[]
    for c in read(P/'inputs.json'):
        truth=read(P/'truth'/(c['id']+'.json'));n=c['n'];t=c['t']
        if 'minima' not in truth:
            result.append({'id':c['id'],'censored':True});continue
        left={tuple(v) for v in truth['minima']};orbits=[]
        while left:
            w=min(left);orb={rotate(w[:n],j)+rotate(w[n:],j) for j in range(2*n)}
            assert len(orb)==2*n and orb<=left;left-=orb
            h=None
            for z in orb:
                for j,(a,b,_) in enumerate(c['planar_gauss_bases']):
                    pair=ev(z[:n],t),ev(rotate(z[n:],-j),t);D=det(a,b)
                    v,r=divmod(det(pair,b),D);u,s=divmod(det(a,pair),D);assert r==s==0
                    v=max(abs(u),abs(v));h=v if h is None else min(h,v)
            arcs=(shortest_arc(w[:n]),shortest_arc(w[n:]))
            orbits.append({'shortest_contiguous_arc_in_either_track':arcs,
                           'both_fit_separate_half_windows':max(arcs)<=n//2,
                           'minimum_frozen_gauss_height_in_orbit':h})
            if max(arcs)<=n//2:assert h<=4
        result.append({'id':c['id'],'orbits':orbits})
    save(P/'posthoc-shell-geometry.json',result)
if __name__=='__main__':main()
