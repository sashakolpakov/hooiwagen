"""Frozen tests of recognition and of the independently specified mixed shell."""
import ast, hashlib, itertools, json, subprocess, time
from collections import Counter
from pathlib import Path
D=Path(__file__).resolve().parent
R=Path('/Users/sasha/morerumor'); native=R/'experiments/dyadic_winding_reconstruction.gp'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()

def run(inputs):
    s=native.read_text()
    assert s.count('if(A<4*B || B<=0,next);')==1
    s=s.replace('if(A<4*B || B<=0,next);','if(A<3*B || B<=0,next);')
    # Load the identical definitions and do not launch the old fixture suite.
    source=s.split('iferr(run(),err,')[0]
    probe=r'''
test(m,A,B,a)={
 my(S=wind_shift(m),Id=matid(m),B0=Id,XX=S^a,U=S^2);
 for(j=1,m-1,B0[j+1,j]=1+j%4);
 my(F=A*Id+B*(XX+XX~),G=B0~*(3*Id+U+U~)*F*B0,J=B0^-1*S*B0);
 if(denominator(G)!=1 || J~*G*J!=G,error("invalid supplied Gram"));
 my(result=recover(G,J),out=result[1],same=1);
 for(j=1,#out,my(v=out[j],W=S^v[1]);if(v[2]*Id+v[3]*(W+W~)!=F,same=0));
 print([out,result[2],m/2,result[3],result[4],same]);
};
'''
    rows=[]
    for m,A,B,a in inputs:
        start=time.monotonic()
        try:
            p=subprocess.run(['gp','-q','-f','-s','256000000'],input=source+probe+f'iferr(test({m},{A},{B},{a}),E,print(Str(E)));quit(0);\n',capture_output=True,text=True,timeout=30)
            out,Dnorm,attempts,scalar,rat,same=ast.literal_eval(p.stdout.strip())
            row={'case':[m,A,B,a],'D':Dnorm,'D_bits':Dnorm.bit_length(),'A_bits':A.bit_length(),'B_bits':abs(B).bit_length(),'triples':out,'tested':attempts,'scalar':scalar,'rational':rat,'accepted':len(out),'exact_field_operator':bool(same),'status':'pass' if len(out)==1 and same and not p.stderr else 'failure','stderr':p.stderr}
        except (ValueError,SyntaxError,subprocess.TimeoutExpired) as e:
            row={'case':[m,A,B,a],'status':'error','diagnostic':str(e)}
        rows.append(dict(**row,seconds=time.monotonic()-start))
    return rows

def boundary():
    start=time.monotonic(); n=16; paths=0; visited=0; admissible=0; values=Counter(); hits={}
    def sparse(i,remaining,w):
        nonlocal paths,visited,admissible
        visited+=1
        if i<n:
            for v in (-2,-1,0,1,2):
                if v*v<=remaining:sparse(i+1,remaining-v*v,w+(v,))
            return
        paths+=1
        if sum(w[::2])%2 or sum(w[1::2])%2:return
        admissible+=1
        q0=4-remaining
        grade=3*q0+2*(sum(w[j-1]*w[j] for j in range(1,n))-w[-1]*w[0]);values[grade]+=1
        if grade and grade<=6:hits[w]=grade
    # All nonzero q<=6 have ordinary q0<6 since min eig(3+S+S*)>1.
    # Native D8 parity holds separately on each half, so q0 is even.
    sparse(0,4,())
    gp=r'''
step(n)=matrix(n,n,i,j,(i==j+1)-(i==1&&j==n));
full()={
 my(n=16,S=step(n),C=matid(n)-S^2,H=3*matid(n)+S+S~,G=C~*H*C);
 if(abs(matdet(C))!=4,error("wrong physical index"));
 my(z=qfminim(G),out=List());for(j=1,matsize(z[3])[2],my(v=C*z[3][,j]);listput(out,Vec(v));listput(out,Vec(-v)));
 print([z[2],z[1],Vec(out)]);
};
iferr(full(),e,print(Str(e));quit(1));quit(0);
'''
    proc=subprocess.run(['gp','-q','-f'],input=gp,capture_output=True,text=True,timeout=15)
    mu,total,vectors=ast.literal_eval(proc.stdout);shell={w for w,v in hits.items() if v==min(hits.values())}
    assert proc.returncode==0 and not proc.stderr and mu==min(hits.values()) and len(shell)==total and shell==set(map(tuple,vectors))
    even={w for w in shell if not any(w[1::2])}; odd={w for w in shell if not any(w[::2])}
    mixed=shell-even-odd;partners=Counter(w[::2] for w in mixed);hist=Counter(partners.get(w[::2],0) for w in even)
    witness=(-1,1,-1,1)+(0,)*12
    return {'minimum':mu,'shell_size':len(shell),'pure_even':len(even),'pure_odd':len(odd),'mixed':len(mixed),'mixed_witness_present':witness in mixed,'hist_partner_count_per_even_child_root':dict(hist),'complete_gp_shell_matches':True,'q0_le_4_physical_vectors':paths,'recursion_prefixes':visited,'admissible_including_zero':admissible,'energy_histograms':dict(values),'seconds':time.monotonic()-start}

if __name__=='__main__':
    meta=json.loads((D/'protocol.json').read_text())
    assert sha(native)==meta['native_sha256'] and sha(Path(__file__).resolve())==meta['source_sha256']
    answers=run(meta['cases'])
    try:case=boundary()
    except Exception as e:case={'status':'failure','diagnostic':repr(e)}
    print(json.dumps({'protocol_sha256':sha(D/'protocol.json'),'recognition':answers,'boundary_shell':case},indent=2))
