"""Replay the retained signed rank-256 benchmark outputs without workspace files."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import tarfile
import time

HERE = Path(__file__).resolve().parent
# SHA-256 of the complete deterministic fixture archive.
ARCHIVE = "2eb2331efe0f4f8355eaa9bed072c57f2d9fb2241a008e291613ed5fed11ab88"
N = 256

def sha(blob):
    return hashlib.sha256(blob).hexdigest()

def require(test, message):
    if not test:
        raise ValueError(message)

def norm(row):
    return sum(v*v for v in row)

def dot(left, right):
    return sum(x*y for x, y in zip(left, right))

def organizer(spec):
    p, root = int(spec['p'], 16), int(spec['r'], 16)
    m, seed = spec['conductor'], spec['seed']
    col = [p] + [-pow(root,i,p) % p for i in range(1,N)]
    phi = [1]+[0]*(N-1)+[1] if m==512 else [1]*(N+1)
    require(root != 1 and sum(a*pow(root,i,p) for i,a in enumerate(phi))%p==0, 'organizer root')
    def wire(a):
        return '['+' '.join(map(str,a))+']\n'
    rows = [wire([v]+[int(i==j) for j in range(1,N)]) for i,v in enumerate(col)]
    text = '['+''.join(rows)+']\n'+f'{N} {m} {seed}\n'+wire(phi)
    require(sha(text.encode())==spec['official'],'literal organizer HNF')
    return p,root,col

def member(w, ideal):
    p,r,col=ideal
    require(len(w)==N and all(type(t) is int for t in w),'integer word size')
    a,rem=divmod(w[0]-dot(w[1:],col[1:]),p)
    h=0
    for x in reversed(w):
        h=(h*r+x)%p
    require(rem==0 and h==0,'original membership')
    return a

def lift(c, columns):
    require(len(c)==112 and all(type(t) is int for t in c),'signed 112-row coefficients')
    return [dot(c,v) for v in columns]

def origin(w,j):
    v=w+[0]
    return [v[(j+i+1)%257]-v[j] for i in range(256)]

def orbit_min(w):
    s=sum(w)
    return min(norm(w)-2*x*s+257*x*x for x in set(w+[0]))

def nearest_tail(tail, rows, gs):
    # Nearest plane on the first 32 physical rows with rational orthogonal coordinates.
    z=[0]*32+tail
    y=lift(z,zip(*rows))
    for j in reversed(range(32)):
        g,squared=gs[j]
        z[j]=round(-dot(y,g)/squared)
        y=[a+z[j]*b for a,b in zip(y,rows[j])]
    return z

def orthogonal(head):
    answer=[]
    for w in head:
        u=list(map(Fraction,w))
        for g,q in answer:
            m=dot(w,g)/q
            u=[a-m*b for a,b in zip(u,g)]
        q=norm(u)
        require(q>0,'independent head')
        answer.append((u,q))
    return answer

def prices(arm, read, frames, inputs):
    key=arm['fixture']; ideal=inputs[key]
    rows,cols=frames[arm['frame']]
    layout={}
    for name,rec in arm['channels'].items():
        w=lift(rec['coeff'],cols)
        require(rec['q']==norm(w)>0 and w==rec['word'],'saved channel lift')
        member(w,ideal)
        v=dict(raw=norm(w))
        if 'orientations' in arm:
            h=arm['orientations'][name]
            original=lift(h['coeff'],cols); best=origin(original,h['origin']);member(best,ideal)
            require(original==h['returned'] and norm(original)==h['raw_q'],'signed source of orbit minimum')
            require(best==h['signed'] and norm(best)==orbit_min(original)==h['q'],'257 orientations')
            v.update(orbit_min=norm(best),raw_of_orbit_winner=norm(original),origin=h['origin'])
        layout[name]=v
    logs=read(arm['native_log'])
    require(sha(logs)==Path(arm['native_log']).stem,'native log identity')
    events=[]; times=[]; clock=0
    for line in logs.decode().splitlines():
        tag,*vals=line.split()
        if tag=='stage':
            t=float(vals[-1])
            times.extend((clock,t) for _ in range(len(events)-len(times)));clock=t
        else:
            require(tag in ('full','lift'),'native event')
            w=lift(list(map(int,vals)),cols); member(w,ideal)
            events.append((norm(w),orbit_min(w) if 'orientations' in arm else norm(w)))
    times.extend((clock,arm['native_cpu']) for _ in range(len(events)-len(times)))
    require(len(events)==arm['counts']['intermediate'],'all native intermediate emissions')
    require(min(v[0] for v in events)==layout['intermediate']['raw'],'intermediate channel minimum')
    if 'orientations' in arm:
        require(min(v[1] for v in events)==layout['intermediate']['orbit_min'],'intermediate orbit minimum')
    q=min(v.get('orbit_min',v['raw']) for v in layout.values())
    where=next((i for i,v in enumerate(events) if v[1]==q),None)
    bracket=times[where] if where is not None else None
    if 'brackets' in arm:
        require(list(bracket)==arm['brackets'],'published cold deep emission bracket')
    prep=sum(t for _,t in arm['formation'])
    parent=arm.get('observer_parent_cpu',arm['setup_cpu']+arm['readout_cpu'])
    require(abs(prep+arm['native_cpu']+parent-arm['required_cpu'])<1e-7,'charged component sum')
    require(q**128<256**256*ideal[0],'original Approx threshold')
    return dict(fixture=key,arm=arm['arm'],mode=arm['mode'],native_exit=arm['status'],terminal_count=arm['counts'].get('terminal',0),
                channels=layout,intermediates_checked=len(events),best=q,preparation_cpu=prep,packet_cpu=arm['setup_cpu'],
                native_cpu=arm['native_cpu'],readout_cpu=arm['readout_cpu'],observer_parent_cpu=arm.get('observer_parent_cpu'),
                required_cpu=arm['required_cpu'],first_best_native_interval=bracket)

def paired(a,read,frames,inputs,cases):
    case=next(c for c in cases if c['fixture']==a['fixture'] and c['arm']=='deep')
    require(a['reemit']['db']==case['db'] and a['frame']==a['reemit']['basis']==case['frame']
            and a['reemit']['packet']==case['packet'],'full bank and packet digest links')
    rows,cols=frames[a['frame']]; head=rows[:112]; gs=orthogonal(head[:32])
    tri=json.loads(read(a['triangle']))
    require(len(tri)==112 and all(len(x)==40 for x in tri),'pricing triangle')
    methods={}
    for method,item in a['methods'].items():
        r=item['record'];g=item['report'];sgn=r['sign']
        require(0<=r['i']<r['j']<65536 and sgn in (-1,1) and g['recipes']==65536*65535 and g['guard']==0,'pair indices and scope')
        cs=[nearest_tail(t,head,gs) for t in item['two_tail_rows']]
        plain=[a+sgn*b for a,b in zip(*cs)]
        changes=[0]*40
        if method=='greedy':
            unit=g['unit']
            rnd=lambda x: (2*x+unit)//(2*unit)
            vectors=[[rnd(dot(z,v)) for v in zip(*tri)] for z in cs]
            rr=[x+sgn*y for x,y in zip(*vectors)]
            for j in reversed(range(40)):
                den=rnd(tri[j][j]);require(den>0,'quantized pivot')
                changes[j]=-((2*rr[j]+den)//(2*den))
                for k in range(j+1):
                    rr[k]+=changes[j]*rnd(tri[j][k])
        require(changes==r['correction'] and sum(map(abs,changes))<=128,'all 40 correction decisions')
        c=[v+(changes[j] if j<40 else 0) for j,v in enumerate(plain)]
        w=lift(c,cols);h=member(w,inputs[a['fixture']])
        require(w==r['word'] and c==r['coeff'] and str(h)==r['first_hnf_coefficient'] and norm(w)==r['q']==g['best'],'physical signed pair')
        methods[method]=dict(source_positions=[r['i'],r['j']],sign=sgn,uncorrected=norm(lift(plain,cols)),q=norm(w),correction_l1=sum(map(abs,changes)),
                             producer_recipes=g['recipes'],producer_screened=g['screened'],producer_hits=g['hits'],
                             gpu_seconds=g['gpu'],host_parent_cpu=g['parent_cpu'],host_dispatch_cpu=g['dispatch_cpu'],dispatch_wall=g['dispatch_wall'])
    return dict(fixture=a['fixture'],reemit=a['reemit'],methods=methods)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--determinants',action='store_true',help='check that every full frame has determinant of magnitude P (python-flint)')
    args=ap.parse_args();start=time.process_time()
    path=HERE/'fixtures.tar.gz';require(sha(path.read_bytes())==ARCHIVE,'fixture archive digest')
    with tarfile.open(path,'r:gz') as tar:
        read=lambda name:tar.extractfile(name).read()
        m=json.loads(read('records.json'))
        ideals={k:organizer(z) for k,z in m['inputs'].items()};frames={}
        for a in m['cases']:
            h=a['frame'];ideal=ideals[a['fixture']]
            if h in frames:continue
            b=read('frames/'+h+'.json.gz');require(sha(b)==h,'recorded full frame SHA-256')
            rows=json.loads(gzip.decompress(b));require(len(rows)==N,'frame rows')
            for w in rows:member(w,ideal)
            if args.determinants:
                from flint import fmpz_mat
                require(abs(int(fmpz_mat(rows).det()))==ideal[0],'full determinant')
            frames[h]=rows,list(zip(*rows[:112]))
        results=[prices(c,read,frames,ideals) for c in m['cases']]
        pairs=[paired(a,read,frames,ideals,m['cases']) for a in m['pairs']]
        smith=m['smith'];sw=smith['word'];member(sw,ideals['257-0'])
        require(sha(read('smith/organizer-row.html'))==smith['snapshot']['serialized_row_sha256'] and smith['snapshot']['title']=='8 seconds', 'independent standings snapshot')
        require(len({tuple(origin(sw,j)) for j in range(257)})==257,'Smith orbit')
        for j in range(257):member(origin(sw,j),ideals['257-0'])
        require(min(norm(origin(sw,j)) for j in range(257))==552357480 and norm(sw)==553118577
                and "title='8 seconds'" in smith['organizer_row'] and '<td>256</td><td>257</td><td>0</td>' in smith['organizer_row'],'organizer comparator')
        gw=m['gauraha']['word']; member(gw,ideals['512-0']);require(norm(gw)==601161490,'conductor-512 public comparator')
        print(json.dumps(dict(archive=ARCHIVE,full_frames=len(frames),organizers=len(ideals),determinants=args.determinants,
                    cpu=time.process_time()-start,cases=results,pairs=pairs,smith=dict(raw=norm(sw),best_oriented=orbit_min(sw),organizer_seconds=8),
                    gauraha=dict(raw=norm(gw))),indent=2))
if __name__=='__main__':main()
