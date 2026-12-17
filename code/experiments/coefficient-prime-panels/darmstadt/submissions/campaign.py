"""Import the team's frozen organizer queue with the listed entrants' credits."""
import json
import gzip
from verification import digest, parse_vector, vector_text


def read(path):
    return json.loads(path.read_bytes())


def queue_documents(folder):
    queue = folder/'manual-queue.json'
    listings = {(d['track'],d['position']):d for d in read(folder/'priced.json')}
    snapshots = read(folder/'snapshots.json')
    for row in read(queue):
        n,index,seed = row['key']
        key = f'{n}-{index}-{seed}'
        fixture = next((p for p in (folder/'originals'/f'{key}.hnf.gz',folder/f'{key}.hnf') if p.is_file()), None)
        if not fixture or len(row['word']) != n:
            raise ValueError(f'missing or inconsistent input for {key}')
        recipe = row['source']
        refs = [(t,p) for t,p in zip(recipe,recipe[1:]) if isinstance(t,str) and type(p)==int and (t,p) in listings]
        if not refs:
            raise ValueError(f'unrecognized source recipe {recipe}')
        donors = [listings[ref] for ref in refs]
        if any((d['rank'],d['conductor'],d['seed'])!=(n,index,seed) for d in donors):
            raise ValueError(f'wrong source posting for {key}')
        names = '; '.join(dict.fromkeys(d['contestant'] for d in donors))
        snap = snapshots[row['track']]
        doc = dict(index=index,seed=seed,word=row['word'],q=row['q'],hnf=str(fixture.resolve()),
                   hnf_sha=row['independent_input'],source=str(queue.resolve()),
                   method=f"Public-vector transformation: {json.dumps(recipe)}",
                   disposition='research',ideal_use='yes',attribution=f"Public source: {names}. Transformation: Hooiwagen.",
                   link=donors[0]['solution'],review_hall=row['track'],observed=snap['saved_utc'],
                   note='Offline review queue. Original postings: '+', '.join(d['solution'] for d in donors)
                        +f". Organizer hall snapshot SHA-256 {snap['sha256']}.")
        yield doc,folder,str(queue)


def snapshot(folder):
    snapshots = read(folder/'snapshots.json')
    for track,name in (('Approx','alpha.html'),('SVP','hall.html')):
        if digest((folder/name).read_bytes()) != snapshots[track]['sha256']:
            raise ValueError(f'{track} hall bytes differ from dated source hash')
    rows = []
    for d in read(folder/'priced.json'):
        path = folder/'public-vectors'/f"{d['track']}-{d['position']}.gz"
        payload = gzip.decompress(path.read_bytes())
        word = parse_vector(payload.decode())
        if (digest(payload) != d['payload_sha256'] or word != d['word'] or len(word)!=d['rank']
                or sum(x*x for x in word)!=d['raw_q']):
            raise ValueError(f'published vector mismatch at {path.name}')
        row = {k:d[k] for k in ('track','position','rank','conductor','seed','contestant','submitted',
                                'structure','score','solution','raw_q','payload_sha256')}
        row['payload'] = payload.decode()
        rows.append(row)
    return dict(halls=snapshots,postings=rows)


def posting_events(rows, snapshot):
    snapshots = snapshot['halls']
    indexed = {(r['index'],r['seed'],r['vector_sha']):r for r in rows}
    for pub in snapshot['postings']:
        key = pub['conductor'],pub['seed'],digest(vector_text(parse_vector(pub['payload'])).encode())
        r = indexed.get(key)
        if r is None:
            continue
        if r['rank'] != pub['rank'] or str(r['q'])!=str(pub['raw_q']):
            raise ValueError('organizer posting norm or rank mismatch')
        track = pub['track']
        snap = snapshots[track]
        yield dict(id=r['id'],hall='Approx-SVP' if track=='Approx' else 'SVP',
                   status='listed',recorded=pub['submitted'],receipt=pub['solution'],
                   contestant=pub['contestant'],snapshot_sha=snap['sha256'],
                   observed=snap['saved_utc'],payload_sha=pub['payload_sha256'])
