"""Import the team's frozen organizer queue with the listed entrants' credits."""
import json
import gzip
from verification import digest, parse_vector, vector_text


def read(path):
    return json.loads(path.read_bytes())


def reference_and_result_documents(folder):
    """Archive the posted references and signed outcomes of the three campaign reports."""
    inventory = folder / 'original-sources.json'
    reports = [p for p in (folder/'broad-result.json', folder/'divided-result.json',
                            folder/'units-result.json') if p.is_file()]
    if not inventory.is_file():
        if reports:
            raise ValueError('Campaign results require the original HNF inventory')
        return
    fixtures = {tuple(row['key']): row['hnf_sha256'] for row in read(inventory) if not row.get('missing_member')}
    supplement = folder / 'supplemental-sources.json'
    if supplement.is_file():
        for row in read(supplement):
            if fixtures.setdefault(tuple(row['key']), row['hnf_sha256']) != row['hnf_sha256']:
                raise ValueError(f"Conflicting HNF digest for {row['key']}")
    source = folder / 'priced.json'
    snapshots = read(folder / 'snapshots.json')
    postings = {}
    for row in read(source):
        rank, index, seed = key = (row['rank'], row['conductor'], row['seed'])
        if len(row['word']) != rank:
            raise ValueError(f'Published word has the wrong dimension for {key}')
        fixture = folder / 'originals' / (f'{rank}-{index}-{seed}.hnf.gz')
        reference = dict(index=index, seed=seed, hnf=str(fixture), hnf_sha=fixtures[key],
                         word=row['word'], q=row['raw_q'], source=str(source),
                         attribution=row['contestant'], link=row['solution'], disposition='reference',
                         method='Published organizer entry', ideal_use=row['structure'],
                         observed=snapshots[row['track']]['saved_utc'],
                         note=f"Published {row['submitted']}. Original payload SHA-256 {row['payload_sha256']}.")
        address = row['track'], row['position']
        if address in postings:
            raise ValueError(f'Duplicate organizer posting at {address}')
        postings[address] = key, reference
        yield reference, folder, str(source)

    if not reports:
        return
    checks = {tuple(item['key']): item for item in read(folder / 'verified.json')}
    for report in reports:
        for row in read(report):
            key = tuple(row['key'])
            check = checks[key]
            recipe = row['recipe']
            encoded = json.dumps(row['word'], separators=(',', ':')).encode()
            if not (check['hnf'] and check['genuine_polynomial'] and check['hnf_sha256'] == fixtures[key]
                    and check['word_sha256'] == digest(encoded) and check['q'] == row['q']
                    and check['recipe'] == recipe and recipe[0] in ('listed', 'rotation')):
                raise ValueError(f'Unverified source or signed outcome in {report.name} for {key}')
            original_key, reference = postings[recipe[1], recipe[2]]
            if original_key != key or (recipe[0] == 'listed' and row['word'] != reference['word']):
                raise ValueError(f'Wrong published source for {key} in {report.name}')
            doc = dict(reference, source=str(report), word=row['word'], q=row['q'])
            if recipe[0] == 'rotation':
                doc.update(disposition='research', ideal_use='yes',
                           attribution=f"Published vector: {reference['attribution']}. Rotation: Hooiwagen.",
                           method=f"Recorded rotation {recipe[3]} of published vector")
            doc['note'] = (f"{report.name} retained this signed result. Recorded CPU for this fixture: "
                           f"{row['cpu']} s. Source posting: {reference['link']}.")
            yield doc, folder, str(report)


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
