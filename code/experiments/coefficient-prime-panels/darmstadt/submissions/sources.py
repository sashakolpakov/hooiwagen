"""Read archive-ready signed results from configured project producers."""
import json


def harvested(root, rules, rows):
    by_hash = {r['hnf_sha']:(r['index'],r['seed']) for r in rows}
    for rule in rules:
        for path in sorted(root.glob(rule['pattern'])):
            obj = json.loads(path.read_bytes())
            sha = obj[rule['hnf_key']]
            if sha not in by_hash:
                raise ValueError(f'{path}: register the organizer fixture before importing this producer')
            index, seed = by_hash[sha]
            if index != rule['index'] or obj.get('seed',seed) != seed:
                raise ValueError(f'{path}: declared fixture disagrees with the producer')
            doc = dict(rule['metadata'],word=obj['word'],q=obj[rule['q_key']],hnf_sha=sha,
                       index=index,seed=seed,source=str(path.resolve()))
            yield doc,root,str(path)
