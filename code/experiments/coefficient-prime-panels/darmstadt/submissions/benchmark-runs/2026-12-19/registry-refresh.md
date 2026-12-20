# How much of a registry refresh changes?

This is a comparison of committed administrative data for T05 and T06. It uses no working-tree databases. The three transitions follow the first parent in order. The first and last pairs have no snapshot in common.

| From | To | Catalog rows after | Identical | Added | Revised | New evidence | New vectors | New inputs |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| a0c31ab22 | 3e3e57f8a | 27,196 | 26,760 | 21 | 415 | 371 | 21 | 11 |
| 3e3e57f8a | e9d8d4a00 | 27,206 | 26,787 | 10 | 409 | 72 | 10 | 0 |
| e9d8d4a00 | a242c631b | 27,209 | 27,187 | 3 | 19 | 380 | 3 | 0 |

Catalog comparisons use the bytes of each JSON line without the line ending, keyed by unique ID. Every revision changed the observations field alone. No ID disappeared. For files, an identical entry has the same path, Git mode, type and blob ID. All previously tracked files in the four directories survived unchanged, including all 1,870 files in `certified-minima/`.

This measures how often the stored content changed. Dependencies, validation rules or derived standings can still change when a file stays identical. These counts cannot establish cache validity or savings. None of the three transitions covers deletion or rollback.

## Reproduction

Run from the registry checkout root with the four commits available locally. The first output column gives the number of generations before the final commit.

```sh
python3 -B - <<'PY'
import json
import subprocess

root = 'code/experiments/coefficient-prime-panels/darmstadt/submissions'
last = 'a242c631b333b78e50de555a2e3fdf96f0435b3f'
groups = ('evidence', 'vectors', 'inputs', 'certified-minima')


def snapshot(revision):
    path = f'{revision}:{root}'
    lines = subprocess.check_output(['git', 'show', path + '/catalog.jsonl']).splitlines()
    rows = {json.loads(line)['id']: line for line in lines}
    if len(rows) != len(lines):
        raise ValueError('duplicate catalog ID')
    files = {group: {} for group in groups}
    entries = subprocess.check_output(['git', 'ls-tree', '-rz', path])
    for entry in entries.split(b'\0'):
        if entry:
            metadata, name = entry.split(b'\t', 1)
            group = name.partition(b'/')[0].decode()
            if group in files:
                files[group][name] = metadata
    return {'catalog': rows, **files}


print('revision group before after identical added revised removed')
before = snapshot(last + '~3')
for distance in (2, 1, 0):
    revision = f'{last}~{distance}'
    after = snapshot(revision)
    for group, new in after.items():
        old = before[group]
        shared = old.keys() & new.keys()
        revised = [key for key in shared if old[key] != new[key]]
        print(distance, group, len(old), len(new), len(shared) - len(revised),
              len(new.keys() - old.keys()), len(revised), len(old.keys() - new.keys()))
        if group == 'catalog':
            for key in revised:
                left, right = json.loads(old[key]), json.loads(new[key])
                if left.pop('observations') == right.pop('observations') or left != right:
                    raise ValueError(f'additional revision for {key}')
    before = after
PY
```
