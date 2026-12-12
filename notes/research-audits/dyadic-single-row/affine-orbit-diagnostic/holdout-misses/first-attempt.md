# Initial wrapper failure

Alexander Kolpakov

The first wrapper run exited with KeyError 'reference_minimum' while reading the completed grade comparison, before creating the per-case hash list or starting a diagnostic worker. The peer's frozen grade verifier spells this field 'minimum'. The corrected wrapper check-v2.py reads that spelling and records a separate source manifest. The original protocol, source and SHA manifest are retained. The filtering rule and mathematical work are identical.
