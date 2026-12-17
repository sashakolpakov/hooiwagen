"""Build the offline standings from the public leaders and verified review entries."""
from hall_assessment import display


def add_local_standings(db, project, credited):
    db.executescript("""
        CREATE TABLE local_candidates(
            hall TEXT, rank INTEGER, source_group TEXT, entry_id TEXT REFERENCES entries,
            score INTEGER NOT NULL, attribution TEXT NOT NULL, method TEXT NOT NULL,
            PRIMARY KEY(hall,rank,source_group));
        CREATE TABLE candidate_donors(
            entry_id TEXT REFERENCES entries, donor_id TEXT REFERENCES entries,
            donor_hall TEXT, donor_entrant TEXT, donor_q TEXT, donor_url TEXT,
            snapshot_sha TEXT, current_url TEXT,
            PRIMARY KEY(entry_id,donor_id,donor_hall,donor_entrant));
    """)
    for group, records in (('project', project), ('public_derived', credited)):
        for row in records:
            db.execute('INSERT INTO local_candidates VALUES(?,?,?,?,?,?,?)',
                       (row['hall'], row['rank'], group, row['id'], display(int(row['q'])),
                        row['attribution'], row['method']))
            if group != 'public_derived':
                continue
            for donor in row['sources']:
                db.execute('INSERT INTO candidate_donors VALUES(?,?,?,?,?,?,?,?)',
                           (row['id'], donor['matched_entry_id'], donor['hall'], donor['entrant'],
                            donor['q'], donor['url'], donor['snapshot_sha'], donor['current_url']))

    # Lengths are unbounded integers stored as canonical decimal strings.
    db.executescript("""
        CREATE VIEW local_standings AS
        WITH official AS (
            SELECT p.*, row_number() OVER (
                PARTITION BY hall,rank ORDER BY length(public_q),public_q,position) AS choice
            FROM current_public_entries p
        ), candidates AS (
            SELECT c.*, e.q, e.vector_file, i.idx, i.seed,
                   row_number() OVER (PARTITION BY c.hall,c.rank
                       ORDER BY length(e.q),e.q,c.source_group,c.entry_id) AS choice
            FROM local_candidates c JOIN entries e ON e.id=c.entry_id JOIN inputs i USING(hnf_sha)
            JOIN routed_entries r USING(entry_id,source_group,hall)
        )
        SELECT d.hall,d.rank,cap.observed,cap.snapshot_sha,d.posting_count,
               p.public_q AS official_q,p.public_score AS official_score,
               p.entrant AS official_entrant,p.public_url AS official_url,
               CASE WHEN c.entry_id IS NOT NULL THEN c.source_group
                    WHEN p.position IS NOT NULL THEN 'public' ELSE 'vacant' END AS local_source,
               CASE WHEN c.entry_id IS NULL THEN p.public_entry_id ELSE c.entry_id END AS local_entry_id,
               coalesce(c.q,p.public_q) AS local_q,
               coalesce(c.score,p.public_score) AS local_score,
               coalesce(c.idx,p.idx) AS local_index,coalesce(c.seed,p.seed) AS local_seed,
               coalesce(c.attribution,p.entrant) AS attribution,
               coalesce(c.vector_file,p.public_vector_file) AS vector_file,
               CASE WHEN c.entry_id IS NULL AND p.position IS NULL THEN 'open'
                    WHEN c.entry_id IS NULL THEN 'published leader'
                    WHEN p.position IS NULL THEN 'fills vacancy' ELSE 'beats leader' END AS result
        FROM dimension_opportunities d JOIN active_captures cap USING(hall)
        LEFT JOIN official p ON p.hall=d.hall AND p.rank=d.rank AND p.choice=1
        LEFT JOIN candidates c ON c.hall=d.hall AND c.rank=d.rank AND c.choice=1;
        PRAGMA user_version=4;
    """)
    for local_q, score, old_q, old_score in db.execute("""
            SELECT local_q,local_score,official_q,official_score FROM local_standings
            WHERE local_source IN ('project','public_derived')"""):
        if display(int(local_q)) != score or (old_q is not None and
                (int(local_q) >= int(old_q) or score >= old_score)):
            raise ValueError('Local review entry fails its dimension-wide score comparison')
