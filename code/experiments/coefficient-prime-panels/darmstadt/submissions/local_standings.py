"""Build the offline standings from the public leaders and verified review entries."""
from hall_assessment import display


def add_local_standings(db, project, credited, classifications, native, project_entrants):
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
        CREATE TABLE method_credit(entry_id TEXT PRIMARY KEY REFERENCES entries,
            classification TEXT,reason TEXT,source_receipt TEXT,source_sha TEXT,also_stock INTEGER NOT NULL) WITHOUT ROWID;
        CREATE TABLE native_candidates(hall TEXT,rank INTEGER,source_group TEXT,entry_id TEXT REFERENCES entries,
            score INTEGER,attribution TEXT,method TEXT,PRIMARY KEY(hall,rank));
        CREATE TABLE project_entrants(entrant TEXT PRIMARY KEY);
    """)
    db.executemany('INSERT INTO project_entrants VALUES(?)', ((name,) for name in project_entrants))
    db.executemany('INSERT INTO method_credit VALUES(?,?,?,?,?,?)', (
        (c['entry_id'],c['classification'],c['reason'],c['source'],c['source_sha'],int(c['also_stock']))
        for c in classifications.values()))
    db.executemany('INSERT INTO native_candidates VALUES(?,?,?,?,?,?,?)', (
        (c['hall'],c['rank'],'project',c['entry_id'],c['score'],c['attribution'],c['method_reason'])
        for c in native))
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
    db.execute("""CREATE VIEW verified_method_candidates AS
        SELECT * FROM native_candidates UNION ALL
        SELECT * FROM local_candidates WHERE source_group='public_derived'""")
    for view, candidates in (('local_standings','verified_method_candidates'),
                             ('all_run_standings','local_candidates')):
        db.executescript(f"""
        CREATE VIEW {view} AS
        WITH official AS (
            SELECT p.*, row_number() OVER (
                PARTITION BY hall,rank ORDER BY length(public_q),public_q,position) AS choice
            FROM current_public_entries p
        ), candidates AS (
            SELECT c.*, e.q, e.vector_file, i.idx, i.seed,
                   row_number() OVER (PARTITION BY c.hall,c.rank
                       ORDER BY length(e.q),e.q,c.source_group,c.entry_id) AS choice
            FROM {candidates} c JOIN entries e ON e.id=c.entry_id JOIN inputs i USING(hnf_sha)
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
        """)
    db.execute('PRAGMA user_version=5')
    db.execute("""CREATE VIEW hooiwagen_entries AS
        SELECT s.*, i.hnf_sha, e.vector_sha, c.also_stock
        FROM local_standings s JOIN entries e ON e.id=s.local_entry_id JOIN inputs i USING(hnf_sha)
        JOIN method_credit c ON c.entry_id=e.id
        WHERE s.local_source IN ('project','public_derived')""")
    db.execute("""CREATE VIEW posting_standings AS
        SELECT p.*, h.local_entry_id AS hooiwagen_entry_id, h.local_q AS hooiwagen_q,
               h.local_source AS hooiwagen_source, h.vector_file AS hooiwagen_vector_file,
               (h.local_index=p.idx AND h.local_seed=p.seed) AS hooiwagen_same_input
        FROM current_public_entries p LEFT JOIN hooiwagen_entries h USING(hall,rank)""")
    db.execute("""CREATE VIEW posted_hooiwagen_leaders AS
        SELECT p.hall,p.rank,p.public_entry_id,p.entrant,p.public_q,p.public_url
        FROM current_public_entries p JOIN project_entrants USING(entrant)
        JOIN method_credit c ON c.entry_id=p.public_entry_id
        WHERE p.is_dimension_leader=1 AND c.classification='hooiwagen_method'""")
    db.execute("""CREATE VIEW dimension_standings AS
        WITH tested AS (
            SELECT rank FROM archived_method_ranks
            UNION SELECT rank FROM benchmark_trials WHERE batch GLOB 'hooiwagen-*'
            UNION SELECT i.rank FROM method_credit m JOIN entries e ON e.id=m.entry_id
                  JOIN inputs i USING(hnf_sha) WHERE m.classification='hooiwagen_method'
        )
        SELECT d.*, h.local_entry_id AS hooiwagen_entry_id, h.local_q AS hooiwagen_q,
               h.local_source AS hooiwagen_source, h.vector_file AS hooiwagen_vector_file,
               EXISTS (SELECT 1 FROM posted_hooiwagen_leaders p
                       WHERE p.hall=d.hall AND p.rank=d.rank) AS hooiwagen_leads_on_public_hall,
               (t.rank IS NOT NULL) AS rank_trial_documented,
               n.entry_id AS native_entry_id, i.idx AS native_index, i.seed AS native_seed,
               e.q AS native_q, n.score AS native_score, e.vector_file AS native_vector_file,
               m.also_stock AS native_also_stock, m.source_sha AS native_receipt_sha
        FROM dimension_opportunities d LEFT JOIN hooiwagen_entries h USING(hall,rank)
        LEFT JOIN tested t USING(rank)
        LEFT JOIN native_candidates n USING(hall,rank)
        LEFT JOIN entries e ON e.id=n.entry_id LEFT JOIN inputs i ON i.hnf_sha=e.hnf_sha
        LEFT JOIN method_credit m ON m.entry_id=n.entry_id""")
    db.execute("""CREATE VIEW generator_standings AS
        WITH reviewed AS (
            SELECT entry_id, min(form_note) AS form_note FROM acquisition_reviews
            WHERE status='hooiwagen_only' GROUP BY entry_id
        ), verified AS (
            SELECT u.*, (a.entry_id IS NOT NULL) AS end_to_end_reviewed, a.form_note, row_number() OVER (
                PARTITION BY u.hall,u.rank ORDER BY length(u.q),u.q,u.id
            ) AS choice
            FROM unlisted_local_results u JOIN entries e ON e.id=u.id
            JOIN generator_samples g ON g.hnf_sha=e.hnf_sha
            LEFT JOIN method_credit c ON c.entry_id=u.id
            LEFT JOIN reviewed a ON a.entry_id=u.id
            WHERE (c.classification='hooiwagen_method' OR a.entry_id IS NOT NULL)
              AND NOT EXISTS (SELECT 1 FROM submission_events s WHERE s.entry_id=u.id)
        )
        SELECT g.*,v.id AS hooiwagen_entry_id,v.q AS hooiwagen_q,
               v.idx AS hooiwagen_index,v.seed AS hooiwagen_seed,v.vector_file AS hooiwagen_vector_file,
               v.end_to_end_reviewed AS hooiwagen_end_to_end_reviewed,v.form_note AS hooiwagen_reviewed_form_note
        FROM generator_only_results g LEFT JOIN verified v ON v.hall=g.hall AND v.rank=g.rank AND v.choice=1""")
    for local_q, score, old_q, old_score in db.execute("""
            SELECT local_q,local_score,official_q,official_score FROM local_standings
            WHERE local_source IN ('project','public_derived')"""):
        if display(int(local_q)) != score or (old_q is not None and
                (int(local_q) >= int(old_q) or score >= old_score)):
            raise ValueError('Local review entry fails its dimension-wide score comparison')
