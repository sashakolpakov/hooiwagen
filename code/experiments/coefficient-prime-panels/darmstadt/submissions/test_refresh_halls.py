from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import closing
import sqlite3
import subprocess
import sys
import unittest

import campaign
import refresh_halls as halls


def table(basename, displayed=5):
    head = ''.join(f'<th>{text}</th>' for text in halls.HEADINGS)
    link = f'solution.php?id=1&amp;filename={basename}.txt'
    solution = f"""<a href="#" onclick="window.open('{link}', 'vector')">vec</a>"""
    fields = [1, 2, 4, 0, displayed, 'Özgür &amp; Co', solution, 'yes', '2026-12-7']
    body = ''.join(f'<td>{value}</td>' for value in fields)
    return (f'<meta charset="iso-8859-1"><table><tr>{head}</tr>'
            f'<tr>{body}</tr></table>').encode('iso-8859-1')


class RefreshTests(unittest.TestCase):
    def test_declared_document_encoding_when_http_charset_cannot_decode(self):
        raw = table('svphalloffame')
        rows = halls.hall_rows(raw, 'utf-8', 'SVP', 'svphalloffame')
        self.assertEqual(rows[0]['contestant'], 'Özgür & Co')

    def test_new_fixture_retains_postings_and_can_be_verified_later(self):
        tables = {halls.BASE + basename + '.php': table(basename, displayed=2)
                  for _, basename, _ in halls.HALLS}
        with TemporaryDirectory() as tmp:
            folder = Path(tmp) / 'capture'
            store = Path(tmp) / 'store'
            folder.mkdir()
            store.mkdir()
            (store / 'selection.json').write_text('{"manual_approx":[]}')
            halls.capture(folder, lambda url: (tables.get(url, b'[-2 1]'), None))
            command = [sys.executable, str(halls.ROOT / 'registry.py'), '--store', str(store),
                       'sync-standings', str(folder)]
            def statuses():
                with closing(sqlite3.connect(store / 'entries.sqlite3')) as db:
                    return list(db.execute('SELECT public_membership FROM current_public_entries'))
            subprocess.run(command, check=True, capture_output=True)
            self.assertEqual(statuses(), [('awaiting HNF',)] * 2)
            self.assertTrue(halls.pages_unchanged(store, lambda url: (tables[url], None)))
            approx_url = halls.BASE + 'alphasvphalloffame.php'
            self.assertFalse(halls.pages_unchanged(
                store, lambda url: (tables[url] + (b' ' if url == approx_url else b''), None)))
            with closing(sqlite3.connect(store / 'entries.sqlite3')) as db:
                self.assertEqual(db.execute('SELECT DISTINCT local_source,local_score,result '
                                            'FROM local_standings').fetchall(),
                                 [('public', 2, 'published leader')])
            (folder / 'ideallatticedim2index4seed0.txt').write_bytes(
                b'[[5 0]\n[3 1]\n]\n2 4 0\n[1 0 1]\n')
            subprocess.run(command + ['--fixture-dir', str(folder)], check=True, capture_output=True)
            self.assertEqual(statuses(), [('verified',)] * 2)
            with closing(sqlite3.connect(store / 'entries.sqlite3')) as db:
                self.assertEqual(db.execute("""
                    SELECT strict_same_input_verdict,strict_dimension_verdict,strict_pending_entry_id
                    FROM posting_campaign_standings""").fetchall(),
                    [('no reviewed result','no reviewed result',None)] * 2)

    def test_capture_preserves_credit_payload_and_hall_bytes(self):
        payload = b'[ -3 4 ]\r\n'
        tables = {halls.BASE + basename + '.php': table(basename)
                  for _, basename, _ in halls.HALLS}
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            count = halls.capture(folder, lambda url: (tables.get(url, payload), None))
            snap = campaign.snapshot(folder)
        self.assertEqual(count, 2)
        for post in snap['postings']:
            self.assertEqual(post['contestant'], 'Özgür & Co')
            self.assertEqual(post['raw_q'], 25)
            self.assertEqual(post['payload'].encode('ascii'), payload)
        for source in snap['halls'].values():
            self.assertEqual(source['sha256'], halls.digest(tables[source['url']]))

    def test_refuses_changed_hall_before_import(self):
        calls = {}

        def changing(url):
            calls[url] = calls.get(url, 0) + 1
            if 'solution.php?' in url:
                return b'[-3 4]', None
            basename = url.removeprefix(halls.BASE).removesuffix('.php')
            return table(basename) + b' ' * calls[url], None

        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            with self.assertRaisesRegex(ValueError, 'hall changed'):
                halls.capture(folder, changing)
            self.assertFalse((folder/'snapshots.json').exists())

    def test_rejects_wrong_rank_or_display(self):
        row = halls.hall_rows(table('svphalloffame'), None, 'SVP', 'svphalloffame')[0]
        with TemporaryDirectory() as tmp:
            for payload in (b'[5]', b'[1 2]'):
                with self.subTest(payload=payload), self.assertRaisesRegex(ValueError, 'table gives'):
                    halls.price(row, Path(tmp), lambda url: (payload, None))

    def test_rejects_truncated_hall(self):
        partial = table('svphalloffame').split(b'</table>')[0]
        with self.assertRaisesRegex(ValueError, 'standings table'):
            halls.hall_rows(partial, None, 'SVP', 'svphalloffame')


if __name__ == '__main__':
    unittest.main()
