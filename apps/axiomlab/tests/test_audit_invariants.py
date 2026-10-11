"""Event-chain semantic validation beyond raw hash links."""
import json
from pathlib import Path
import tempfile
import unittest

from axiomlab.core import canonical, digest
from axiomlab.store import Store

SPEC = {'tool': 'integrate_polynomial', 'coefficients': ['1'], 'lower': '0', 'upper': '1'}


class AuditInvariantTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.store = Store(Path(self.temp.name) / 'runs.sqlite3')

    def tearDown(self):
        self.temp.cleanup()

    def rewrite_event(self, seq, transform):
        """Simulate complete control of an event row, including its outer hash."""
        with self.store.connect() as c:
            row = c.execute('SELECT * FROM events WHERE seq=?', (seq,)).fetchone()
            payload = json.loads(row['payload'])
            transform(payload)
            body = {name: row[name] for name in
                    ('run_id', 'timestamp', 'kind', 'previous_hash')}
            body['payload'] = payload
            c.execute('UPDATE events SET payload=?,hash=? WHERE seq=?',
                      (canonical(payload), digest(body), seq))

    def test_legitimate_lifecycle(self):
        ident = self.store.create(SPEC)
        self.store.running(ident)
        self.store.finish(ident, {'status': 'VERIFIED'})
        self.assertTrue(self.store.audit()['ok'])

    def test_request_digest_mismatch_even_with_rehashed_event(self):
        self.store.create(SPEC)
        self.rewrite_event(1, lambda p: p.update(input_sha256='0' * 64))
        result = self.store.audit()
        self.assertFalse(result['ok'])
        self.assertTrue(any('Queued request digest mismatch' in p for p in result['problems']))

    def test_policy_digest_mismatch_even_with_rehashed_event(self):
        self.store.create(SPEC)
        self.rewrite_event(1, lambda p: p.update(policy_sha256='0' * 64))
        result = self.store.audit()
        self.assertFalse(result['ok'])
        self.assertTrue(any('Queued policy digest mismatch' in p for p in result['problems']))

    def test_report_digest_mismatch_even_with_rehashed_event(self):
        ident = self.store.create(SPEC)
        self.store.finish(ident, {'status': 'VERIFIED'})
        self.rewrite_event(2, lambda p: p.update(report_sha256='0' * 64))
        result = self.store.audit()
        self.assertFalse(result['ok'])
        self.assertTrue(any('Finished report digest mismatch' in p for p in result['problems']))

    def test_duplicate_queue_event(self):
        ident = self.store.create(SPEC)
        with self.store.connect() as c:
            row = c.execute('SELECT payload FROM events WHERE seq=1').fetchone()
            self.store._event(c, ident, 'QUEUED', json.loads(row['payload']))
        result = self.store.audit()
        self.assertFalse(result['ok'])
        self.assertTrue(any('Duplicate QUEUED event' in p for p in result['problems']))

    def test_running_after_finish_invalid(self):
        ident = self.store.create(SPEC)
        self.store.finish(ident, {'status': 'VERIFIED'})
        with self.store.connect() as c:
            self.store._event(c, ident, 'RUNNING', {})
        self.assertFalse(self.store.audit()['ok'])

    def test_event_sequence_gap_detected(self):
        first = self.store.create(SPEC)
        second = self.store.create(SPEC)
        with self.store.connect() as c:
            c.execute('DELETE FROM events WHERE seq=1')
            c.execute('DELETE FROM runs WHERE id=?', (first,))
            old = c.execute('SELECT * FROM events WHERE seq=2').fetchone()
            payload = json.loads(old['payload'])
            body = {'run_id': second, 'timestamp': old['timestamp'],
                    'kind': 'QUEUED', 'payload': payload,
                    'previous_hash': '0' * 64}
            c.execute('UPDATE events SET previous_hash=?,hash=? WHERE seq=2',
                      ('0' * 64, digest(body)))
        result = self.store.audit()
        self.assertFalse(result['ok'])
        self.assertTrue(any('Noncontiguous event sequence' in p for p in result['problems']))


if __name__ == '__main__':
    unittest.main()
