"""Transactional SQLite run storage and a hash-linked local audit log.

Detects inconsistency against stored anchors. A writer able to rewrite the
entire database can recompute the chain; this is not adversarial tamper proof.
"""
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
import json
import sqlite3
import uuid
from .core import canonical,digest
from .runtime import POLICY


def now():return datetime.now(timezone.utc).isoformat()


class Store:
    def __init__(self,path):
        self.path=str(Path(path).resolve())
        Path(self.path).parent.mkdir(parents=True,exist_ok=True)
        with self.connect() as c:
            c.execute('PRAGMA journal_mode=WAL')
            c.executescript('''
                CREATE TABLE IF NOT EXISTS runs (
                    id TEXT PRIMARY KEY, created TEXT NOT NULL, updated TEXT NOT NULL,
                    status TEXT NOT NULL, request TEXT NOT NULL, report TEXT);
                CREATE TABLE IF NOT EXISTS events (
                    seq INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT NOT NULL,
                    timestamp TEXT NOT NULL, kind TEXT NOT NULL, payload TEXT NOT NULL,
                    previous_hash TEXT NOT NULL, hash TEXT NOT NULL);
            ''')

    @contextmanager
    def connect(self):
        c=sqlite3.connect(self.path,timeout=10)
        c.row_factory=sqlite3.Row
        try:
            yield c
            c.commit()
        except Exception:
            c.rollback();raise
        finally:c.close()

    def _event(self,c,run_id,kind,payload):
        row=c.execute('SELECT hash FROM events ORDER BY seq DESC LIMIT 1').fetchone()
        previous=row['hash'] if row else '0'*64
        stamp=now()
        body={'run_id':run_id,'timestamp':stamp,'kind':kind,'payload':payload,'previous_hash':previous}
        c.execute('INSERT INTO events(run_id,timestamp,kind,payload,previous_hash,hash) VALUES(?,?,?,?,?,?)',
                  (run_id,stamp,kind,canonical(payload),previous,digest(body)))

    def create(self,request):
        ident=uuid.uuid4().hex;stamp=now()
        with self.connect() as c:
            c.execute('BEGIN IMMEDIATE')
            c.execute('INSERT INTO runs VALUES(?,?,?,?,?,NULL)',(ident,stamp,stamp,'QUEUED',canonical(request)))
            self._event(c,ident,'QUEUED',{'request':request,'input_sha256':digest(request),'policy':POLICY,'policy_sha256':digest(POLICY)})
        return ident

    def running(self,ident):
        with self.connect() as c:
            c.execute('BEGIN IMMEDIATE')
            cur=c.execute("UPDATE runs SET status='RUNNING',updated=? WHERE id=? AND status='QUEUED'",(now(),ident))
            if cur.rowcount!=1:raise ValueError('Invalid run transition.')
            self._event(c,ident,'RUNNING',{})

    def finish(self,ident,report):
        allowed={'VERIFIED','REJECTED','INPUT_ERROR','MISSING_INPUT','PROVENANCE_ERROR','MISSING_DEPENDENCY','TIMEOUT','ERROR'}
        if report.get('status') not in allowed:raise ValueError('Unknown terminal status.')
        with self.connect() as c:
            c.execute('BEGIN IMMEDIATE')
            cur=c.execute('UPDATE runs SET status=?,report=?,updated=? WHERE id=? AND status IN (?,?)',
                          (report['status'],canonical(report),now(),ident,'RUNNING','QUEUED'))
            if cur.rowcount!=1:raise ValueError('Invalid run transition.')
            self._event(c,ident,'FINISHED',{'report':report,'report_sha256':digest(report)})

    def recover(self):
        with self.connect() as c:
            c.execute('BEGIN IMMEDIATE')
            for row in c.execute("SELECT id FROM runs WHERE status IN ('QUEUED','RUNNING')").fetchall():
                report={'status':'ERROR','error':{'type':'Interrupted','message':'Server stopped before this run completed; resubmit to retry.'}}
                c.execute('UPDATE runs SET status=?,report=?,updated=? WHERE id=?',('ERROR',canonical(report),now(),row['id']))
                self._event(c,row['id'],'FINISHED',{'report':report,'report_sha256':digest(report)})

    def get(self,ident):
        with self.connect() as c:row=c.execute('SELECT * FROM runs WHERE id=?',(ident,)).fetchone()
        if row is None:return None
        result=dict(row);result['request']=json.loads(result['request'])
        result['report']=json.loads(result['report']) if result['report'] else None
        return result

    def list(self):
        with self.connect() as c:rows=c.execute('SELECT id,created,updated,status,request FROM runs ORDER BY created DESC LIMIT 100').fetchall()
        results = []
        for row in rows:
            tool = json.loads(row['request']).get('tool', 'unknown')
            results.append({**{k:row[k] for k in ['id','created','updated','status']},
                            'tool': tool if isinstance(tool, str) else 'invalid tool'})
        return results

    def audit(self):
        """Check event hash continuity, event semantics and current run state.

        This detects inconsistent state and broken history within SQLite.
        A writer who controls the whole database can reconstruct a matching
        history; use externally protected anchors for historical comparison.
        """
        problems = []
        previous = '0' * 64
        records = {}
        with self.connect() as c:
            c.execute('BEGIN')
            rows = c.execute('SELECT * FROM events ORDER BY seq').fetchall()
            runs = c.execute('SELECT * FROM runs').fetchall()

        for ordinal, row in enumerate(rows, start=1):
            try:
                if row['seq'] != ordinal:
                    problems.append(f"Noncontiguous event sequence at {row['seq']} (expected {ordinal})")
                payload = json.loads(row['payload'])
                body = {k: row[k] for k in ['run_id', 'timestamp', 'kind', 'previous_hash']}
                body['payload'] = payload
                if row['previous_hash'] != previous or digest(body) != row['hash']:
                    problems.append(f"Broken event chain at {row['seq']}")

                ident, kind = row['run_id'], row['kind']
                if kind == 'QUEUED':
                    if ident in records:
                        problems.append(f"Duplicate QUEUED event: {ident}")
                    if digest(payload['request']) != payload['input_sha256']:
                        problems.append(f"Queued request digest mismatch: {ident}")
                    if digest(payload['policy']) != payload['policy_sha256']:
                        problems.append(f"Queued policy digest mismatch: {ident}")
                    records[ident] = {'request': payload['request'], 'report': None, 'status': 'QUEUED'}
                elif kind == 'RUNNING':
                    record = records[ident]
                    if record['status'] != 'QUEUED':
                        problems.append(f"Invalid RUNNING transition: {ident}")
                    record['status'] = 'RUNNING'
                elif kind == 'FINISHED':
                    record = records[ident]
                    if record['status'] not in ('QUEUED', 'RUNNING'):
                        problems.append(f"Invalid FINISHED transition: {ident}")
                    if digest(payload['report']) != payload['report_sha256']:
                        problems.append(f"Finished report digest mismatch: {ident}")
                    report = payload['report']
                    if not isinstance(report, dict) or report.get('status') not in (
                        'VERIFIED', 'REJECTED', 'INPUT_ERROR', 'MISSING_INPUT',
                        'PROVENANCE_ERROR', 'MISSING_DEPENDENCY', 'TIMEOUT', 'ERROR'
                    ):
                        problems.append(f"Invalid terminal report: {ident}")
                    record.update(report=report, status=report['status'])
                else:
                    problems.append(f"Unknown event kind at {row['seq']}")
            except (ValueError, KeyError, TypeError, RecursionError):
                problems.append(f"Malformed event at {row['seq']}")
            previous = row['hash']

        for row in runs:
            try:
                record = {'request': json.loads(row['request']),
                          'report': json.loads(row['report']) if row['report'] else None,
                          'status': row['status']}
                if records.pop(row['id'], None) != record:
                    problems.append(f"Run/event mismatch: {row['id']}")
            except ValueError:
                problems.append(f"Malformed run: {row['id']}")
        if records:
            problems.append('Event log refers to missing runs.')
        return {'ok': not problems, 'events': len(rows), 'runs': len(runs),
                'head_hash': previous, 'problems': problems,
                'limit': 'Local integrity check, not a signature or protection against rewriting the complete database.'}
