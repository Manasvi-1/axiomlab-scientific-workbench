"""Regression checks for bounded parsing of worker reports."""
import subprocess
import sys
import time
import unittest
from unittest.mock import patch

from axiomlab.runtime import execute, _run_worker

SPEC = {'tool': 'integrate_polynomial', 'coefficients': ['1'], 'lower': '0', 'upper': '1'}


class WorkerProtocolTests(unittest.TestCase):
    def emulate_output(self, output):
        original_popen = subprocess.Popen

        def output_worker(*args, **kwargs):
            script = 'import sys; sys.stdin.buffer.read(); sys.stdout.buffer.write(sys.argv[1].encode())'
            return original_popen([sys.executable, '-c', script, output], **kwargs)

        with patch('axiomlab.runtime.subprocess.Popen', side_effect=output_worker):
            return execute(SPEC)

    def test_malformed_json(self):
        report = self.emulate_output('not-json')
        self.assertEqual(report['error']['type'], 'WorkerProtocol')

    def test_array_is_refused(self):
        report = self.emulate_output('[]')
        self.assertEqual(report['error']['type'], 'WorkerProtocol')

    def test_duplicate_status_is_refused(self):
        report = self.emulate_output('{"status":"VERIFIED","status":"ERROR"}')
        self.assertEqual(report['error']['type'], 'WorkerProtocol')

    def test_missing_status_is_refused(self):
        report = self.emulate_output('{"result":1}')
        self.assertEqual(report['error']['type'], 'WorkerProtocol')

    def test_byte_limit_is_enforced(self):
        with patch('axiomlab.runtime.MAX_RECEIPT_BYTES', 32):
            report = self.emulate_output('{"status":"VERIFIED","other":"long-data"}')
        self.assertEqual(report['error']['type'], 'WorkerProtocol')

    def test_valid_status(self):
        report = self.emulate_output('{"status":"VERIFIED"}')
        self.assertEqual(report['status'], 'VERIFIED')

    def test_output_overflow_is_stopped_while_streaming(self):
        original_popen = subprocess.Popen

        def noisy_worker(*args, **kwargs):
            script = 'import sys; sys.stdin.buffer.read(); sys.stdout.buffer.write(b"x" * 4194304)'
            return original_popen([sys.executable, '-c', script], **kwargs)

        with patch('axiomlab.runtime.MAX_RECEIPT_BYTES', 1024), \
             patch('axiomlab.runtime.subprocess.Popen', side_effect=noisy_worker):
            report = execute(SPEC)
        self.assertEqual(report['status'], 'ERROR')
        self.assertEqual(report['error']['type'], 'WorkerProtocol')

    def test_worker_timeout_still_kills_child(self):
        original_popen = subprocess.Popen
        children = []

        def slow_worker(*args, **kwargs):
            child = original_popen([sys.executable, '-c', 'import time; time.sleep(5)'], **kwargs)
            children.append(child)
            return child

        with patch('axiomlab.runtime.subprocess.Popen', side_effect=slow_worker):
            started = time.monotonic()
            report = execute(dict(SPEC, padding='x' * 60000), timeout=0.05)
        self.assertEqual(report['status'], 'TIMEOUT')
        self.assertLess(time.monotonic() - started, 3)
        self.assertIsNotNone(children[0].poll())

    def test_small_overflow_terminates_before_worker_finishes(self):
        original_popen = subprocess.Popen
        children = []

        def stalled_worker(*args, **kwargs):
            script = 'import sys,time; sys.stdout.buffer.write(b"x" * 1025); sys.stdout.buffer.flush(); time.sleep(10)'
            child = original_popen([sys.executable, '-c', script], **kwargs)
            children.append(child)
            return child

        with patch('axiomlab.runtime.MAX_RECEIPT_BYTES', 1024), \
             patch('axiomlab.runtime.subprocess.Popen', side_effect=stalled_worker):
            _, output, overflow = _run_worker('{}', 5, None, None)
        self.assertTrue(overflow)
        self.assertEqual(len(output), 1024)
        self.assertIsNotNone(children[0].poll())


if __name__ == '__main__':
    unittest.main()
