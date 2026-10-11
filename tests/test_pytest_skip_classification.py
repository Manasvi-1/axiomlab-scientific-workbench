"""Regression controls for pytest's compact skip progress output."""
import unittest

import workbench


class CompactPytestSkipTests(unittest.TestCase):
    def test_compact_skip_without_summary_is_visible(self):
        output = '........s........ [ 53%]\n................ss'
        self.assertEqual(workbench.classify(0, output, 'partial'), 'PASS_WITH_NOTICES')

    def test_pass_only_progress_remains_pass(self):
        self.assertEqual(workbench.classify(0, '........ [100%]', 'selftest'), 'PASS')

    def test_skip_letter_in_prose_is_not_progress(self):
        self.assertEqual(workbench.classify(0, 'status: success', 'selftest'), 'PASS')

    def test_zero_summary_does_not_hide_progress_skip(self):
        self.assertEqual(workbench.classify(0, '..s..\n0 skipped', 'partial'), 'PASS_WITH_NOTICES')

    def test_failed_run_cannot_be_promoted_by_skip(self):
        self.assertEqual(workbench.classify(1, '..sF [100%]', 'partial'), 'FAILED')

    def test_timeout_remains_timeout(self):
        self.assertEqual(workbench.classify(-999, '..s..', 'partial'), 'TIMEOUT')


if __name__ == '__main__':
    unittest.main()
