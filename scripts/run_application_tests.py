#!/usr/bin/env python3
"""Required complete application suite: failures and skips both fail this gate."""
from pathlib import Path
import os
import sys
import unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'apps/axiomlab'))
if __name__=='__main__':
    os.chdir(ROOT/'apps/axiomlab')
    tests=unittest.defaultTestLoader.discover(str(ROOT/'apps/axiomlab/tests'))
    result=unittest.TextTestRunner(verbosity=2).run(tests)
    if result.skipped:
        print('Complete application gate rejected skipped tests:',result.skipped,file=sys.stderr)
    raise SystemExit(int(not result.wasSuccessful() or bool(result.skipped)))
