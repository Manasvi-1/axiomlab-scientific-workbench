"""Checks that worker reports follow the expected JSON contract."""
import unittest
from axiomlab.runtime import read_json
from axiomlab.core import InputError

class WorkerProtocolTests(unittest.TestCase):
    def test_json_object_required(self):
        with self.assertRaises(InputError):
            read_json('[]')

    def test_status_field(self):
        self.assertEqual(read_json('{"status":"VERIFIED"}')['status'], 'VERIFIED')

if __name__ == '__main__':
    unittest.main()
