import json,tempfile,unittest
from pathlib import Path
import compare_flow15 as c
class Review(unittest.TestCase):
    def test_empty_artifact_root_never_qualifies(self):
        with tempfile.TemporaryDirectory() as d:
            q=c.aggregate(Path(d))
            self.assertEqual(len(q['missing']),15)
            self.assertEqual(q['individualPassed'],0)
            self.assertFalse(q['allSpatialChecksPassed'])
            self.assertTrue(all(f['finalNumericalReference'] is None for f in q['flows'].values()))
    def test_wrong_revision_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'point.json'
            p.write_text(json.dumps(dict(schema='flusim.benchmark.steady.v1',flow='tow-15',
                           grid='standard',archiveSha256='bad',condition=c.flow15.FLOWS['tow-15'])))
            q=c.aggregate(Path(d))
            self.assertEqual(len(q['rejected']),1)
            self.assertEqual(len(q['missing']),14)
            self.assertFalse(q['allSpatialChecksPassed'])
if __name__=='__main__':unittest.main()
