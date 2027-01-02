import unittest,tempfile,json
from pathlib import Path
import gap29,gate29
class Tests(unittest.TestCase):
 def test_hex(self):
    p={i+1:q for i,q in enumerate([(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)])}
    h=[(5,100,tuple(p))]
    self.assertEqual(gap29.audit(p,h)['invalid'],0)
    p[7]=(.1,.1,-.1)
    self.assertEqual(gap29.audit(p,h)['invalid'],1)
 def test_no_promotion(self):
    with tempfile.TemporaryDirectory() as t:
        d=Path(t);(d/'overset29.json').write_text('{"nativeSmokePassed":true}')
        with self.assertRaises(SystemExit):gate29.review(d,d/'result.json')
        q=json.loads((d/'result.json').read_text());self.assertTrue(q['isolatedPilots']['overset'])
        self.assertFalse(q['allowFullAuvSolver'] or q['allowFullMeshCommissioning'])
 def test_independent(self):
    self.assertEqual(gate29.select(dict(structured=True,hybrid=False)),'structured')
    self.assertIsNone(gate29.select({}))
if __name__=='__main__':unittest.main()
