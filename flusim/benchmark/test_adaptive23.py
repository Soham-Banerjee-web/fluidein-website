from pathlib import Path
import tempfile,unittest,json
import numpy as np
import adaptive17,structured23,flat23,layer23,fixture20,surface20 as s
class Adaptive23(unittest.TestCase):
    def test_elliptic_hull(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'case';adaptive17.prepare(p,'tow-15','standard','aligned-double')
            structured23.generate(p,n=8,nr=5)
            q=json.loads((p/'elliptic23.json').read_text())
            self.assertLessEqual(q['after']['maxAngle'],q['before']['maxAngle']+1e-8)
            self.assertLessEqual(q['after']['above65'],q['before']['above65'])
    def test_columns_first_height_and_limits(self):
        p,f=fixture20.hull();n=s.normals(p,f)
        c,h,q=layer23.construct(p,f,n,1.6e-5,18,.003)
        self.assertTrue(np.allclose(h[1],1.6e-5))
        self.assertLessEqual(q['maxStackM'],.003)
        self.assertTrue(np.array_equal(c[0],np.asarray(p)))
        self.assertGreaterEqual(q['layers'],10)
    def test_flat_fixture(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'condition.json').write_text('{}')
            flat23.generate(p,n=4,edge=.0005)
            q=json.loads((p/'flat23.json').read_text());self.assertEqual(q['cells'],576)
            self.assertTrue((p/'alternative.msh').exists())
if __name__=='__main__':unittest.main()
