import unittest,tempfile,json
from pathlib import Path
import numpy as np
from grid28 import cgrid
from external26 import prepare
from overlap28 import verify
from gate28 import review
class Tests(unittest.TestCase):
 def test_wake(self):
    t=np.linspace(0,2*np.pi,129);a=np.stack([np.cos(t),.15*np.sin(t)],axis=1)
    p,w=cgrid(a,48,24,.008,3,6)
    self.assertEqual(len(w),96);np.testing.assert_allclose(p[0,:49],p[0,-1:-50:-1],atol=1e-12)
 def test_open(self):
    with self.assertRaises(ValueError):cgrid([[1.,0],[0.,0],[1.,1]],24,12,.01,1,2)
 def test_plate(self):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);ref=p/'ref';ref.write_text('fixture');prepare(p,'plate','standard',0,'spalding',ref)
        self.assertIn('freestreamPressure; freestreamValue uniform 0;', (p/'0/p').read_text())
 def test_overlap(self):
    q=[verify(n) for n in [16,32,64]]
    self.assertTrue(all(x['linear']<1e-12 and x['radialFlux']<1e-12 for x in q))
    self.assertLess(q[-1]['quadratic'],q[0]['quadratic']/10)
 def test_missing(self):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d);f=p/'review.json'
        with self.assertRaises(SystemExit):review(p,f)
        self.assertFalse(json.loads(f.read_text())['allowFullMeshCommissioning'])
if __name__=='__main__':unittest.main()
