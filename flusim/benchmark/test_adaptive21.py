import tempfile,unittest
from pathlib import Path
import surface20 as s,fixture20,structured21,adaptive17,conforming20,optimize21
import numpy as np
class Adaptive21(unittest.TestCase):
    def test_optimization_fixed_boundary(self):
        p={1:(0,0,0),2:(1,0,0),3:(0,1,0),4:(0,0,1),5:(.001,.2,.2)}
        t=[(1,2,3,5),(1,4,2,5),(1,3,4,5),(2,4,3,5)]
        f=[((1,2,3),1),((1,4,2),1),((1,3,4),1),((2,4,3),1)]
        out,tt,a=optimize21.improve(p,t,f)
        self.assertEqual(a['after']['negative'],0)
        self.assertGreater(a['after']['minQuality'],a['before']['minQuality'])
        self.assertTrue(all(tuple(out[i])==p[i] for i in range(1,5)))
    def test_real_hull_ogrid(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'case';adaptive17.prepare(p,'tow-15','standard','aligned-double')
            structured21.generate(p,n=8,nr=5)
            self.assertTrue((p/'alternative.msh').is_file())
    def test_more_layers_clearance(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'case';adaptive17.prepare(p,'tow-15','standard','aligned-double')
            m,pts,f,h,sh,r,limit=conforming20.prepare(p,'hybrid','standard')
            self.assertTrue(all(x['layers']>=10 and x['growth']<=1.2 for x in r.values()))
            self.assertTrue(all(r[n]['stackM']<=.25*m['mesh']['wallPlan13']['patches'][n]['minimumGapM'] for n in r))
            self.assertGreater(r['part_rudder']['layers'],10)
            self.assertGreater(r['part_elevator']['layers'],10)
if __name__=='__main__':unittest.main()
