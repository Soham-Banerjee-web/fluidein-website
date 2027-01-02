from pathlib import Path
from tempfile import TemporaryDirectory
import json,unittest
import flat24,wall24,quality24
import numpy as np
class Tests(unittest.TestCase):
    def test_mesh(self):
        for kind in ('hex','prism'):
            with TemporaryDirectory() as d:
                p=Path(d);(p/'system').mkdir();(p/'condition.json').write_text('{}')
                q=flat24.generate(p,kind,32,True,n=3,layers=4)
                self.assertEqual(q['cells'],36*(2 if kind=='prism' else 1))
                self.assertEqual((p/'system/createPatchDict').read_text().count('type cyclic;'),4)
                s=(p/'alternative.msh').read_text();self.assertIn('"xmin"',s);self.assertIn('"ymax"',s)
    def test_cube(self):
        p=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]],float)
        f=[[0,1,2,3],[4,5,6,7],[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7]]
        a=quality24.evaluate(p,f,np.zeros(6,int),np.array([],int),np.ones(6,bool))
        self.assertAlmostEqual(a['allFaceDenominator'][0],1)
        self.assertAlmostEqual(a['openCFD2312SquaredArea'][0],1)
        a=quality24.evaluate(p,f,np.zeros(6,int),np.array([],int),np.zeros(6,bool))
        self.assertEqual(a['allFaceDenominator'][0],0)
    def test_wall(self):
        q=wall24.design(1.5,2)
        self.assertAlmostEqual(q['wallFunctionFirstHeightM']['50']/q['wallResolvedFirstHeightM'],50)
if __name__=='__main__':unittest.main()
