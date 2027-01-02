import unittest,tempfile,json,math
from pathlib import Path
import flat25,metric25,wall25,transition25
class Tests(unittest.TestCase):
    def test_budget(self):
        q=metric25.size([(0,0,0),(1,0,0),(0,1,0)],[(0,1,2)],1.6e-5,.012,10000)
        self.assertFalse(q['feasible']);self.assertAlmostEqual(q['targetM'],.000256)
    def test_guard(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'system').mkdir();(p/'condition.json').write_text('{}')
            q=flat25.generate(p,'prism',746,False,0,n=4)
            self.assertEqual(q['ratio'],8);self.assertEqual(q['hexes'],12*18);self.assertEqual(q['prisms'],8*18)
            self.assertLess(q['actualSpanM'],q['requestedSpanM'])
    def test_law(self):
        self.assertAlmostEqual(wall25.spalding(0),0,places=9)
        self.assertGreater(wall25.spalding(50),wall25.spalding(30))
    def test_transition(self):
        p={1:(0,0,0),2:(1,0,0),3:(0,1,0),4:(.2,.2,1)}
        shells={'wall':(4,0,[],[(0,1,2)],[],[0,.25],[[(0,0,-.25),(1,0,-.25),(0,1,-.25)],[(0,0,0),(1,0,0),(0,1,0)]])}
        q,a=transition25.improve(p,[(1,2,3,4)],[((1,2,3),4)],shells)
        self.assertEqual(a['before']['outsideTarget'],0);self.assertEqual(q[1],p[1])
if __name__=='__main__':unittest.main()

