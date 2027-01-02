from pathlib import Path
import unittest,tempfile
from topology27 import audit,reconcile
class Test(unittest.TestCase):
    def setUp(self):
        self.p={1:(0,0,0),2:(1,0,0),3:(0,1,0),4:(0,0,1),5:(0,0,-1)}
        self.t=[(1,2,3,4),(1,3,2,5)]
        self.b=[(f,4) for f in [(2,3,4),(1,3,4),(1,2,4),(2,3,5),(1,2,5),(1,3,5)]]
    def run_case(self,t,b):
        with tempfile.TemporaryDirectory() as d:return reconcile(self.p,t,b,self.b,Path(d)/'a.json')
    def test_marker_only(self):
        t,b=self.run_case(self.t,self.b[:-1]+[((1,2,3),4)])
        self.assertEqual(len(t),2);self.assertEqual(len(b),6)
    def test_missing_physical_cell(self):
        with self.assertRaises(ValueError):self.run_case(self.t[:1],self.b)
    def test_conflicting_marker(self):
        with self.assertRaises(ValueError):self.run_case(self.t,self.b[:-1]+[(self.b[-1][0],3)])
    def test_duplicate(self):
        with self.assertRaises(ValueError):self.run_case(self.t+self.t[:1],self.b)
if __name__=='__main__':unittest.main()

