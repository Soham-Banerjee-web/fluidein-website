from pathlib import Path
import tempfile,unittest
import construction22,remesh22,fixture20,surface20 as s,structured22,adaptive17,fv22
class ConstructionTests(unittest.TestCase):
    def test_corner_repair(self):
        p={1:(0.,0.,0.),2:(1.,0.,0.),3:(0.,1.,0.),4:(0.,0.,1.)}
        t=[(1,2,3,4)];f=[(face,1) for face in construction22.faces(t[0])]
        q,u,a=construction22.repair_box_corners(p,t,f)
        self.assertEqual(a['repairedFarfieldCells'],1);self.assertEqual(len(u),4)
        self.assertEqual(a['afterBoundaryFaceHistogram'],{1:4})
        self.assertAlmostEqual(sum(s.volume(*(q[i] for i in x)) for x in u),1/6)
        self.assertEqual(fv22.evaluate(q,u)['internalFaces'],6)
    def test_wall_unchanged(self):
        p={1:(0.,0.,0.),2:(1.,0.,0.),3:(0.,1.,0.),4:(0.,0.,1.)}
        t=[(1,2,3,4)];f=[(face,4) for face in construction22.faces(t[0])]
        q,u,a=construction22.repair_box_corners(p,t,f)
        self.assertEqual(a['repairedFarfieldCells'],0)
    def test_remesh_watertight(self):
        p,f=fixture20.hull();q,u,a=remesh22.remesh(p,f,.07)
        self.assertLessEqual(a['actualMaxEdgeM'],.07)
        self.assertEqual(p,q[:len(p)])
        s.orient(q,u)
        def volume(p,f):return sum(s.dot(p[a],s.cross(p[b],p[c]))/6 for a,b,c in f)
        self.assertAlmostEqual(volume(p,f),volume(q,u),places=10)
    def test_hull_pilot(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'case';adaptive17.prepare(p,'tow-15','standard','aligned-double')
            structured22.generate(p,n=8,nr=5)
            self.assertTrue((p/'alternative.msh').exists())
if __name__=='__main__':unittest.main()
