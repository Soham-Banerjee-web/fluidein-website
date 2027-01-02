import unittest
import cavity26,interface26
class T(unittest.TestCase):
    def test_cavity(self):
        p={1:(0.,0.,0.),2:(1.,0.,0.),3:(0.,1.,0.),4:(0.,0.,1.),5:(.25,.25,0.)}
        ts=[(1,2,3,5),(1,2,4,5),(1,3,4,5),(2,3,4,5)]
        b=[((1,2,3),1),((1,2,4),1),((1,3,4),1),((2,3,4),1)]
        a,t,r=cavity26.repair(p,ts,b)
        self.assertEqual(r['initialDegenerates'],1);self.assertEqual(r['unresolved'],0);self.assertTrue(r['boundaryPreserved'])
        self.assertEqual(len(t),4)
    def test_interface_split(self):
        import numpy as np,surface20
        P=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
        F=surface20.orient(P.tolist(),[(0,1,2),(0,1,3),(0,2,3),(1,2,3)])[0]
        C=np.stack([.8*P+.2*P.mean(0),P]);rows={'w':{'firstLayerM':.01,'stackM':.1}}
        points={i+1:tuple(x) for i,x in enumerate(P)};points[5]=tuple((P[0]+P[1])/2)
        B=[]
        for face in F:
            if 0 in face and 1 in face:
                for z in range(3):
                    a,b,c=face[z],face[(z+1)%3],face[(z+2)%3]
                    if {a,b}=={0,1}:B.extend([((a+1,5,c+1),4),((5,b+1,c+1),4)]);break
            else:B.append((tuple(i+1 for i in face),4))
        out=interface26.reconcile(points,[],B,P.tolist(),[(f,4) for f in F],{'w':(4,0,C[0].tolist(),F,[],[0,.1],C.tolist())},rows)
        self.assertTrue(out[-1]['exactRefinedInterface'])
        self.assertEqual(len(out[-1]['propagatedSteinerNodes']),1)
        self.assertEqual(rows['w']['faces'],6)
if __name__=='__main__':unittest.main()
