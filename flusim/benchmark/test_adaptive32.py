"""Regression tests for geometry, native masks and commissioning controls."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
import frame32,overlap32,mask32,gate32

class Tests(unittest.TestCase):
    def test_grid(self):
        for plan,(nx,ny,nz,h,_,_) in overlap32.PLANS.items():
            x,y,n=overlap32.axes(plan)
            self.assertEqual((len(x),len(y),n),(nx+1,ny+1,nz))
            z=overlap32.background(plan,np.array([-.175,-.09]))
            self.assertTrue((np.diff(z,axis=1)>=h).all())
            np.testing.assert_allclose(z[:,-1],.15)
            np.testing.assert_allclose(z[:,0],[-.175,-.09])
            pts=np.array([[a,b] for a in x for b in y])
            for a in [-5,5]:
                pos=overlap32.align(pts,a,.0585).reshape(nx+1,ny+1,2)
                self.assertTrue((np.diff(pos[:,:,1],axis=1)>0).all())
                np.testing.assert_allclose(pos[[0,-1],:,1],np.stack([y,y]))
                np.testing.assert_allclose(pos[:,[0,-1],1],np.tile(y[[0,-1]],(nx+1,1)))
    def test_axis_and_offset(self):
        p=np.array([.0585,0.,0.])
        np.testing.assert_allclose(frame32.rotate(p,p,.34),p)
        np.testing.assert_allclose(frame32.rotate(np.zeros(3),p,np.pi/2),[.0585,-.0585,0])
        for a in [-5,0,5]:
            u=frame32.rotate(np.eye(3),p,np.deg2rad(a))
            np.testing.assert_allclose(frame32.rotate(u,p,np.deg2rad(-a)),np.eye(3),atol=1e-12)
    def test_model_and_probes(self):
        with TemporaryDirectory() as tmp:
            parent=Path(tmp)
            h=dict(axis=[0,0,1],pivot=[.0585,0.,0.])
            g=dict(parts=['hull','part_rudder'],witness=[[.024,.001,-.105],[.023,.001,-.094]],clearanceM=.0104)
            m=dict(hinges={'part_rudder':h},bodyToWind=np.eye(3).tolist(),
                   condition=dict(speed=1.5,rudderDeg=0),mesh=dict(gapStudy=dict(checks=[g])),
                   archiveSha256='fixture')
            (parent/'job.json').write_text(json.dumps(dict(rho=1025,nu=1.1e-6)))
            (parent/'condition.json').write_text(json.dumps(m))
            frame=frame32.model(parent,np.zeros(3))
            self.assertEqual(frame['hingeLocalM'],h['pivot'])
            self.assertEqual(frame['inflow'],[-1.5,0.,0.])
            x,y,nz=overlap32.axes('root24')
            xy=np.array([[a,b] for a in x for b in y])
            def probes(a):
                return frame32.probeCells(frame,xy,len(x)-1,len(y)-1,a,True,32)
            self.assertEqual(len(probes(0)),32)
            self.assertNotEqual(probes(-5)[0],probes(5)[0])
            h['axis']=[0,1,0]
            (parent/'condition.json').write_text(json.dumps(m))
            with self.assertRaises(ValueError):frame32.model(parent,np.zeros(3))
    def test_shell(self):
        wall=np.array([[0.,0.,.011],[0.,0.,.015],[0.,0.,.09]])
        coords=wall[:,None,:]+np.linspace([0.,0.,0.],[0.,0.,-.0204],7)[None,:,:]
        c,meta=overlap32.shell('root24',coords,np.zeros(3),lambda xy:np.zeros(len(xy)))
        np.testing.assert_array_equal(c[:,0],coords[:,0])
        self.assertGreater(c[0,-1,2],.002)
        self.assertAlmostEqual(c[-1,-1,2],coords[-1,-1,2])
        with self.assertRaises(ValueError):
            overlap32.shell('root24',coords,np.zeros(3),lambda xy:np.full(len(xy),.010))
    def test_mask(self):
        dims=(5,5,8);m=np.ones(224,bool);f=m.copy()
        water=m[:200].reshape(dims)
        water[1:4,1:4,5:7]=False
        f[:200].reshape(dims)[1:4,1:4,4]=False
        f[205::6]=False
        def counts():return [int((m&f).sum()),int((m&~f).sum()),int((~m).sum())]
        def passed():return mask32.compare(m,f,dims,counts())['passed']
        self.assertTrue(passed())
        wrong=counts();wrong[0]-=1
        self.assertFalse(mask32.compare(m,f,dims,wrong)['passed'])
        # One cell clipped off the shell is acceptable only if the next layer transfers.
        m[-1]=False;f[-1]=True
        self.assertFalse(passed())
        f[-2]=False
        self.assertTrue(passed())
        # A plausible global count can hide a broken inlet or disconnected hull.
        m[0]=False
        self.assertFalse(passed())
        m[0]=True;water[2,2,0]=False
        self.assertFalse(passed())
        idx=[i*5+j for i in range(1,4) for j in range(1,4)]
        self.assertFalse(mask32.gapReport(m,f,dims,idx)['gapPassed'])
        water[2,2,0]=True
        self.assertTrue(mask32.gapReport(m,f,dims,idx)['gapPassed'])
        f[2*40+2*8+4]=True
        self.assertFalse(mask32.gapReport(m,f,dims,idx)['gapPassed'])
    def test_no_shortcuts(self):
        rows=[dict(angle=a,moving=m,startupPassed=True,steps=32,plan=gate32.PLAN,model={'hinge':10}) for a,m in gate32.EXPECTED]
        self.assertTrue(gate32.complete(rows))
        self.assertFalse(gate32.complete(rows[:-1]))
        self.assertFalse(gate32.complete(rows[:-1]+rows[:1]))
        self.assertFalse(gate32.complete(rows+[rows[0]]))
        rows[1]['model']={'hinge':11}
        self.assertFalse(gate32.complete(rows))
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            with self.assertRaises(SystemExit):gate32.overlap(root,root/'proof.json')
            with self.assertRaises(SystemExit):gate32.combine(root,root/'proof.json',root/'gate.json')
            q=json.loads((root/'gate.json').read_text())
            self.assertFalse(q['allowFullMeshCommissioning'] or q['allowFullAuvSolver'])
    def test_residuals(self):
        step='Courant Number mean: 0.1 max: 1.5\nTime = 0.0001\n'
        for field in ('Ux','Uy','Uz','p','p'):
            step+='Solver: Solving for '+field+', Initial residual = 1, Final residual = 4e-9, No Iterations 12\n'
        self.assertTrue(gate32.numerical(step*32)['linearTolerancesMet'])
        bad=(step*32).replace('4e-9','1e-5',1)
        self.assertEqual(len(gate32.numerical(bad)['missedLinearTolerance']),1)
        with self.assertRaises(ValueError):gate32.numerical(step*31)
    def test_malformed(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'mask'
            for values in ['1','1 nan','1 2','1 0 0']:
                p.write_text('internalField nonuniform List<scalar> 2 ('+values+');')
                with self.assertRaises(ValueError):mask32.field(p,2)

if __name__=='__main__':unittest.main()

