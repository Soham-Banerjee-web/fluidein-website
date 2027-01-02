"""Regressions for the diagnostic stage, including deliberate rejection cases."""
import unittest
import numpy as np
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import hull33,mesh33,donor33,controls33,review33,wall33,bridge33

class Tests(unittest.TestCase):
    def test_closed_manifold_and_orientation(self):
        v,f=hull33.ring_grid(4,6)
        centre=v.mean(0)
        x=np.stack([centre+(v-centre)*s for s in [1.,1.2,1.45,1.75]],axis=1)
        (faces,own,nei),(inlet,ic),(outer,oc)=mesh33.topology(f,3)
        self.assertTrue(np.all(own<nei))
        self.assertTrue(np.all(np.diff(own)>=0))
        n=len(f)*3
        self.assertEqual(len(faces)+len(f),3*n)
        np.testing.assert_array_equal(np.bincount(np.r_[own,nei,ic,oc]),np.full(n,6))
        h=np.concatenate(list(hull33.slabs(x,f)));points=x.reshape(-1,3);cc=points[h].mean(1)
        def normal(ix):
            q=points[ix]
            return np.cross(q[:,2]-q[:,0],q[:,3]-q[:,1])
        self.assertTrue((np.einsum('ij,ij->i',normal(faces),cc[nei]-cc[own])>0).all())
        for g,c in [(inlet,ic),(outer,oc)]:
            self.assertTrue((np.einsum('ij,ij->i',normal(g),points[g].mean(1)-cc[c])>0).all())
        with self.assertRaises(ValueError):mesh33.topology(f[1:],3)
        f[4]=f[4,::-1]
        with self.assertRaises(ValueError):mesh33.topology(f,3)

    def test_five_regions_and_containment(self):
        v=donor33.UNIT.astype(float)
        v[6,0]+=.2
        w,_=donor33.shape(np.array([[.3,.1,.75],[.93,.9,.9]]))
        pts=np.vstack([w@v,[1.15,.01,.01],[2.,2.,2.]])
        hits,err=donor33.locate(v[None],pts)
        self.assertEqual(hits.tolist(),[0,0,-1,-1])
        self.assertLess(err[:2].max(),1e-10)
        self.assertFalse(donor33.inside(v[None,:]*0.,v[:1])[0][0])

    def test_skinny_donor_outside_nearest_centres(self):
        cube=donor33.UNIT.astype(float)
        decoys=np.tile(cube*.01,(100,1,1))
        decoys[:,:,0]+=np.linspace(.1,2.08,100)[:,None]
        long=cube*[10.,.01,.01]
        ids,errors=donor33.locate(np.concatenate([decoys,long[None]]),np.array([[.005,.005,.005]]))
        self.assertEqual(ids.tolist(),[100])
        self.assertLess(errors[0],1e-10)

    def test_reciprocal_candidate_boxes(self):
        cube=donor33.UNIT.astype(float)
        boxes=np.array([cube,cube+2.])
        np.testing.assert_allclose(bridge33.centre(boxes),[[.5]*3,[2.5]*3])
        test=np.array([[.5,.4,.3],[1.3,1.3,1.3],[2.5,2.7,2.6]])
        self.assertEqual(bridge33.candidates(boxes,test).tolist(),[True,False,True])

    def test_frustum_volume_centroid(self):
        v=donor33.UNIT.astype(float)
        v[:,:2]-=.5
        v[4:,:2]*=2.
        # Area (1+z)^2 integrated over [0,1] places the centroid at 17/28.
        self.assertAlmostEqual(float(v.mean(0)[2]),.5)
        np.testing.assert_allclose(bridge33.centre(v[None]),[[0.,0.,17./28.]],atol=1e-13)

    def test_second_ring_has_no_wraparound(self):
        adj=np.array([[1,2,3,4],[0,2,3,4],[0,1,3,4],[0,1,2,4],[0,1,2,3]])
        # A radial neighbour must not jump across the end of a column.
        out=bridge33.next_ring(np.array([3,8]),np.array([4,7]),adj,3)
        self.assertEqual(out.tolist(),[0,2,5,6,9,11,12,14])

    def test_shell_column_pairing(self):
        v,f=hull33.ring_grid(2,3)
        x=np.stack([v,v*2,v*3],axis=1)
        h=np.concatenate(list(hull33.slabs(x,f)))
        elem=[(5,100,tuple(i+1)) for i in h]
        y,g=mesh33.columns(x.reshape(-1,3),elem,2)
        np.testing.assert_array_equal(y[g],x[f])
        elem[0]=elem[1]
        with self.assertRaises(ValueError):mesh33.columns(x.reshape(-1,3),elem,2)

    def test_radial_sizing(self):
        for _,nr,_,_ in mesh33.DESIGNS.values():
            h=hull33.heights(nr,.0010727,5.4)
            self.assertAlmostEqual(h[-1],5.4)
            self.assertAlmostEqual(h[1],.0010727)
            self.assertTrue((np.diff(h)>0).all())
        with self.assertRaises(ValueError):hull33.heights(5,.1,.3)
        with self.assertRaises(ValueError):hull33.heights(5,.001,5.)

    def test_incomplete_or_large_courant(self):
        def entry(t,co=.52):return f'Courant Number mean: 0.2 max: {co}\nTime = {t:.8f}\n'
        log=''.join(entry(i*.0001) for i in range(1,33))
        self.assertEqual(controls33.clock(log,.0032)[1]['steps'],32)
        for bad in [log.replace('Time = 0.00320000','Time = 0.00310000'),
                    log.replace('0.52','0.651',1),log.replace('0.52','nan',1),log[:-10]]:
            with self.assertRaises(ValueError):controls33.clock(bad,.0032)

    def test_native_gate(self):
        with TemporaryDirectory() as d:
            root=Path(d)
            full=' cells: 20\n hexahedra: 20\n *Number of regions: 5\n Mesh non-orthogonality Max: 62 average: 15\n Max skewness = 1.5 OK.\n Cell determinant (wellposedness) : minimum: 0.002\n Face interpolation weight : minimum: 0.065\n Face volume ratio : minimum: 0.15\nMesh OK.\nEnd\n'
            (root/'assembly33.json').write_text(json.dumps({'cells':20,'overlap':{'complete':True}}))
            (root/'log.mesh').write_text(full);mesh33.review(root)
            for bad in [full.replace('Max: 62','Max: 65.01'),full.replace('regions: 5','regions: 4'),full.replace('hexahedra: 20','hexahedra: 19'),
                        full.replace('End',''),full+'Failed 1 mesh checks.\n',full+'There are 8 faces with concave angles',
                        full+'There are 1 faces with ratio between projected and actual area < 0.8']:
                (root/'log.mesh').write_text(bad)
                with self.assertRaises(ValueError):mesh33.review(root)

    def test_end_iteration_config(self):
        self.assertGreater(wall33.ITER,1500)
        with TemporaryDirectory() as d:
            with self.assertRaises(ValueError):wall33.compare(Path(d),Path(d)/'result.json')

    def test_reference_join(self):
        def record(name,target):
            return dict(mode=name,targetYPlus=target,iterations=wall33.ITER,source={'sha256':review33.DNS['0550']},
                        wallResolved=name=='resolved',productionEnabled=False,frictionError=.01,velocityProfileNRMSE=.01,
                        pressureGradientDrift=.0001,nativeYPlus=[target]*3,measuredYPlus=target,relativeShearVsResolved=.01,
                        velocityVsResolved=.02,passed=name in ('spalding','resolved') and target<=30)
        rows=[record(*a) for a in wall33.cases]
        q=dict(cases=rows,eligible=[['spalding',10],['spalding',30]],referencePassed=True,vehicleQualified=False)
        self.assertIn(('spalding',30),review33.channel(q,'0550'))
        with self.assertRaises(ValueError):review33.channel(q,'1000')
        rows[2]['relativeShearVsResolved']=.051
        with self.assertRaises(ValueError):review33.channel(q,'0550')
        q['cases']=rows[:-1]
        with self.assertRaises(ValueError):review33.channel(q,'0550')

    def test_static_trace_fields(self):
        import pairs33
        with TemporaryDirectory() as d:
            p=Path(d)
            (p/'1').mkdir()
            field=p/'1/allCellTypes_hole'
            field.write_text('internalField nonuniform List<scalar> 5\n(\n0\n2\n1\n0\n2\n);')
            q={'cells':5,'regions':{'hull':{'cells':4,'radialLayers':2}}}
            record=pairs33.stages(p,q)
            self.assertEqual(record['allCellTypes_hole']['farField'],{'2':1,'0':1})
            with np.load(p/'native33.stages.npz') as z:
                np.testing.assert_array_equal(z['allCellTypes_hole'],[[0,2],[1,0]])
            field.write_text('internalField nonuniform List<scalar> 5\n(\n0\n);')
            with self.assertRaises(ValueError):pairs33.stages(p,q)

    def test_native_weights_and_holes(self):
        import hashlib,stencil33
        with TemporaryDirectory() as d:
            root=Path(d);path=root/'constant/polyMesh';path.mkdir(parents=True)
            digest=hashlib.sha256()
            for name in ['boundary','cellZones','faces','neighbour','owner','points']:
                (path/name).write_bytes(name.encode());digest.update(name.encode())
            q=dict(nativeMeshOK=True,overlap=dict(complete=True),faceWarnings={'warped':0,'concave':0},
                   meshSha256=digest.hexdigest(),cells=50,regions={},ranges={})
            for j,name in enumerate(mesh33.PARTS):
                q['ranges'][name]=[10*j,10*j+10]
                q['regions'][name]={'radialLayers':10}
            (root/'assembly33.json').write_text(json.dumps(q))
            mask=np.zeros(50,dtype=np.uint8);mask[4]=2;mask[[3,5,19,29,39,49]]=1
            mask.tofile(root/'native33.mask')
            good='3 12 1\n5 15 1\n19 1 1\n29 2 1\n39 6 1\n49 8 1\n'
            p=root/'native33.donors';p.write_text(good)
            stencil33.probe(root)
            for damaged in (good.replace('3 12 1','3 12 0.8'),good.replace('19 1 1','19 4 1'),
                            good.replace('5 15 1','5 19 1'),good.replace('3 12 1','3 2 0.4 19 0.6'),good.replace('39 6 1','39 6 nan'),
                            good.replace('3 12 1','3 12 -0.3 13 1.3'),good[7:]):
                p.write_text(damaged)
                with self.assertRaises(ValueError):stencil33.probe(root)
            p.write_text(good)
            (path/'points').write_bytes(b'changed')
            with self.assertRaises(ValueError):stencil33.probe(root)

if __name__=='__main__':unittest.main()
