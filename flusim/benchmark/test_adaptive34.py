"""Static commissioning regressions. No time advancement or production checkpoint."""
import unittest
import numpy as np
import tempfile,csv,json
from pathlib import Path
import trace34,hull33,bridge33,donor33,collar34,layers34,elevator34

class TestAdaptive34(unittest.TestCase):
    def test_rings_at_seam(self):
        _,f=hull33.ring_grid(3,4)
        adj=trace34.adj4(f)
        for i,row in enumerate(adj):
            self.assertEqual(len(set(row)),4)
            for j in row:self.assertIn(i,adj[j])
        hole=np.zeros(len(f)*6,bool);hole[2]=True
        inside,out,one,two=trace34.rings(hole,adj,6)
        self.assertEqual(len(one),6)
        self.assertTrue((inside==2).all())
        self.assertTrue(np.array_equal(np.sort(out),one))
        self.assertFalse(np.intersect1d(one,two).size)
        self.assertFalse(hole[two].any())
        self.assertIn(0,two);self.assertIn(4,two)
        self.assertNotIn(5,two)

    def test_exact_break_and_path(self):
        v,f=hull33.ring_grid(2,2)
        nr=7
        x=(v[:,None]-1)*(np.arange(nr+1)[None,:,None]*.1+1.)
        n=len(f)*nr
        filled=np.zeros(n,np.int32);filled[3]=2
        counts=np.ones(n,np.int32)
        counts[4:7]=0
        mask=filled.copy();mask[4:7]=2
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            data={'allCellTypes_patch':filled,'allCellTypes_hole':filled,'allStencil_hole':counts}
            controls={'foil':(x,f,{})}
            q=trace34.trace(x,f,controls,data,mask,d)
            self.assertEqual(q['brokenFaces'],1)
            self.assertEqual(q['parts']['foil']['radialToFarField'],1)
            self.assertEqual(q['parts']['foil']['secondWithoutCandidate'],1)
            with (d/'firstBreaks34.csv').open() as file:rows=list(csv.DictReader(file))
            self.assertEqual([(int(r['insideCell']),int(r['outsideCell'])) for r in rows],[(3,4)])
            with self.assertRaises(ValueError):trace34.trace(x,f,controls,data,mask[:-1],d)
            counts[:]=1;counts[5]=0
            q=trace34.trace(x,f,controls,data,mask,d)
            self.assertEqual(q['brokenFaces'],0)
            self.assertEqual(q['parts']['foil']['secondWithoutCandidate'],1)
            with (d/'uncoveredRings34.csv').open() as file:rows=list(csv.DictReader(file))
            self.assertEqual([(int(r['layer']),int(r['cell'])) for r in rows],[(2,5)])

    def test_inactive_containing_cell_rejected(self):
        unit=donor33.UNIT.astype(float)
        cells=np.array([unit,unit+[1.,0,0]])
        pts=np.array([[.25,.5,.5],[1.5,.25,.25],[2.04,.5,.5]])
        live=np.array([False,True])
        self.assertEqual(layers34.coverage(cells,live,pts).tolist(),[-1,1,-1])
        self.assertEqual(layers34.coverage(cells,~live,pts).tolist(),[0,-1,-1])
        self.assertEqual(layers34.coverage(cells,np.zeros(2,bool),pts).tolist(),[-1,-1,-1])

    def test_wall_and_outer_nodes_pinned(self):
        v=np.array([0,.3,.6,.9,1.,1.01])*1.e-3
        x=np.zeros((7,len(v),3));x[:,:,0]=v
        x[:,:,2]=np.arange(7)[:,None]*1.e-2
        y=collar34.respace(x,3)
        self.assertTrue(np.array_equal(y[:,[0,-1]],x[:,[0,-1]]))
        self.assertGreater(np.diff(y[:,:,0]).min(),0)
        self.assertGreater(np.diff(y[:,:,0]).min(),np.diff(x[:,:,0]).min())
        with self.assertRaises(ValueError):
            collar34.geometry(None,'unsupported',x,None)

    def test_native_proof_rejects_missing_and_duplicate_queries(self):
        import proof34
        mask=np.zeros(4,int)
        self.assertEqual(proof34.lookup(np.array([[0,3],[1,-1]]),mask).tolist(),[3,-1,-2,-2])
        for bad in ([[0,1],[0,3]],[[0,-2]],[[1,4]],[[4,2]]):
            with self.assertRaises(ValueError):proof34.lookup(np.array(bad),mask)

    def test_second_layer_needs_a_calculated_donor(self):
        import proof34,mesh33
        v,f=hull33.ring_grid(2,2)
        n=len(f)*7
        q={'cells':n+16,'meshSha256':'synthetic','ranges':{'hull':[0,n]}}
        table={'hull':(None,f,{'cells':n,'radialLayers':7})}
        mask=np.zeros(n+16,int)
        mask[3]=2
        hits=np.full(n+16,-2)
        _,_,one,two=trace34.rings(mask[:n]==2,trace34.adj4(f),7)
        mask[one]=1
        hits[np.r_[one,two]]=n
        for j,name in enumerate(mesh33.PARTS[1:]):
            a=n+4*j
            table[name]=(None,None,{'radialLayers':4})
            q['ranges'][name]=[a,a+4]
            mask[a+3]=1;hits[a+2:a+4]=0
        self.assertTrue(proof34.proof(table,q,mask,hits)['complete'])
        for donor in [-1,n+3,0]:
            hits[two[0]]=donor
            self.assertFalse(proof34.proof(table,q,mask,hits)['complete'])
        hits[two[0]]=-2
        with self.assertRaises(ValueError):proof34.proof(table,q,mask,hits)

    def test_whole_cell_clearance_and_fixed_wall(self):
        import standOff34
        # Only one corner crosses a high voxel. At the cell centre the
        # envelope is flat. An ordinary centre test would silently pass.
        y=np.zeros((4,4,3))
        y[:,:,:2]=np.array([[-.814,-.002],[-.810,-.002],[-.810,.002],[-.814,.002]])[:,None]
        y[:,:,2]=np.array([.114,.110,.106,.102])
        f=np.array([[0,1,2,3]])
        top=np.zeros((1200,1000))
        i,j=np.floor((y[0,-1,:2]-standOff34.ORIGIN[:2])/standOff34.DX).astype(int)
        top[i,j]=.103
        ids,s=standOff34.deficits(y,f,1,top,0.)
        self.assertEqual(ids.tolist(),[2])
        self.assertEqual(s[:,0].tolist(),[0.]*4)
        self.assertAlmostEqual(float(s.max()),.001)
        from unittest.mock import patch
        with patch('standOff34.hull_envelope',return_value=top):
            revised,info=standOff34.refit('part_rudder',y,f,(None,None),collar34.adjacency(f))
            self.assertTrue(np.array_equal(revised[:,0],y[:,0]))
            self.assertEqual(info['guardedCells'],1)
            self.assertFalse(len(standOff34.deficits(revised,f,1,top,0.)[0]))
            top[i,j]=.116
            with self.assertRaises(ValueError):
                standOff34.refit('part_rudder',y,f,(None,None),collar34.adjacency(f))

    def test_isolated_interface_and_shifted_interpolation(self):
        import proof34
        v,f=hull33.ring_grid(2,2)
        n=len(f)*7
        key='part_elevator'
        q={'cells':n+4,'meshSha256':'synthetic','ranges':{'hull':[0,n],key:[n,n+4]}}
        x=(v[:,None]-1)*(np.arange(8)[None,:,None]*.1+1.)
        face=np.array([[0,1,2,3]])
        y=np.zeros((4,5,3))
        y[:,:,:2]=np.array([[0,0],[1,0],[1,1],[0,1]])[:,None]
        y[:,:,2]=np.arange(5)
        table={'hull':(x,f,{'cells':n,'radialLayers':7}),key:(y,face,{'radialLayers':4})}
        mask=np.zeros(n+4,int);mask[3]=2
        hits=np.full(n+4,-2)
        _,_,one,two=trace34.rings(mask[:n]==2,trace34.adj4(f),7)
        mask[one]=1;mask[-1]=1
        hits[np.r_[one,two]]=n;hits[-2:]=0
        # An isolated result cannot stand in for an assembled report.
        with self.assertRaises(ValueError):proof34.proof(table,q,mask,hits)
        self.assertTrue(proof34.proof(table,q,mask,hits,pair=key)['complete'])
        mask[-1]=2;mask[-2]=1
        with tempfile.TemporaryDirectory() as temp:
            result=proof34.proof(table,q,mask,hits,Path(temp),pair=key)
            self.assertFalse(result['complete'])
            with open(Path(temp)/'nativeFailures34.csv') as stream: rows=list(csv.DictReader(stream))
            self.assertEqual([(int(r['cell']),int(r['wrongType']),int(r['missingSolved'])) for r in rows],
                             [(n+3,1,0),(n+2,1,0)])

    def test_affine_reproduction_and_receiver_completeness(self):
        import accuracy34
        y=np.zeros((4,4,3))
        y[:,:,:2]=np.array([[0,0],[1,0],[1,1],[0,1]])[:,None]
        y[:,:,2]=np.arange(4)
        f=np.array([[0,1,2,3]])
        table={'toy':(y,f,{})}
        meta={'meshSha256':'toy','ranges':{'toy':[0,3]}}
        mask=np.array([0,1,0]);hits=np.array([-1,0,-1])
        def evaluate(lines):return accuracy34.assess(table,meta,mask,hits,lines)['allRows']
        self.assertAlmostEqual(evaluate(['1 0 .5 2 .5'])['rmsMm'],0.)
        self.assertAlmostEqual(evaluate(['1 0 .75 2 .25'])['rmsMm'],500.)
        with self.assertRaises(ValueError):evaluate(['1 0 .5 2 .5']*2)

    def test_elevator_point_inside_face(self):
        v=np.array([[0,0,0],[1.,0,.2],[1.,1.,.3],[0.,1.,0.]])
        self.assertAlmostEqual(elevator34.height(v,np.array([.5,.5])),.125)
        with self.assertRaises(ValueError):elevator34.height(v,np.array([1.1,.4]))

    def test_pair_review_reads_native_stages(self):
        from unittest.mock import patch
        import pairs33,mesh33
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            (root/'assembly33.json').write_text(json.dumps(dict(design='focused',meshSha256='fixture')))
            for name in mesh33.PARTS[1:]:
                d=root/'pairs'/name;d.mkdir(parents=True)
                (d/'assembly33.json').write_text(json.dumps(dict(parentMeshSha256='fixture')))
                (d/'status').write_text('0')
            with patch('mesh33.review'),patch('stencil33.probe'),patch('pairs33.stages',return_value={}) as reader:
                pairs33.review(root)
                self.assertEqual(reader.call_count,4)

    def test_hinge_invariance(self):
        import pose34
        h=dict(pivot=[1.,2.,-.1],axis=[0.,-1.,0.])
        x=np.array([[1.,2.,-.1],[1.3,.2,.01],[0.,0.,0.]])
        for angle in (-5.,-.092,.092,5.):
            y=pose34.rotate(x,h,angle)
            self.assertTrue(np.array_equal(y[0],x[0]))
            self.assertLess(abs(pose34.rotate(y,h,-angle)-x).max(),1.e-14)
        with self.assertRaises(ValueError):
            pose34.rotate(x,dict(pivot=h['pivot'],axis=[0,0,0]),5.)

    def test_retained_snapshot_gate(self):
        import verify34
        q=json.loads(Path(__file__).with_name('evidence34.json').read_text())
        self.assertEqual(verify34.review(q)['methodsAtAllStaticSamples'],['volume'])
        pose=q['poses'].pop()
        with self.assertRaises(ValueError):verify34.review(q)
        q['poses'].append(pose)
        pose['volume']['proof34']['layers']['part_elevator'][1]['missingSolved']=1
        with self.assertRaises(ValueError):verify34.review(q)

if __name__=='__main__':unittest.main()
