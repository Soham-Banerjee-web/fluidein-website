import unittest,tempfile,struct,json
from pathlib import Path
import topology19 as t, tetra19 as g, checkpoint19 as c
import adaptive17 as a
class Tests(unittest.TestCase):
    def test_topology_join(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);poly=p/'constant/polyMesh';r=p/'processor0/constant/polyMesh'
            (poly/'sets').mkdir(parents=True);r.mkdir(parents=True)
            def put(path,values):
                path.write_text('FoamFile { format ascii; }\n'+str(len(values))+'\n(\n'+'\n'.join(map(str,values))+'\n)\n')
            put(poly/'owner',[0,1,2]);put(poly/'neighbour',[1,2]);put(poly/'sets/concaveCells',[0,2])
            put(r/'cellLevel',[0,1,1]);put(r/'cellProcAddressing',[0,1,2])
            q=t.audit(p,'cast');self.assertEqual(q['defectCellsAtTransition'],1)
            self.assertEqual(q['transitionFaces'],1);self.assertEqual(q['maxLevelJump'],1)
    def test_binary_label_list(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'level';p.write_bytes(b'FoamFile { format binary; arch "LSB;label=32;scalar=64"; }\n3\n('+struct.pack('<3i',0,1,2)+b')\n')
            self.assertEqual(list(t.labels(p)),[0,1,2])
    def test_component_mapping(self):
        self.assertEqual(g.component_for([0,1,2,3,4,5],{'a':{(0,1,2),(3,4,5)},'b':{(9,9,9)}}),'a')
        with self.assertRaises(ValueError):g.component_for([0,1,2],{'a':{(0,1,2)},'b':{(0,1,2)}})
    def test_missing_checkpoint_proof(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            with self.assertRaises(ValueError):c.proof(p,'tow-15','standard')
            (p/'point.json').write_text(json.dumps({'passed':True}))
            with self.assertRaises(ValueError):c.proof(p,'tow-15','standard')
    def test_rudder_plan(self):
        m={'mesh':{'cellLimit':4800000,'wallPlan13':{'nu':1e-6,'frictionVelocity':.05,'patches':{p:{'minimumGapM':.03,'localCellM':.003} for p in a.ROLES}}}}
        p=a.layer_plan(m,2000000,{k:20000 for k in a.ROLES},'rudder-safe')
        r=p['patches']['part_rudder'];self.assertEqual(r['layers'],10);self.assertEqual(r['growth'],1.15)
        self.assertLessEqual(r['stackM'],.25*r['minimumGapM'])
if __name__=='__main__':unittest.main()
