import json, tempfile, unittest, struct
from pathlib import Path
import topology19,surface20 as s,conforming20 as c,structured20,adaptive17,fixture20,uncertainty20,temporal20
class Tests(unittest.TestCase):
    def test_ascii_cellset_binary_header(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'concaveCells';p.write_bytes(b'FoamFile { format binary; class cellSet; arch "LSB;label=32;scalar=64"; }\n3\n(\n5\n8\n12\n)\n')
            self.assertEqual(list(topology19.labels(p)),[5,8,12])
    def test_orientation_and_subdivision(self):
        p=[(0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)];f=[(0,2,1),(0,1,3),(1,2,3),(2,0,3)]
        q,_=s.orient(p,f);self.assertTrue(s.inside((.1,.1,.1),p,q))
        pp,ff=s.subdivide(p,q,1);self.assertEqual(len(ff),16);s.orient(pp,ff)
        with self.assertRaises(ValueError):s.orient(p,q[:-1])
    def test_box_conforming(self):
        p,f=c.box(2,4);s.orient(p,[v for v,_ in f])
    def test_actual_plc(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'case';adaptive17.prepare(p,'tow-15','standard','aligned-double')
            m,pts,facets,holes,shells,rows,_=c.prepare(p,'tetra','standard')
            self.assertEqual(len(holes),5);self.assertEqual(set(rows),set(m['patches']))
            c.poly(p/'plc.poly',pts,facets,holes)
            self.assertTrue((p/'plc.poly').stat().st_size>1000)
            m,pts,facets,holes,shells,rows,_=c.prepare(p,'hybrid','standard')
            self.assertTrue(all(q['layers']>=10 for q in rows.values()))
            self.assertTrue(all(q['stackM']>0 for q in rows.values()))
    def test_temporal_dictionary(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'case';adaptive17.prepare(p,'tow-15','standard','aligned-double')
            mesh=p/'constant/polyMesh';mesh.mkdir()
            for k in ('points','faces','owner','neighbour','boundary'):(mesh/k).write_text('synthetic test only')
            (p/'hybrid20.json').write_text(json.dumps({'strictTopologyPassed':True,'meshSha256':c.mesh_digest(p)}))
            temporal20.prepare(p,4)
            ctrl=(p/'system/controlDict').read_text()
            self.assertIn('application pimpleFoam;',ctrl);self.assertIn('adjustTimeStep no;',ctrl)
            self.assertIn('deltaT 2.5e-05;',ctrl)
    def test_fixtures_and_gci(self):
        for p,f in (fixture20.foil(),fixture20.hull()):
            s.orient(p,f);self.assertTrue(s.inside(s.seed(p,f),p,f))
        q=uncertainty20.gci([.4,.2,.1],[1.16,1.04,1.01])
        self.assertTrue(q['available']);self.assertAlmostEqual(q['apparentOrder'],2.)
        self.assertFalse(uncertainty20.gci([.4,.2,.1],[1.,2.,1.])['available'])
    def test_structured(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'condition.json').write_text('{}')
            structured20.generate(p,16,3,2)
            q=json.loads((p/'structured20.json').read_text());self.assertEqual(q['cells'],96)
if __name__=='__main__':unittest.main()

