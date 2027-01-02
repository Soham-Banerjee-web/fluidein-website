import unittest,tempfile
from pathlib import Path
import flow16,segment13 as s
class Recovery(unittest.TestCase):
    def test_checkpoint_rounded_log(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root);(p/'system').mkdir()
            (p/'system/decomposeParDict').write_text('numberOfSubdomains 2;')
            for k in range(2):(p/f'processor{k}'/'0.13043478260879998').mkdir(parents=True)
            self.assertEqual(s.restart_precision(p,{'end':0.1304347826088}),17)
            with self.assertRaises(ValueError):s.restart_precision(p,{'end':0.15})
            (p/'processor1'/'0.13043478260879998').rename(p/'processor1'/'0.1304347826088')
            with self.assertRaises(ValueError):s.restart_precision(p,{'end':0.1304347826088})
    def test_steady_log_failure(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root)/'log'
            p.write_text('Time = 1\nTime = 2\nEnd\n')
            self.assertEqual(flow16.records(p),[1,2])
            p.write_text('Time = 1\nFOAM FATAL\nEnd\n')
            with self.assertRaises(ValueError):flow16.records(p)
    def test_mesh_spacing(self):
        for pose in ('tow-20','oblique-controls'):
            allm=[]
            for grid in ('standard','fine','finer'):
                with tempfile.TemporaryDirectory() as root:
                    p=Path(root)/'case';flow16.prepare(p,pose,grid,'balanced')
                    m=s.read(p/'condition.json')['mesh']
                    self.assertEqual(m['hullExtraLevels'],1)
                    self.assertEqual(m['finExtraLevels'],2)
                    allm.append(m)
            for a,b in zip(allm,allm[1:]):
                self.assertTrue(all(b['patchTargets'][k]['cell']<v['cell'] for k,v in a['patchTargets'].items()))
if __name__=='__main__':unittest.main()
