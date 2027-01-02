import json,tempfile,unittest
from pathlib import Path
import adaptive17 as a
class Adaptive(unittest.TestCase):
    def plan(self,cap=4_800_000):
        return {'mesh':{'cellLimit':cap,'wallPlan13':{'nu':1e-6,'frictionVelocity':.05,
            'patches':{p:{'minimumGapM':.03,'localCellM':.003} for p in a.ROLES}}}}
    def test_budget_reserves_all_walls(self):
        p=a.layer_plan(self.plan(),2_000_000,{k:30000 for k in a.ROLES},'balanced')
        self.assertLessEqual(p['estimatedFinalCells'],p['cellLimit'])
        self.assertTrue(all(q['layers']>=10 for q in p['patches'].values()))
        self.assertEqual(p['patches']['hull']['layers'],14)
    def test_budget_rejects_not_lowering_minimum(self):
        with self.assertRaisesRegex(ValueError,'insufficient budget'):
            a.layer_plan(self.plan(),4_000_000,{k:30000 for k in a.ROLES},'balanced')
    def test_component_layer_settings(self):
        p=a.layer_plan(self.plan(),2_000_000,{k:20000 for k in a.ROLES},'edge-safe')
        self.assertEqual(p['patches']['part_rudder']['layers'],10)
        self.assertGreater(p['patches']['part_rudder']['firstLayerM'],p['patches']['hull']['firstLayerM'])
    def test_actual_case_generation(self):
        with tempfile.TemporaryDirectory() as tmp:
            for policy in ('edge','compact-core'):
                p=Path(tmp)/policy;a.prepare(p,'oblique-controls','fine',policy)
                m=json.loads((p/'condition.json').read_text())
                text=(p/'system/snappyHexMeshDict').read_text()
                for token in ('addLayers false;','minDeterminant 0.001;','minFaceWeight 0.05;',
                              'minTetQuality 1e-15;','minVolRatio 0.01;','explicitFeatureSnap true;'):
                    self.assertIn(token,text)
                self.assertLess(m['mesh']['coreBudget'],m['mesh']['cellLimit'])
                self.assertTrue((p/'system/surfaceFeatureExtractDict').is_file())
                # Simulate observed core counts to exercise actual dictionary generation.
                (p/'system/snappyCoreDict').write_text(text)
                (p/'coreBoundary').write_text('\n'.join(k+' { type wall; nFaces 20000; }' for k in a.ROLES))
                (p/'log.coreCheck').write_text('Number of regions: 1\ncells: 2000000\nMesh non-orthogonality Max: 60 average: 8\nMax skewness = 3\nMesh OK.\n')
                a.configure_layers(p,'edge-safe')
                out=(p/'system/snappyHexMeshDict').read_text()
                self.assertIn('castellatedMesh false;',out);self.assertIn('snap false;',out)
                self.assertIn('addLayers true;',out);self.assertIn('firstLayerThickness',out)
if __name__=='__main__':unittest.main()
