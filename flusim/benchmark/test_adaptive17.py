import json,tempfile,unittest,os,subprocess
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
            for policy in a.POLICIES:
                p=Path(tmp)/policy;a.prepare(p,'oblique-controls','fine',policy)
                m=json.loads((p/'condition.json').read_text())
                text=(p/'system/snappyHexMeshDict').read_text()
                for token in ('addLayers false;','minDeterminant 0.001;','minFaceWeight 0.05;',
                              'minTetQuality 1e-15;','minVolRatio 0.01;'):
                    self.assertIn(token,text)
                self.assertLess(m['mesh']['coreBudget'],m['mesh']['cellLimit'])
                cfg=a.POLICIES[policy]
                self.assertIn('nCellsBetweenLevels '+str(cfg['transition'])+';',text)
                self.assertIn('explicitFeatureSnap '+str(cfg['explicit']).lower()+';',text)
                self.assertTrue((p/'system/surfaceFeatureExtractDict').is_file())
                # Simulate observed core counts to exercise actual dictionary generation.
                (p/'system/snappyCoreDict').write_text(text)
                (p/'coreBoundary').write_text('\n'.join(k+' { type wall; nFaces 20000; }' for k in a.ROLES))
                (p/'log.coreCheck').write_text('Number of regions: 1\ncells: 2000000\nMesh non-orthogonality Max: 60 average: 8\nMax skewness = 3\nMesh OK.\n')
                a.configure_layers(p,'rudder-safe')
                out=(p/'system/snappyHexMeshDict').read_text()
                self.assertIn('castellatedMesh false;',out);self.assertIn('snap false;',out)
                self.assertIn('addLayers true;',out);self.assertIn('firstLayerThickness',out)
    def test_real_runtime_option_contract_with_mock_help(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);tools=root/'bin';tools.mkdir()
            script=Path(a.__file__).with_name('adaptive17.sh').resolve()
            flags={'decomposePar':'-force -no-fields','snappyHexMesh':'-parallel -overwrite -dict',
                'reconstructParMesh':'-constant','checkMesh':'-allTopology -allGeometry -writeSets',
                'surfaceFeatureExtract':'','surfaceCheck':'','mpirun':''}
            for name,opts in flags.items():
                p=tools/name;p.write_text('#!/bin/sh\nprintf "%s\\n" '+repr(opts)+'\n');p.chmod(0o755)
            env=dict(os.environ,PATH=str(tools)+':'+os.environ['PATH'],RUN='steady17-compatibility',WM_PROJECT_VERSION='v2606')
            r=subprocess.run(['bash',str(script)],cwd=root,env=env,capture_output=True,text=True)
            self.assertEqual(r.returncode,0,r.stderr)
            (tools/'decomposePar').write_text('#!/bin/sh\necho "-force -noFields"\n')
            r=subprocess.run(['bash',str(script)],cwd=root,env=env,capture_output=True,text=True)
            self.assertNotEqual(r.returncode,0)
            self.assertIn('unsupported option: decomposePar -no-fields',(root/'log.compatibility17').read_text())
    def test_concavity_stage_diagnostics(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'log.castCheck').write_text('cells: 700000\nMesh OK.\n')
            (p/'log.coreCheck').write_text('cells: 717407\n***Concave cells (using face planes) found, number of cells: 41665\nFailed 1 mesh checks.\n')
            q=a.diagnostic(p)
            self.assertTrue(q['cast']['passed'])
            self.assertFalse(q['core']['passed'])
            self.assertEqual(q['core']['concaveCells'],41665)
            self.assertAlmostEqual(q['core']['concaveFraction'],41665/717407)
    def test_classifies_actual_invalid_option(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'log.coreDecompose').write_text('Invalid option: -noFields\n')
            a.classify('core',p,1)
            q=json.loads((p/'failure17.json').read_text())
            self.assertEqual(q['category'],'command-compatibility')
            self.assertIn('Invalid option: -noFields',q['diagnosticLines'])
if __name__=='__main__':unittest.main()
