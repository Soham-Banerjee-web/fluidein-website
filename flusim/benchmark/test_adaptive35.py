"""Fail-closed tests. Synthetic data here are never commissioning evidence."""
import copy,unittest,tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.spatial.transform import Rotation
import case35,grid35,audit35,review35
from grid35 import R,E,P,S

class Controls(unittest.TestCase):
    def test_different_clocks(self):
        for kind in grid35.SETS:
            q=case35.plan(kind,'sweep')
            self.assertEqual({abs(p['amplitude']) for p in q['poses'].values()},{5.})
            self.assertFalse(q['water'])
            x=case35.plan(kind,'flow')
            self.assertTrue(x['water'])
            self.assertEqual(x['dt'],.00004)
            self.assertTrue(all(0<abs(p['amplitude'])<.006 for p in x['poses'].values()))
            for level in (1,2,4):
                v=case35.plan(kind,'stroke',level)
                self.assertAlmostEqual(v['steps']*v['dt'],1.1)
                self.assertLess(v['dt'],.00004/level)
                self.assertTrue(v['water'])
            with self.assertRaises(ValueError):case35.plan(kind,'flow',3)
        self.assertEqual(case35.plan('rudder','fixed')['poses'][R]['amplitude'],0)
        self.assertEqual(case35.plan('port','repeat')['steps'],64)
        with self.assertRaises(ValueError):case35.plan('reversal','deflected')

    def test_replay_uses_same_absolute_poses(self):
        refs=case35.plan('combined','sweep')
        windows=[case35.plan('combined','crossing',v) for v in [1,2]]
        for w in windows:
            self.assertFalse(w['water'])
            self.assertEqual(w['poses'],refs['poses'])
            self.assertAlmostEqual(w['start']+w['steps']*w['dt'],17*refs['dt'])
            t=w['start']+w['dt']*np.arange(1,1+w['steps'])
            np.testing.assert_allclose(t[w['refine']-1::w['refine']],refs['dt']*np.arange(13,18))

    def test_independent_commands(self):
        q=case35.plan('combined','sweep')['poses']
        self.assertEqual(q[E]['omega'],2*q[R]['omega'])
        self.assertEqual(q[E]['amplitude'],-q[R]['amplitude'])
        self.assertEqual(q[P],q[S])
        self.assertEqual(case35.plan('reversal','flow')['poses'][P]['omega'],2*case35.plan('port','flow')['poses'][P]['omega'])

    def test_hinge_measurement(self):
        for mode in ('sweep','deflected','flow','repeat','fixed'):
            m=case35.plan('rudder',mode)
            ref=dict(pivot=[1.,2.,3.],axis=[0,0,1],neutral=[2.,2.,3.],point=17)
            m['markers']={R:ref}
            n=m['steps']; t=np.arange(1,n+1)*m['dt']
            s=m['poses'][R]
            cmd=s.get('bias',0)+s['amplitude']*np.sin(s['omega']*t)
            pts=Rotation.from_euler('z',cmd[:,None],degrees=True).apply([1,0,0])+ref['pivot']
            d=dict(step=np.arange(1,n+1),zone=np.ones(n),t=t,point=np.full(n,17),x=pts[:,0],y=pts[:,1],z=pts[:,2])
            r=audit35.positions(m,d,t)[R]
            self.assertLess(r['maxErrorM'],1e-10)
            self.assertAlmostEqual(r['maxDeg'],cmd.max())
            self.assertEqual(r['reversals'],0 if mode in ('fixed','deflected') else 4 if mode=='repeat' else 2)
            d['x'][2]+=.0005
            self.assertGreater(audit35.positions(m,d,t)[R]['maxErrorM'],.00049)
            d['point'][1]=15
            with self.assertRaises(ValueError):audit35.positions(m,d,t)

    def test_only_supported_profiles(self):
        pairs=review35.profiles()
        self.assertEqual(len(pairs),21)
        self.assertEqual(len(set(pairs)),21)
        for kind,mode in pairs:case35.plan(kind,mode)
        with self.assertRaises(ValueError):case35.plan('hull','flow')

    def test_motion_level_policy(self):
        matrix=review35.matrix()
        self.assertEqual(len(matrix),21)
        for entry in matrix:
            k,m,l=entry['part'],entry['stage'],entry['refine']
            p=case35.plan(k,m,l)
            if m=='sweep':
                self.assertLess(max(abs(s['amplitude']*s['omega'])*p['dt'] for s in p['poses'].values()),1)
                self.assertEqual(l,2 if k in ('combined','reversal') else 1)
            elif E in p['poses']:
                self.assertLessEqual(p['dt'],1.e-5)
        self.assertEqual(review35.test_id('elevator','stroke'),'elevator-stroke-4')
        self.assertEqual(review35.test_id('port','flow'),'port-flow-1')
        with self.assertRaises(ValueError):review35.sampling('combined','sweep',8)

    def test_topology(self):
        f=np.array([[0,1,4,3],[1,2,5,4]],dtype=np.int32)
        limits=np.array([0,1,2,0,1,2]),0,2
        (faces,o,n),patches=grid35.open_topology(f,3,limits)
        self.assertEqual(len(faces),7)
        self.assertTrue((o<n).all())
        self.assertEqual(2*len(o)+sum(len(y) for a in patches.values() for x,y in a),6*6)
        self.assertEqual(set(patches),{'hull','outer','inlet','outlet'})
        with self.assertRaises(ValueError):grid35.open_topology(np.vstack([f,f[0]]),3,limits)
        with self.assertRaises(ValueError):grid35.open_topology(np.stack((f[0],f[1,::-1])),3,limits)

class Quality(unittest.TestCase):
    def test_numeric_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'v.csv'
            for v in ['x,y\n','x,y\ninf,1\n','x,y\n0,NaN\n','x,y\n0,1,2\n']:
                p.write_text(v)
                with self.assertRaises(ValueError):audit35.columns(p)

    def test_measured_clock(self):
        m=dict(steps=2,dt=.1,cells=10)
        a={k:np.zeros(2) for k in 'changed firstBG secondBG firstCtl secondCtl wrong miss wall invalid indirect hostAbsent weightError linearRms co meshCo gcl wallLeak divL1 momDefect momAbs pJump switchJump uPeak'.split()}
        a.update(step=np.array([1,2]),t=np.array([.1,.2]),dt=np.full(2,.1),cells=np.full(2,10),calculated=np.array([8,7]),receivers=np.array([1,2]),holes=np.ones(2))
        self.assertTrue(np.allclose(audit35.clock(m,a),a['t']))
        for key,val in [('step',1),('dt',.2),('t',.1),('changed',-1),('calculated',6),('miss',.25),('co',-.1)]:
            b=copy.deepcopy(a)
            b[key][1]=val
            with self.assertRaises(ValueError):audit35.clock(m,b)

    def test_pressure_subiterations(self):
        from gate32 import numerical
        log='Courant Number mean: 0.001 max: 0.21\nTime = 0.00004\n'
        for k in ['Ux','Uy','Uz']+6*['p']:
            log+='Solving for '+k+', Initial residual = .1, Final residual = 5e-9, No Iterations 1\n'
        self.assertTrue(numerical(log,1,nonorthogonal=2)['linearTolerancesMet'])
        with self.assertRaises(ValueError):numerical(log,1)
        with self.assertRaises(ValueError):numerical(log,1,nonorthogonal=5)
        extended=log+log[log.index('Solving for p,'):]
        self.assertTrue(numerical(extended,1,nonorthogonal=5)['linearTolerancesMet'])
        with self.assertRaises(ValueError):numerical(log.rsplit('Solving',1)[0],1,nonorthogonal=2)
        failed=log.replace('Final residual = 5e-9','Final residual = .01',1)
        self.assertFalse(numerical(failed,1,nonorthogonal=2)['linearTolerancesMet'])

    def test_short_window_matches_physical_time(self):
        a=case35.plan('elevator','quarter',1);b=case35.plan('elevator','quarter',4)
        self.assertEqual(a['poses'],b['poses'])
        self.assertEqual(a['dt'],4*b['dt'])
        self.assertEqual(a['steps']*a['dt'],b['steps']*b['dt'])
        self.assertEqual(a['steps'],8)
        self.assertEqual(b['steps'],32)

    def test_native_must_agree(self):
        log='Exec   : moveDynamicMesh\nTime = 0.2\ncellVolumeWeight : detected 3 mesh regions after overset\n calculated : 9\n interpolated : 2\n hole : 1\nLIVE35 1 t 0.2 receivers 2 lost 0 wrong 0 Co 0 net 0 transfer 0 GCL 1e-14\n'
        a={k:[0] for k in 'miss wrong co externalNet interfaceNet'.split()}
        a.update(step=[1],t=[.2],calculated=[9],receivers=[2],holes=[1],gcl=[1.e-14])
        audit35.native(log,dict(water=False),[.2],a)
        for x,y in [('VolumeWeight','Inverse'),('LIVE35',''),('receivers 2','receivers 1'),('hole : 1','hole : 2'),('Time = 0.2','Time = 0.4')]:
            with self.assertRaises(ValueError):audit35.native(log.replace(x,y),dict(water=False),[.2],a)

    def test_only_real_loaded_full_strokes_unlock(self):
        records={}
        for k,parts in grid35.SETS.items():
            records[review35.test_id(k,'sweep')]=dict(passed=True,digest=k)
            records[review35.test_id(k,'stroke')]=dict(mode='stroke',passed=True,digest=k,diagnostics=dict(switchSamples=2),
                componentCheck={'ok':True},flow={'ok':True},motion={p:dict(minDeg=-5,maxDeg=5,reversals=2) for p in parts})
        self.assertTrue(review35.release(records))
        trial=records['port-stroke-1']
        for key,value in [('passed',False),('digest','other'),('diagnostics',{}),('flow',{}),('componentCheck',{}),('mode','flow')]:
            with patch.dict(trial,{key:value}):self.assertFalse(review35.release(records))
        trial['motion'][P]['maxDeg']=.006
        self.assertFalse(review35.release(records))
        del records['port-stroke-1']
        self.assertFalse(review35.release(records))

    def test_no_history_and_inconsistent_digests(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            result=review35.collect(folder)
            self.assertFalse(result['passed'])
            self.assertFalse(result['allowFullCommissioning'])
            self.assertEqual(len(result['failed']),21)
            def fake(p,extended=True):
                kind,mode,_=p.name.split('-')[1:]
                return dict(kind=kind,mode=mode,passed=True,checks={},digest=kind+('x' if mode=='deflected' else ''))
            def load(p):
                return dict(refine=int(p.parent.name.split('-')[-1])) if p.name=='case35.json' else fake(p.parent)
            with patch.object(review35,'review',side_effect=fake),patch.object(review35,'read',side_effect=load):
                result=review35.collect(folder)
                self.assertTrue(result['passed'])
                self.assertFalse(result['allowFullCommissioning'])
                with patch.object(review35,'read',return_value={'refine':2}):self.assertFalse(review35.collect(folder)['passed'])

    def test_missing_switch_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            a=dict(changed=[0,2],t=[.1,.2])
            m=dict(steps=2,cells=30,water=False)
            with self.assertRaises(ValueError):audit35.detail(p,m,a)
            (p/'switches35.csv').write_text('step,t,cell,zone,from,to,x,y,z,validPair,jump\n2,.2,1,0,1,2,1,2,3,0,0\n')
            with self.assertRaises(ValueError):audit35.detail(p,m,a)

if __name__=='__main__':unittest.main()
