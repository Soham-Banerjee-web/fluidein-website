"""Pressure, startup, boundary conditions, provenance and fail-closed tests."""
import unittest
import numpy as np
from tempfile import TemporaryDirectory
from pathlib import Path
from grid35 import E,SETS
from case36 import prescription,command,speed_factor,create
from audit36 import projections
from io36 import crosscheck,constraint
from gate32 import read

class Startup(unittest.TestCase):
    def test_step_and_speed(self):
        for k in SETS:
            m=prescription(k,'cycle')
            self.assertAlmostEqual(m['dt'],1.e-5 if E in SETS[k] else 4.e-5)
            t=m['dt']*np.arange(m['steps']+1)
            x=speed_factor(m,t)
            self.assertEqual(x[0],0)
            self.assertTrue(np.all(np.diff(x)>=0))
            self.assertTrue(np.all(x[m['ramp']:]==1))
            self.assertAlmostEqual(t[-1]-t[m['ramp']],.00128)
            self.assertAlmostEqual(t[m['ramp']],.00064)
    def test_rate(self):
        for stage in ['cycle','repeat36','stroke36']:
            for k in SETS:
                p=prescription(k,stage)
                t=np.arange(p['steps']+1)*p['dt']
                for s in p['poses'].values():
                    a=command(p,s,t)
                    self.assertEqual(a[0],0)
                    self.assertLessEqual(abs(a).max(),abs(s['amplitude'])+1.e-12)
                    self.assertLessEqual(abs(np.diff(a)).max()/p['dt'],abs(s['amplitude']*s['omega'])+1.e-8)
                    self.assertGreaterEqual(np.count_nonzero(np.diff(np.sign(np.diff(a)))),2)
                    if stage=='stroke36':self.assertGreater(min(max(a),-min(a)),4.999)
    def test_bad_name(self):
        for args in [('rudder','flow'),('AUV','cycle')]:
            with self.assertRaises(ValueError):prescription(*args)
    def test_case(self):
        hinges=read(Path('reference35.json'))['hinges']
        for stage in ('ramp','conserve','matched','condition','cycle'):
            with TemporaryDirectory() as d:
                root=Path(d);part=SETS['rudder'][0]
                m=dict(kind='rudder',ranges={'hull':(0,1),part:(1,2)},cells=2,nu=1e-6,
                       speed=1.5,rho=1025,digest='test',tags=['fringe','hull',part,'inlet','outer','outlet'],
                       markers={part:hinges[part]})
                create(root,m,stage)
                self.assertIn('internalField uniform (0 0 0);',(root/'0/U').read_text())
                self.assertEqual((root/'0/U').read_text().count('uniformValue table'),2)
                self.assertEqual('fluxCorrection true;' in (root/'0/p').read_text(),m['correctFringe'])
                self.assertIn('application flusimFoam36;',(root/'system/controlDict').read_text())
                self.assertIn('allowHoleDonors false;', (root/'system/fvSchemes').read_text())
                self.assertEqual(len((root/'constant'/(part+'36.dat')).read_text().splitlines()),4+m['steps'])

class Ledger(unittest.TestCase):
    def setUp(self):
        self.m=dict(speed=1.5,dt=.001,ramp=2,steps=2,ranges={'hull':1,'control':2})
        self.log=''
        for i in [1,2]:
            self.log+=(f'FRINGE36 {i} 0 12 1 1 0 1\nFRINGE36 {i} 1 10 2 2 0 2\n'
                       f'PROJECTION36 {i} {i*.001} {-i*.75} 1 3 0\n')*2
            self.log+=f'FIXED36 {i} 250 12 1 0 1 3 (1 0 0) (0 0 0) (-1 0 0) (0 0 0)\n'
    def test_closed(self):
        self.assertEqual(crosscheck(self.log,self.m)['peakFixedMomentum'],0)
        self.assertEqual(projections(self.log,self.m)['inletError'],0)
    def test_missing_or_corrupt(self):
        for term,replacement in [('FIXED36 2','FIXED36 1'),('250 12 1','0 12 1'),('12 1 1 0','12 1 2 0'),
                                 ('FRINGE36 2','SKIP 2'),('1 0 0)','nan 0 0)')]:
            with self.assertRaises(ValueError):crosscheck(self.log.replace(term,replacement,1),self.m)
        for term,replacement in [('PROJECTION36 2','PROJECTION36 1'),('PROJECTION36 1','SKIP 1'),('1 3 0','1 nan 0')]:
            with self.assertRaises(ValueError):projections(self.log.replace(term,replacement,1),self.m)
    def test_response(self):
        m=dict(self.m,rho=1025)
        rows=self.log+'\n'.join(f'CONSTRAINT36 {i} 0 0 1 0 1 0 1e-12 100 {int(j==0)}' for j,i in enumerate([1,1,2,2]))
        self.assertEqual(constraint(rows,m)['rebuilds'],1)
        for change in ['CONSTRAINT36 1 5','CONSTRAINT36 3 0','OTHER 1 0']:
            with self.assertRaises(ValueError):constraint(rows.replace('CONSTRAINT36 1 0',change,1),m)
    def test_unbalanced(self):
        self.assertGreater(crosscheck(self.log.replace('(-1 0 0)','(1 0 0)'),self.m)['peakFixedMomentum'],.05)
        self.assertGreater(projections(self.log.replace('-0.75','0'),self.m)['inletError'],.1)

if __name__=='__main__':unittest.main()
