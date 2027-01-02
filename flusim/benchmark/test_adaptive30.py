import tempfile,unittest,json
from pathlib import Path
import audit30,gate30
class Test(unittest.TestCase):
 def test_reject_missing(self):
  with tempfile.TemporaryDirectory() as tmp:
   d=Path(tmp)
   with self.assertRaises(SystemExit):gate30.review(d,d/'r')
   self.assertFalse(json.loads((d/'r').read_text())['allowFullMeshCommissioning'])
 def test_active(self):
  with tempfile.TemporaryDirectory() as tmp:
   d=Path(tmp);p=d/'postProcessing/loads/0';p.mkdir(parents=True)
   (p/'force.dat').write_text('1 (1 2 3)\n'*8)
   (d/'pilot.json').write_text('{"cells":100,"backgroundCells":90}')
   for counts,expected in [((78,12,10),True),((77,12,10),False),((2,8,90),False),((90,0,10),False)]:
    (d/'log.solve').write_text(('Time = 1\ncalculated : %s\ninterpolated : %s\nhole : %s\nglobal = 1e-9, cumulative\n'%counts)*8+'End\n')
    if expected:audit30.audit(d)
    else:
     with self.assertRaises(SystemExit):audit30.audit(d)
if __name__=='__main__':unittest.main()
