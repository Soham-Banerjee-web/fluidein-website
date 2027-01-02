"""Version-specific diagnostic build, guarded against upstream changes."""
from pathlib import Path
import subprocess,sys
root=Path(sys.argv[1])
if subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()!='4f3bfba3997f20aa1f96cfaff604313a8c2c85b6':raise ValueError('Wrong revision')
p=root/'tetgen.cxx';s=p.read_text()
for call in ('m.smooth_vertices();','m.improve_mesh();'):
    if s.count(call)!=1:raise ValueError('Pinned stage changed: '+call)
    s=s.replace(call,'printf("Adaptive28 skipped '+call.split('(')[0]+'\\n");')
p.write_text(s)
