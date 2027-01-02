"""Checkpointed startup isolation with common mesh and identical initialization policy."""
import json,sys
from pathlib import Path
import startup15,flow16,segment13 as seg
CASE=Path('sweepCase')
EXPECTED='adf5f03b025e99ea627c51aae702ea275804e054bffa370959a6a754f9d63a08'
def prepare():
    startup15.configure()
    p=CASE/'startup15.json'
    q=seg.read(p)
    seg.need(q['meshSha256']==EXPECTED and q['cells']==4530208,'Changed common mesh')
    q.update(initialization='potential projection; pressure GAMG unscaled correction',eligibleForLoads=False)
    seg.atomic(p,json.dumps(q,indent=2))
    m=seg.read(CASE/'condition.json')
    m['timing'].update(end=q['values']['endTime'],start=0,maxCo=q['values']['maxCo'],maxDeltaT=q['values']['maxDeltaT'])
    # Keep the variant and common mesh identity in the checkpointed metadata.
    m['startup16']=q
    seg.atomic(CASE/'condition.json',json.dumps(m,indent=2))
    flow16.pressure(CASE,steady=False)
def report():
    # Startup metadata travels with the checkpoint in condition.json.
    m=seg.read(CASE/'condition.json')
    q=m['startup16']
    seg.atomic(CASE/'startup15.json',json.dumps(q,indent=2))
    startup15.report()
    seg.need(seg.read(CASE/'point.json')['complete'],'Incomplete startup diagnostic')
if __name__=='__main__':{'prepare':prepare,'report':report}[sys.argv[1]]()
