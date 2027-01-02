"""Check the retained benchmark evidence. This never issues a flow checkpoint."""
from pathlib import Path

from gate32 import read,require

ANGLES={-5.,-.092,0.,.092,5.}
FOILS={'part_rudder','part_elevator','part_aileron_port','part_aileron_starboard'}

def review(data):
    parent=data['neutral']['mesh']['meshSha256']
    rows=[data['neutral'],*data['poses']]
    require(len(rows)==len(ANGLES) and {row['angleDeg'] for row in rows}==ANGLES,'Incomplete pose sweep')
    require(len({r['mesh']['meshSha256'] for r in rows})==len(rows),'Reused snapshot')
    passing={'inverse':[],'volume':[]}
    for row in rows:
        mesh=row['mesh'];sha=mesh['meshSha256'];q=mesh['quality'];angle=row['angleDeg']
        require((angle==0 and sha==parent) or (angle!=0 and mesh['parentMeshSha256']==parent),'Mixed parents')
        require(mesh['nativeMeshOK'] and not any(mesh['faceWarnings'].values()) and
                mesh['cells']==data['neutral']['mesh']['cells'] and
                q['maxNonOrtho']<=65 and q['maxSkew']<=4 and q['minDet']>=.001 and
                q['minWeight']>=.05 and q['minRatio']>=.01,'Unqualified geometry')
        require(row['comparison']['meshSha256']==sha and not row['comparison']['solverQualified'],'Wrong report')
        for name in passing:
            rec=row['comparison']['methods'][name]
            if not rec['passed']:continue
            method=row[name]
            nat=method['native'];proof=method['proof34'];audit=method['layers34']
            require(name in row['comparison']['staticEligible'] and method['exit']==0 and
                    nat['passed'] and proof['complete'] and audit['complete'] and
                    rec['nativePassed'] and rec['twoLayers'] and rec['nativeCoverage'] and
                    rec['elevatorWitness']['inversionResidualM']<1e-10 and
                    all(s['meshSha256']==sha for s in (nat,proof,audit)),'Incomplete or stale donor checks')
            require(set(nat['zones'])==FOILS|{'hull'} and set(proof['layers'])==FOILS|{'background'} and
                    set(audit['parts'])==FOILS,'Missing interface')
            require(nat['evaluatedReceivers']==sum(m['receivers'] for m in nat['zones'].values())>0 and
                    not any(nat['violations'].values()) and 0<=nat['maxPartitionError']<=1.e-8,'Invalid weights')
            require(not nat['zones']['hull']['maskedFarField'] and nat['zones']['hull']['holes']>0 and
                    all(v['solved']>0 and v['receivers']>0 and not (v['other'] or v['maskedWall'])
                        for v in nat['zones'].values()) and
                    all(not (nat['zones'][k]['holes'] or nat['zones'][k]['badColumns']) for k in FOILS),'Lost boundary')
            for key,layers in proof['layers'].items():
                require(len(layers)==2 and all(x['total']>0 and not (x['wrongType'] or x['missingSolved'])
                                              for x in layers),'Broken native band')
                for j,layer in enumerate(layers):
                    if key=='background':
                        matches=[audit['parts'][s]['background'][j] for s in FOILS]
                    else:
                        matches=[audit['parts'][key]['control'][j]]
                    require(sum(x['total'] for x in matches)==layer['total'] and
                            all(x['total'] and not (x['missingSolved'] or x['unexpectedState'] or x.get('zeroNative'))
                                for x in matches),'Geometric check mismatch')
            if name=='inverse':
                tr=method['trace34']
                require(not tr['brokenFaces'] and all(not (s['firstWithoutCandidate'] or s['secondWithoutCandidate'])
                            for s in tr['parts'].values()),'Missing initial candidate')
            if name=='volume':
                a=method['affineCheck'] if angle else method['accuracy']['allRows']
                require(a['count']==a['rowsUsingCalculatedHost']==nat['evaluatedReceivers'] and
                        a['rowsUsingInterpolatedInputs']==0,'Missing direct volume donors')
            passing[name].append(angle)
    eligible=[name for name,angles in passing.items() if set(angles)==ANGLES]
    return dict(passedDegrees={k:sorted(v) for k,v in passing.items()},methodsAtAllStaticSamples=eligible,
                solverQualified=False,scope='Independent static samples. No continuous motion, flux or load result.')


def review_isolated(data):
    group=data['isolated']['result']
    first=data['initialPairAudit']['result']
    require(group['parentMeshSha256']==data['neutral']['mesh']['meshSha256'] and
            set(group['pairs'])==set(first)==FOILS and not group['solverQualified'],'Incomplete isolated study')
    for name,row in group['pairs'].items():
        n=row['native'];t=row['trace'];r=t['parts'][name]
        native=row['nativeCoverage'];geom=row['active']
        require(row['passed'] and n['passed'] and not any(n['violations'].values()) and
                n['meshSha256']==geom['meshSha256']==native['meshSha256']==first[name]['meshSha256']
                and first[name]['hostRows']==n['evaluatedReceivers']>0,'Changed isolated pair')
        require({'allCellTypes_patch','allCellTypes_hole','allStencil_hole'}<=set(row['stages']) and
                not t['brokenFaces'] and t['afterFill']==t['final']==first[name]['blankedBackground']
                and not r['firstWithoutCandidate'] and not r['secondWithoutCandidate'],'Isolated cut has gaps')
        require(geom['complete'] and native['complete'] and set(native['layers'])=={'background',name}
                and set(geom['parts'])=={name},'Missing isolated coverage')
        count=0
        for tag,band in native['layers'].items():
            require(len(band)==2,'Isolated ring missing')
            counterpart=geom['parts'][name]['background' if tag=='background' else 'control']
            require(len(counterpart)==2,'Geometric pair ring missing')
            for a,b in zip(band,counterpart):
                require(a['total']==b['total']>0 and not (a['missingSolved'] or a['wrongType'] or
                        b['missingSolved'] or b['unexpectedState'] or b.get('zeroNative')),'Isolated layer failed')
                count+=a['total']
        require(count==first[name]['verifiedCentres'],'Changed isolated coverage size')
    return True

if __name__=='__main__':
    data=read(Path('evidence34.json'))
    result=review(data)
    require(result==data['staticReview'] and result['methodsAtAllStaticSamples'],'Failed snapshot evidence')
    review_isolated(data)
    print('STATIC34',result)

