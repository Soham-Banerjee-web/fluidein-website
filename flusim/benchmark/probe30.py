import numpy as np,elliptic23 as e
def score(pts,els,verbose=False):
 p=np.array(list(pts.values()));h=np.array([v for t,m,v in els if t==5])-1
 f,a,b=e.face_pairs(h);v=p[f];N=np.cross(v[:,2]-v[:,0],v[:,3]-v[:,1])*.5
 c=p[h].mean(1);d=c[b]-c[a];area=np.linalg.norm(N,axis=1)
 angle=np.degrees(np.arccos(np.clip(abs((N*d).sum(1))/(area*np.linalg.norm(d,axis=1)),0,1)))
 r=abs(((v.mean(1)-c[a])*N).sum(1));s=abs(((v.mean(1)-c[b])*N).sum(1));w=np.minimum(r,s)/(r+s)
 j=np.r_[a,b];A=np.zeros((len(h),3,3));T=N[:,:,None]*N[:,None,:]
 np.add.at(A,j,np.concatenate([T,T]))
 avg=np.bincount(j,np.tile(area,2))/np.bincount(j)
 det=np.linalg.det(A/avg[:,None,None]**2)/8
 if verbose:
  print('worst locations',c[det.argsort()[:6]],'weight',v.mean(1)[w.argsort()[:4]])
 return dict(angle=float(angle.max()),low=int((det<.001).sum()),det=float(det.min()),weight=float(w.min()),poor=int((w<.05).sum()))
if __name__=='__main__':
 import pathlib
 a=pathlib.Path('sweepCase/alternative.msh').read_text()
 p={int(x.split()[0]):list(map(float,x.split()[1:])) for x in a.split('$Nodes\n')[1].split('$EndNodes')[0].splitlines()[1:]}
 els=[(int(v[1]),int(v[3]),list(map(int,v[5:]))) for v in map(str.split,a.split('$Elements\n')[1].split('$EndElements')[0].splitlines()[1:])]
 print(score(p,els,True))
