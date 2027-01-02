"""Wall-mode feasibility sizing; not a validated turbulence model."""
import math,json
def design(U,L,nu=1.05e-6):
    re=U*L/nu
    if re<=1e5:raise ValueError('Turbulent flat-plate estimate outside intended range')
    cf=.075/(math.log10(re)-2)**2
    ut=U*math.sqrt(cf/2)
    return {'U':U,'L':L,'Re':re,'estimatedCf':cf,'estimatedFrictionVelocity':ut,'wallResolvedFirstHeightM':2*nu/ut,
            'wallFunctionFirstHeightM':{str(y):2*y*nu/ut for y in (30,50,100,300)},'assumption':'cell centre at half first thickness; ITTC flat-plate estimate, not local measured shear'}
if __name__=='__main__':print(json.dumps({'enabled':False,'validated':False,'cases':[design(u,2) for u in (.5,1,1.5,2,3)],'reference':'Lee & Moser 2015 channel DNS, Re_tau 550 and 1000; independent validation pending'},indent=2))
