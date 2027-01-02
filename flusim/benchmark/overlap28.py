"""Manufactured rotating overlap test. No propeller performance inferred."""
import numpy as np
def verify(n):
    x=np.linspace(-1.,1.,n+1);dx=x[1]-x[0]
    X,Y=np.meshgrid(x,x,indexing='ij')
    t=np.linspace(0,2*np.pi,8*n,endpoint=False)
    errors=[];flux=[];linear=[]
    for angle in np.arange(12)*np.pi/12:
        a=t+angle;u=.72*np.cos(a);v=.72*np.sin(a)
        i=np.searchsorted(x,u)-1;j=np.searchsorted(x,v)-1
        if np.any((i<0)|(j<0)|(i>=n)|(j>=n)):raise ValueError('Orphan donor')
        r=(u-x[i])/dx;s=(v-x[j])/dx
        def transfer(f):
            return (1-r)*((1-s)*f[i,j]+s*f[i,j+1])+r*((1-s)*f[i+1,j]+s*f[i+1,j+1])
        linear.append(np.max(np.abs(transfer(1+X-Y)-(1+u-v))))
        flux.append(abs(np.mean(transfer(-Y)*u+transfer(X)*v)))
        errors.append(np.max(abs(transfer(X**2+Y**2)-.72**2)))
    return dict(n=n,linear=float(max(linear)),radialFlux=float(max(flux)),quadratic=float(max(errors)))
