import numpy as np
from scipy.integrate import quad
def beta(w): return 2*quad(lambda x: w(x)/np.sinh(x),1e-12,60,limit=400)[0]
def Iw(w,X): return quad(lambda x: x*(1-w(x)),0,X,limit=400)[0]
def cp(w,X): return quad(lambda x: w(x)/np.tanh(x/2)-1,1e-12,X,limit=400)[0]
def Cb(w):
    from scipy.integrate import quad as q
    def ims(e):
        return np.pi*q(lambda O: 0.5*w(O)*(2/np.expm1(O)+1/(np.exp(O+e)+1)+1/(np.exp(O-e)+1)),1e-9,80,limit=400)[0]
    tau=q(lambda e: (1/(4*np.cosh(e/2)**2))/(2*ims(e)),-40,40,limit=200)[0]
    return 1/tau
s=0.6
w=lambda x: x*x/(s*s+x*x)
for X in [20,100,1000,1e4]: print('x2 shape Iw to',X,Iw(w,X),'b',1+3*Iw(w,X)/np.pi**2)
print('beta',beta(w),'cp',cp(w,1e4))
for name,w in [('min1x',lambda x: min(1,x)),('tanhx',np.tanh),('conf',lambda x: np.tanh(x/2))]:
    print(name,beta(w),Cb(w),Iw(w,60),cp(w,200))
