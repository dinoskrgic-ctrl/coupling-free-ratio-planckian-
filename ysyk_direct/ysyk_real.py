"""Real-frequency solution of the same 2D Yukawa-SYK model at fixed thermal mass r (taken from the Matsubara saddle),
and the Kubo transport rate without vertex corrections (they vanish for the flavour-random coupling at large N).
Spectral functions: A = -Im G^R/pi (electron), B = Im D^R/pi (boson, odd in Omega; D = <phi phi>).
  rho_Sigma(w) = -Im Sigma^R/pi = g^2 int dW B(W) A(w-W) [1 + n(W) - f(w-W)]
  rho_Pi(W)    = +Im Pi^R/pi    = g^2 int dx A(x) A(x+W) [f(x) - f(x+W)]
  Pi^R = -int dx rho_Pi(x)/(W - x + i0)   (Pi(iv) -> 0 at large v, no constant)
  X(W) = r + Pi^R(0) - Pi^R(W),  D^R(W) = rho_b [ln(X - W^2 + Lam) - ln(X - W^2)]  (W -> W + i0)
Convolutions are done as products in time on a periodic grid (as in repro/syk_two_band/real.py)."""
import numpy as np

def fermi(x, T): return 0.5*(1 - np.tanh(x/(2*T)))

def g_semi(z, D):
    s = np.sqrt(z - D)*np.sqrt(z + D)
    return 2*(z - s)/D**2

class RGrid:
    def __init__(self, L=16.0, N=2**21):
        self.N, self.L = N, L; self.dw = 2*L/N; self.w = -L + self.dw*np.arange(N)
        self.dt = 2*np.pi/(N*self.dw); k = np.arange(N)
        self.ph = np.exp(-1j*self.w[0]*self.dt*k)
        th = np.zeros(N); th[1:N//2] = 1.0; th[0] = 0.5; self.theta = th
        self.i0 = N//2                                   # w[i0] = 0
    def to_t(self, X): return self.dw*self.ph*np.fft.fft(X)
    def to_w(self, x): return (self.dt/(2*np.pi))*self.N*np.fft.ifft(x*np.conj(self.ph))
    def retarded(self, rho):
        """int dx rho(x)/(w - x + i0)"""
        return 2*np.pi*self.to_w(-1j*self.theta*self.to_t(rho))

def solve_real(T, r, g2=10.0, D=1.0, Lam=50.0, rb=1/(4*np.pi), grid=None, S0=None, tol=1e-8, maxit=400, mix=0.5, verbose=False):
    g = grid or RGrid(); w = g.w; f = fermi(w, T)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        nb = 1/np.expm1(w/T)
    nb[g.i0] = 0.0
    sgn = np.sign(w)
    S = np.zeros(g.N, complex) if S0 is None else S0.copy()
    A = -g_semi(w - S + 1e-12j, D).imag/np.pi
    for it in range(maxit):
        al, ag = g.to_t(A*f), g.to_t(A*(1 - f))
        rP = g2*g.to_w(np.conj(al)*ag - np.conj(ag)*al).real
        PiR = -g.retarded(rP)
        X = r + PiR[g.i0].real - PiR
        Z = X - w**2 - 1e-13j*sgn
        DR = rb*(np.log(Z + Lam) - np.log(Z))
        Bs = DR.imag/np.pi
        Bn = Bs*nb; Bn[g.i0] = T*(Bs[g.i0+1] - Bs[g.i0-1])/(2*g.dw)
        rS = g2*g.to_w(g.to_t(Bs + Bn)*ag + g.to_t(Bn)*al).real
        rS = np.clip(rS, 0, None)
        S = g.retarded(rS)
        An = -g_semi(w - S + 1e-12j, D).imag/np.pi
        err = np.max(np.abs(An - A))/np.max(A)
        A = (1 - mix)*A + mix*An
        if verbose and it % 10 == 0: print(" real", it, err, flush=True)
        if err < tol: break
    return dict(S=S, A=A, X=X, Bs=Bs, PiR=PiR, it=it, err=err, grid=g)

def tau_tr(g, T, D, S):
    """tau_tr = pi int dw (-f') int de Phi(e) A(e,w)^2, Phi = (1-(e/D)^2)^{3/2} (Bethe-lattice transport function),
    e integral done in the Gamma << D limit: Phi(x)/(2 pi Gamma), x = w - Re S  (same as repro/syk_two_band/real.py)."""
    w = g.w; m = np.abs(w) < 40*T
    x = w[m] - S[m].real; Gam = -S[m].imag
    Phi = np.clip(1 - (x/D)**2, 0, None)**1.5
    mf = 1/(4*T*np.cosh(w[m]/(2*T))**2)
    return np.trapezoid(mf*Phi/(2*Gam), w[m])
