"""Direct large-N solution of the 2D Yukawa-SYK metal (random coupling g', no uniform coupling, no potential disorder),
without the Q formula: free energy from the Luttinger-Ward functional on the Matsubara axis, transport from the real-axis
self-energy (Kubo, no vertex corrections, which vanish for the flavour-random coupling at large N).

Model (per flavour, N fermion flavours = N real boson flavours, spinless fermions):
  electrons: local DOS semicircle, half-width Dband,   G(iw) = g_semi(iw - Sigma(iw))
  boson:     D(iv) = rho_b int_0^Lam de 1/(v^2 + e + lam_c - Pi(iv)) = rho_b ln[(v^2+X+Lam)/(v^2+X)],  X = lam_c - Pi(iv)
             (2D: e = K q^2 with flat density rho_b = 1/(4 pi K), K = 1, boson cutoff Lam in e)
  Sigma(tau) = g^2 G(tau) D(tau),   Pi(tau) = -g^2 G(tau) G(-tau) = g^2 G(tau)^2   (Esterlis et al. 2021, Eqs. 8.9-8.12)
  thermal mass: phi^4 coupling u -> infinity, i.e. the constraint <phi^2> = D(tau = 0) = phi0^2 fixed by criticality at T = 0;
             lam_c is its Lagrange multiplier, r = lam_c - Pi(0) the thermal mass.
Free energy per flavour (Luttinger-Ward; (1/2) Tr Pi D + Phi = 0 at the saddle):
  F = -T sum_n [L(iw - Sigma) - L(iw)] - T sum_n Sigma G + (T/2) sum_v [l(v^2 + X) - l(v^2)] - lam_c phi0^2/2 - 2 zeta(3) rho_b T^3
  with l(x) = int_0^Lam de ln(x + e) = (x+Lam) ln(x+Lam) - x ln x - Lam, and the last term the free massless boson.
"""
import numpy as np
from scipy.special import zeta
from scipy.optimize import brentq

def L_semi(z, D):
    s = np.sqrt(z - D)*np.sqrt(z + D)
    return (z*z - z*s)/D**2 + np.log((z + s)/2) - 0.5

def g_semi(z, D):
    s = np.sqrt(z - D)*np.sqrt(z + D)
    return 2*(z - s)/D**2

def ell(x, Lam):
    x = np.asarray(x, complex)
    xl = np.where(np.abs(x) > 0, x*np.log(np.where(np.abs(x) > 0, x, 1)), 0)
    return (x + Lam)*np.log(x + Lam) - xl - Lam

class Grid:
    def __init__(self, T, dtau):
        self.T = T; self.beta = 1.0/T
        N = int(round(self.beta/dtau)); N += N % 2
        self.N = N; self.dt = self.beta/N
        n = np.fft.fftfreq(N, d=1.0/N).astype(np.int64); self.n = n
        self.w = (2*n + 1)*np.pi*T                 # fermionic, fft order
        self.v = 2*n*np.pi*T                       # bosonic, fft order
        self.tau = np.arange(N)*self.dt
        self.ph_t = np.exp(-1j*np.pi*np.arange(N)/N)
        self.fw = self._filon(self.w); self.fv = self._filon(self.v)
    def _filon(self, freq):
        th = freq*self.dt; small = np.abs(th) < 1e-4; ths = np.where(small, 1.0, th); e = np.exp(1j*ths)
        psi = e/(1j*ths) - (e - 1)/(1j*ths)**2; phi = (e - 1)/(1j*ths) - psi
        phi = np.where(small, 0.5 + 1j*th/6, phi); psi = np.where(small, 0.5 + 1j*th/3, psi)
        return phi, psi
    def w2t(self, Gw, M2):
        iw = 1j*self.w; x = Gw - 1/iw - M2/iw**3
        G = self.T*self.ph_t*np.fft.fft(x); tau = self.tau
        return G.real - 0.5 + M2*tau*(self.beta - tau)/4
    def v2t(self, Dv, A, a):
        """D(tau) from D(iv), subtracting A/(v^2 + a^2) analytically."""
        R = Dv - A/(self.v**2 + a**2)
        Dt = self.T*np.fft.fft(R).real
        tau, b = self.tau, self.beta
        return Dt + A*(np.exp(-a*tau) + np.exp(-a*(b - tau)))/(2*a*(-np.expm1(-a*b)))
    def t2w(self, St, St_beta):                    # fermionic
        phi, psi = self.fw; N = self.N
        s = N*np.fft.ifft(St*np.conj(self.ph_t)); emi = np.exp(-1j*self.w*self.dt)
        return self.dt*((phi + psi*emi)*s - psi*emi*St[0] - St_beta*psi*emi)
    def t2v(self, St, St_beta):                    # bosonic
        phi, psi = self.fv; N = self.N
        s = N*np.fft.ifft(St); emi = np.exp(-1j*self.v*self.dt)
        return self.dt*((phi + psi*emi)*s - psi*emi*St[0] + St_beta*psi*emi)

class Model:
    def __init__(self, g2=10.0, Dband=1.0, Lam=50.0, rho_b=1/(4*np.pi), dtau=0.02):
        self.g2, self.D, self.Lam, self.rb, self.dtau = g2, Dband, Lam, rho_b, dtau
        self.phi0sq = None
    def Dloc(self, v, X):
        return (self.rb*np.log((v**2 + X + self.Lam)/(v**2 + X))).real
    def tail_int(self, nuc, X):
        """int_nuc^inf dnu/pi rho_b ln[(nu^2+X+Lam)/(nu^2+X)]  (both signs of nu), closed form"""
        a, b = X, X + self.Lam; sa, sb = np.sqrt(a), np.sqrt(b)
        Fc = nuc*np.log((nuc**2 + b)/(nuc**2 + a)) + 2*sb*np.arctan(nuc/sb) - 2*sa*np.arctan(nuc/sa)
        return self.rb*(np.pi*(sb - sa) - Fc)/np.pi
    def phi2(self, gr, X):
        """<phi^2> = T sum_v D(iv): explicit sum for |n| <= N/2-1, the rest as the midpoint-rule continuum integral"""
        keep = np.abs(gr.n) <= gr.N//2 - 1
        Dv = self.Dloc(gr.v[keep], X[keep]); M = gr.N//2 - 1
        Xinf = float(np.real(X[gr.n == M][0]))
        return gr.T*Dv.sum() + self.tail_int((M + 0.5)*2*np.pi*gr.T, Xinf)
    def phi2_T0(self, P_of_v, r=0.0, vmax=1e4, npts=80000):
        """T = 0 constraint value: int dv/(2 pi) D(v) with the same P(v) (continuous v), r = 0 (critical).
        Log grid from 1e-14 (D has a log singularity at v -> 0) plus the closed-form tail."""
        u = np.linspace(np.log(1e-14), np.log(vmax), npts); v = np.exp(u)
        X = r + P_of_v(v); f = self.Dloc(v, X)
        return np.trapezoid(f*v, u)/np.pi + self.tail_int(vmax, float(X[-1]))
    def solve(self, T, init=None, tol=1e-11, maxit=3000, mix=0.5, verbose=False):
        gr = Grid(T, self.dtau); iw = 1j*gr.w; D, g2 = self.D, self.g2
        if init is None or init[0].N != gr.N:
            G = g_semi(iw, D); m1 = 0.0
        else:
            G = init[1]; m1 = init[2]
        r = 0.3*np.pi*g2*(2/(np.pi*D))**2*T
        for it in range(maxit):
            gt = gr.w2t(G, D**2/4 + m1)
            Pt = g2*gt**2
            Piv = gr.t2v(Pt, Pt[0]).real
            P = Piv[0] - Piv                                   # Pi(0) - Pi(iv) >= 0
            if self.phi0sq is not None:
                f = lambda rr: self.phi2(gr, rr + P) - self.phi0sq
                lo, hi = -0.999*np.min(P[P > 0]) if np.any(P > 0) else -1e-6, 1.0
                lo = max(lo, 1e-14);
                if f(lo) < 0: r = lo
                else:
                    while f(hi) > 0: hi *= 2
                    r = brentq(f, lo, hi, xtol=1e-16, rtol=1e-13)
            X = r + P
            Dv = self.Dloc(gr.v, X)
            A = self.rb*self.Lam; a = np.sqrt(self.Lam/2)
            Dt = gr.v2t(Dv, A, a)
            St = g2*gt*Dt
            m1_new = -2*St[0]
            S = 1j*gr.t2w(St, St[0]).imag
            Gn = g_semi(iw - S, D)
            err = np.max(np.abs(Gn - G)[np.abs(gr.n) < gr.N//4])
            G = (1 - mix)*G + mix*Gn; m1 = m1_new
            if verbose and it % 50 == 0: print(it, err, r)
            if err < tol: break
        gt = gr.w2t(G, D**2/4 + m1); Pt = g2*gt**2; Piv = gr.t2v(Pt, Pt[0]).real; P = Piv[0] - Piv
        St = g2*gt*gr.v2t(self.Dloc(gr.v, r + P), self.rb*self.Lam, np.sqrt(self.Lam/2)); S = 1j*gr.t2w(St, St[0]).imag
        return dict(gr=gr, G=G, m1=m1, S=S, gt=gt, P=P, Pi0=Piv[0], r=r, it=it, err=err, T=T)
    def free_energy(self, sol):
        gr = sol["gr"]; T = gr.T; iw = 1j*gr.w; D = self.D
        S, G = sol["S"], sol["G"]; X = sol["r"] + sol["P"]
        t1 = -T*np.sum(L_semi(iw - S, D) - L_semi(iw, D)).real
        t2 = -T*np.sum(S*G).real
        keep = np.abs(gr.n) <= gr.N//2 - 1; M = gr.N//2 - 1                 # same frequency set as phi2()
        lb = ell(gr.v[keep]**2 + X[keep], self.Lam) - ell(gr.v[keep]**2 + 0.0, self.Lam)
        Xinf = float(np.real(X[gr.n == M][0])); nuc = (M + 0.5)*2*np.pi*T
        xg, wg = np.polynomial.legendre.leggauss(24); Xs = 0.5*Xinf*(xg + 1)
        tail = 0.5*0.5*Xinf*np.sum(wg*np.array([self.tail_int(nuc, x) for x in Xs]))   # (1/2) int_0^Xinf dX phi2_tail(X)
        t3 = 0.5*T*self.rb*np.sum(lb).real + tail
        lam_c = sol["r"] + sol["Pi0"]
        t4 = -0.5*lam_c*self.phi0sq
        t5 = -2*zeta(3)*self.rb*T**3
        return t1 + t2 + t3 + t4 + t5, dict(t1=t1, t2=t2, t3=t3, t4=t4, t5=t5)
