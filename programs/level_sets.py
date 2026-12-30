#!/usr/bin/env python3
# Test of the mass formula (7.8) for the scalar-flat metric k: 16 pi G M(k) = int |Hess x|^2/|dx| dv for a harmonic coordinate x,
# on strong spaces that are neither round nor conformally flat. numpy only, under a minute. Floating point.
#
# k = psi^4 [ e^{2s}(d rho^2 + d z^2) + rho^2 d phi^2 ],  s = A rho^2 exp(-rho^2-z^2)   (initial data for waves after D. Brill).
# R(k) = 0 is the linear equation (Lap + V) psi = 0 with V = (s_rhorho + s_zz)/4. Harmonic coordinates of k are f/psi, where
# (Lap + V) f = 0 for the coordinate along the axis, f ~ z, and (Lap + V - (e^{2s}-1)/rho^2) f = 0 for one across, f ~ x.
# Both equations are solved with Legendre functions in the angle and Chebyshev polynomials in the radius.
# The left side is computed from psi, the right side by quadrature of the integrand for both coordinates.
# Control: with psi^3 in place of psi^4 the metric is not scalar-flat, and the two sides have to differ.
import numpy as np
from numpy.polynomial import legendre as Lg
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; D=np.outer(c,1/c)/(X-X.T+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def ccw(N):
    th=np.pi*np.arange(N+1)/N; w=np.zeros(N+1)
    for k in range(N+1):
        s=1.0
        for j in range(1,N//2+1): s-=(1.0 if 2*j==N else 2.0)*np.cos(2*j*th[k])/(4*j*j-1)
        w[k]=2*s/N
    w[0]/=2; w[-1]/=2; return w
def run(A,N=70,Lm=16,ctrl=False):
    D,xx=cheb(N); x=(xx+1)/2; D=2*D; w=ccw(N)/2           # x in [0,1], x[0]=1 (infinity), x[N]=0
    I=slice(1,N); xi=x[1:N]; a=1.5; r=a*xi/(1-xi); dx=(1-xi)**2/a   # d/dr = dx d/dx
    D1=lambda F:(dx*(D@F)[1:N].T).T
    mu,wm=Lg.leggauss(40); th=np.arccos(mu); st=np.sin(th)
    rr=r[:,None]; rho=rr*st; V=A*np.exp(-rr**2)*(2-12*rho**2+4*rho**2*rr**2)/4
    D2=D@D; nI=N-1
    # radial operator on interior values, zero at both ends (after removing asymptotic part), l=0: Neumann at 0
    def solve(m,src_g,V):       # src_g on grid: solves (Lap+V)u=-src, u=sum u_l(r) P_l^m normalised
        ls=[l for l in range(m,Lm+m+1) if (l-(m if m else (0 if src_g[1]==0 else 1)))%2==0]
        Y=[];dY=[];ddY=[]
        for l in ls:
            c=np.zeros(l+1);c[l]=1; P=Lg.legval(mu,c);d1=Lg.legval(mu,Lg.legder(c)) if l else 0*mu
            d2=Lg.legval(mu,Lg.legder(c,2)) if l>1 else 0*mu; d3=Lg.legval(mu,Lg.legder(c,3)) if l>2 else 0*mu
            if m==0: y,yt,ytt=P,-st*d1,st**2*d2-mu*d1
            else:    y,yt,ytt=st*d1,mu*d1-st**2*d2,-st*d1-3*mu*st*d2+st**3*d3
            n=np.sqrt((wm*y*y).sum()); Y.append(y/n);dY.append(yt/n);ddY.append(ytt/n)
        Y=np.array(Y);dY=np.array(dY);ddY=np.array(ddY); K=len(ls); n=N   # unknowns at x[1..N] (x=0 included), value 0 at infinity
        M=np.zeros((K*n,K*n)); b=np.zeros(K*n)
        d=D[1:,1:];d2=D2[1:,1:]
        dxx=(1-x[1:])**2/a
        for i,l in enumerate(ls):
            for j in range(K):
                C=(V*Y[i]*Y[j]*wm).sum(1); M[i*n:i*n+nI,j*n:j*n+nI]+=np.diag(C)
            R=(dxx[:,None]**2*d2 - 2*(1-x[1:,None])*dxx[:,None]/a*d)[:nI] + (2/r*dx)[:,None]*d[:nI]
            M[i*n:i*n+nI,i*n:i*n+n]+=R; M[i*n:i*n+nI,i*n:i*n+nI]-=np.diag(l*(l+1)/r**2)
            b[i*n:i*n+nI]=-(src_g[0]*Y[i]*wm).sum(1)
            if l==0: M[i*n+nI,i*n:i*n+n]=d[-1]
            else: M[i*n+nI,i*n+nI]=1
        U=np.linalg.solve(M,b).reshape(K,n); U=np.hstack([np.zeros((K,1)),U])
        Ur=(dx*(U@D.T)[:,1:N]); Urr=dx**2*(U@D2.T)[:,1:N]-2*(1-xi)*dx/a*(U@D.T)[:,1:N]
        g=lambda Q,B:np.einsum('ki,kj->ij',Q,B)
        u=U[:,1:N]
        return dict(f=g(u,Y),r=g(Ur,Y),t=g(u,dY),rr=g(Urr,Y),rt=g(Ur,dY),tt=g(u,ddY)),U,Y
    P,U0,Y0=solve(0,(V,0),V)
    P['f']=P['f']+1; M=((V*P['f']*wm).sum(1)*r**2/dx*w[1:N]).sum()  # 2 pi M = int V psi d^3x
    one=1+0*rho
    if P['f'].min()<=0: raise SystemExit('psi is not positive')
    e=np.exp(-rr**2); s=A*rho**2*e; c=mu*one
    sr=2*A*rr*st**2*e*(1-rr**2); stt=2*A*rr**2*st*c*e         # d_r s, d_th s
    pw=3 if ctrl else 4
    psi=P['f']; pr=P['r']/psi; pt=P['t']/psi
    grr=psi**pw*np.exp(2*s); gtt=grr*rr**2; gff=psi**pw*rho**2
    Lr=pw*pr+2*sr; Lt=pw*pt+2*stt                                 # d log grr
    Fr=pw*pr+2/rr; Ft=pw*pt+2*c/st                                # d log gff
    Tr=Lr+2/rr                                                    # d_r log gtt
    vol=np.sqrt(grr*gtt*gff); out=[]
    for m in (0,1):
        base=rr*c if m==0 else rr*st
        Vm=V if m==0 else V-np.expm1(2*s)/rho**2; F,_,_=solve(m,(Vm*base,1),Vm); b=dict(f=base,r=c if m==0 else st*one,t=-rr*st if m==0 else rr*c,rr=0*rho,rt=-st*one if m==0 else c,tt=-base)
        f={k:F[k]+b[k] for k in F}; g={}
        q=1/psi; qr=-P['r']*q**2; qt=-P['t']*q**2
        qrr=2*P['r']**2*q**3-P['rr']*q**2; qtt=2*P['t']**2*q**3-P['tt']*q**2; qrt=2*P['r']*P['t']*q**3-P['rt']*q**2
        g=f['f']*q; gr=f['r']*q+f['f']*qr; gt=f['t']*q+f['f']*qt
        g2=f['rr']*q+2*f['r']*qr+f['f']*qrr; gT=f['tt']*q+2*f['t']*qt+f['f']*qtt; gx=f['rt']*q+f['r']*qt+f['t']*qr+f['f']*qrt
        tot=0; mn=9; nph=1 if m==0 else 48
        for ph in 2*np.pi*(np.arange(nph)+.5)/nph:
            C,S=(1,0) if m==0 else (np.cos(ph),np.sin(ph))
            Zr,Zt,Zf=gr*C,gt*C,-m*g*S
            Hrr=g2*C-(.5*Lr*Zr-.5*Lt*grr/gtt*Zt)
            Hrt=gx*C-(.5*Lt*Zr+.5*Tr*Zt)
            Htt=gT*C-(.5*Lt*Zt-.5*Tr*gtt/grr*Zr)
            Hff=-m*g*C-(-.5*Fr*gff/grr*Zr-.5*Ft*gff/gtt*Zt)
            Hrf=-m*gr*S-.5*Fr*Zf; Htf=-m*gt*S-.5*Ft*Zf
            H2=(Hrr/grr)**2+(Htt/gtt)**2+(Hff/gff)**2+2*Hrt**2/grr/gtt+2*Hrf**2/grr/gff+2*Htf**2/gtt/gff
            lap=np.abs(Hrr/grr+Htt/gtt+Hff/gff).max()
            W=np.sqrt(Zr**2/grr+Zt**2/gtt+Zf**2/gff); mn=min(mn,W.min())
            J=(H2/W*vol/st*wm).sum(1)/dx                          # dr dth = dx/dx' , dmu = sin dth
            tot+=2*np.pi/nph*(w[1:N]*J).sum()+2*np.pi/nph*w[0]*(J[0]) # end point x=1 by neighbour value
        out.append((tot,mn,lap))
    return 16*np.pi*M, out[0][0], out[1][0], min(out[0][1], out[1][1]), max(out[0][2], out[1][2])
bad = []
def check(name, ok):
    print(('ok      ' if ok else 'FAILED  ') + name, flush=True)
    if not ok:
        bad.append(name)
print('    A   16 pi M from psi   axis coordinate   other coordinate   smallest |dx|')
for A in (0.1, 1.0, -1.0, 3.0):
    m, p, q, small, lap = run(A)
    print('%5.1f   %14.6f   %15.6f   %16.6f   %13.3f' % (A, m, p, q, small))
    check('both integrals agree with the mass to 6 digits, coordinates are harmonic', abs(p/m-1) < 2e-6 and abs(q/m-1) < 2e-6 and lap < 1e-7)
m, p, q, small, lap = run(1.0, ctrl=True)
check('control rejected: metric with psi^3, %.4f against %.4f and %.4f' % (m, p, q), abs(p/m-1) > .01 and abs(q/m-1) > .01)
print('RESULT ' + ('ALL CHECKS PASSED' if not bad else 'NOT PASSED'))
raise SystemExit(1 if bad else 0)
