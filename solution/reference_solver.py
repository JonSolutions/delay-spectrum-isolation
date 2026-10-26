#!/usr/bin/env python3
import cmath, json, math, sys
import numpy as np
from scipy.optimize import root


def cmat(obj): return np.array([[complex(*z) for z in row] for row in obj],complex)
def cpair(z): return [float(z.real),float(z.imag)]
def matparts(A): return ([[float(z.real) for z in row] for row in A],[[float(z.imag) for z in row] for row in A])

def load_problem(data):
    p=dict(data)
    p['_A0']=cmat(data['A0']['base']); p['_Au']=cmat(data['A0']['u_slope']); p['_Av']=cmat(data['A0']['v_slope'])
    p['_delays']=[(float(d['tau']),cmat(d['A'])) for d in data['delays']]
    return p

def parts(p,u,v,z):
    n=p['dimension']; I=np.eye(n,dtype=complex)
    F=z*I-p['_A0']-u*p['_Au']-v*p['_Av']; Fz=I.copy(); Fzz=np.zeros_like(F)
    for tau,A in p['_delays']:
        e=np.exp(-tau*z); F-=e*A; Fz+=tau*e*A; Fzz-=tau*tau*e*A
    return F,Fz,Fzz,-p['_Au'],-p['_Av']

def detv(p,u,v,z): return np.linalg.det(parts(p,u,v,z)[0])
def detz(p,u,v,z):
    F,Fz,*_=parts(p,u,v,z)
    n=F.shape[0]
    # Jacobi formula through the adjugate, valid at singular matrices.
    adj=np.zeros_like(F)
    for i in range(n):
        for j in range(n):
            M=np.delete(np.delete(F,j,axis=0),i,axis=1)
            adj[i,j]=((-1)**(i+j))*np.linalg.det(M)
    return np.trace(adj@Fz)

def deg_eq(p,x):
    u,v,xr,xi=x; z=complex(xr,xi); d=detv(p,u,v,z); dz=detz(p,u,v,z)
    return np.array([d.real,d.imag,dz.real,dz.imag],float)

def solve_degeneracy(p,b):
    uc=(b['u_min']+b['u_max'])/2; vc=(b['v_min']+b['v_max'])/2
    xc=(b['real_min']+b['real_max'])/2; yc=(b['imag_min']+b['imag_max'])/2
    starts=[]
    for fu in [0.25,0.5,0.75]:
      for fv in [0.25,0.5,0.75]:
       for fx in [0.30,0.65]:
        for fy in [0.30,0.65]:
         starts.append([b['u_min']+fu*(b['u_max']-b['u_min']), b['v_min']+fv*(b['v_max']-b['v_min']),
                        b['real_min']+fx*(b['real_max']-b['real_min']), b['imag_min']+fy*(b['imag_max']-b['imag_min'])])
    starts.insert(0,[uc,vc,xc,yc])
    best=None
    for s in starts:
        r=root(lambda q:deg_eq(p,q),s,method='hybr',options={'xtol':1e-11,'maxfev':1000})
        x=r.x; res=np.linalg.norm(deg_eq(p,x),np.inf)
        inside=(b['u_min']-1e-7<=x[0]<=b['u_max']+1e-7 and b['v_min']-1e-7<=x[1]<=b['v_max']+1e-7 and
                b['real_min']-1e-7<=x[2]<=b['real_max']+1e-7 and b['imag_min']-1e-7<=x[3]<=b['imag_max']+1e-7)
        if inside and (best is None or res<best[0]): best=(res,x)
        if inside and res<1e-9: break
    if best is None or best[0]>2e-7: raise RuntimeError(f'could not isolate degeneracy, residual={None if best is None else best[0]}')
    u,v,xr,xi=best[1]; z=complex(xr,xi)
    # one polish with lm often improves the finite-difference derivative root.
    r=root(lambda q:deg_eq(p,q),[u,v,z.real,z.imag],method='lm',options={'ftol':1e-13,'xtol':1e-13,'gtol':1e-13,'maxiter':2000})
    u,v,xr,xi=r.x; return float(u),float(v),complex(xr,xi)

def canonical_vec(x):
    x=np.asarray(x,complex); x=x/np.linalg.norm(x); k=int(np.argmax(np.abs(x))); x*=np.exp(-1j*np.angle(x[k]));
    if x[k].real<0: x=-x
    return x

def classify_and_data(p,u,v,z):
    F,Fz,Fzz,Fu,Fv=parts(p,u,v,z); U,s,Vh=np.linalg.svd(F)
    rel=s/max(s[0],1e-300); nullity=int(np.sum(rel<2e-7))
    if nullity>=2:
        X=Vh.conj().T[:,-2:]; P=X@X.conj().T
        return 'semisimple',2,P,None,None,None
    X=Vh.conj().T[:,-1:]; P=X@X.conj().T; x0=canonical_vec(X[:,0]); y=canonical_vec(U[:,-1])
    n=len(x0); M=np.zeros((n+1,n+1),complex); M[:n,:n]=F; M[:n,n]=y; M[n,:n]=x0.conj(); rhs=np.zeros(n+1,complex); rhs[:n]=-Fz@x0
    sol=np.linalg.solve(M,rhs); x1=sol[:n]; x1-=x0*np.vdot(x0,x1)
    return 'exceptional',1,P,x0,x1,y

def principal_sqrt(z):
    w=cmath.sqrt(z)
    if w.real < -1e-14 or (abs(w.real)<=1e-14 and w.imag<0): w=-w
    return w

def puiseux(p,u,v,z,x0,x1,y,d):
    F,Fz,Fzz,Fu,Fv=parts(p,u,v,z); Fp=d[0]*Fu+d[1]*Fv
    den=np.vdot(y,Fz@x1+0.5*Fzz@x0); num=np.vdot(y,Fp@x0)
    return principal_sqrt(-num/den)

def moments(p,u,v,z0,r,N):
    n=p['dimension']; M0=np.zeros((n,n),complex); M1=np.zeros_like(M0)
    for j in range(N):
        th=2*math.pi*j/N; dz=r*cmath.exp(1j*th); R=np.linalg.inv(parts(p,u,v,z0+dz)[0])
        M0+=dz*R/N; M1+=dz*dz*R/N
    return M0,M1

def polish(p,u,v,z):
    for _ in range(80):
        f=detv(p,u,v,z); h=1.5e-6*(1+abs(z)); fp=(detv(p,u,v,z+h)-detv(p,u,v,z-h))/(2*h)
        if abs(fp)<1e-16: break
        dz=f/fp
        if abs(dz)>0.45: dz*=0.45/abs(dz)
        z-=dz
        if abs(dz)<2e-13*(1+abs(z)): break
    return z

def local_pair(p,u,v,z0,r):
    roots=[]
    for rad in [0.25*r,0.50*r,0.78*r,0.95*r]:
        for j in range(36):
            z=polish(p,u,v,z0+rad*cmath.exp(2j*math.pi*(j+.19)/36))
            if abs(z-z0)<=r and abs(detv(p,u,v,z))<2e-7 and all(abs(z-w)>2e-6 for w in roots): roots.append(z)
        if len(roots)>=2: break
    roots=sorted(roots,key=lambda z:(abs(z-z0),z.real,z.imag))[:2]
    if len(roots)!=2: raise RuntimeError(f'local root pair not found: {len(roots)}')
    return roots

def loop_trace(p,u0,v0,z0,pr,samples,sr):
    trace=[]; prev=None; init=None
    for j in range(samples+1):
        th=2*math.pi*j/samples; u=u0+pr*math.cos(th); v=v0+pr*math.sin(th); roots=local_pair(p,u,v,z0,sr)
        if prev is None:
            roots=sorted(roots,key=lambda z:(z.real,z.imag)); init=list(roots)
        else:
            a,b=roots
            if abs(prev[0]-a)+abs(prev[1]-b)>abs(prev[0]-b)+abs(prev[1]-a): roots=[b,a]
        trace.append({'theta':float(th),'roots':[cpair(roots[0]),cpair(roots[1])]}); prev=list(roots)
    cid=abs(prev[0]-init[0])+abs(prev[1]-init[1]); csw=abs(prev[0]-init[1])+abs(prev[1]-init[0]); perm=[0,1] if cid<=csw else [1,0]
    return trace,perm

def boundary_count(p,u,v,region,N=1600):
    x0,x1,y0,y1=region['real_min'],region['real_max'],region['imag_min'],region['imag_max']; per=N//4; pts=[]
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x0+(x1-x0)*t,y0))
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x1,y0+(y1-y0)*t))
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x1-(x1-x0)*t,y1))
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x0,y1-(y1-y0)*t))
    vals=np.array([detv(p,u,v,z) for z in pts]); ph=np.unwrap(np.angle(vals)); total=ph[-1]-ph[0]+np.angle(vals[0]/vals[-1]); return int(round(total/(2*math.pi)))

def solve(data):
    p=load_problem(data); out={'degeneracies':[],'root_counts':[]}
    rr=float(data['resolvent_contour']['radius']); rn=int(data['resolvent_contour']['samples']); pr=float(data['loop']['parameter_radius']); ls=int(data['loop']['samples']); sr=float(data['loop']['spectral_radius'])
    for i,b in enumerate(data['degeneracy_boxes']):
        u,v,z=solve_degeneracy(p,b); kind,nullity,P,x0,x1,y=classify_and_data(p,u,v,z); M0,M1=moments(p,u,v,z,rr,rn); loop,perm=loop_trace(p,u,v,z,pr,ls,sr)
        Pr,Pi=matparts(P); m0r,m0i=matparts(M0); m1r,m1i=matparts(M1)
        row={'id':f'd{i:03d}','kind':kind,'u':u,'v':v,'z_real':float(z.real),'z_imag':float(z.imag),'nullity':nullity,
             'projector_real':Pr,'projector_imag':Pi,'resolvent_m0_real':m0r,'resolvent_m0_imag':m0i,'resolvent_m1_real':m1r,'resolvent_m1_imag':m1i,
             'loop':loop,'monodromy':perm}
        if kind=='exceptional':
            row['jordan']={'x0_real':[float(q.real) for q in x0],'x0_imag':[float(q.imag) for q in x0],'x1_real':[float(q.real) for q in x1],'x1_imag':[float(q.imag) for q in x1]}
            row['puiseux']=[]
            for d in data['puiseux_directions']:
                c=puiseux(p,u,v,z,x0,x1,y,d); row['puiseux'].append({'du':float(d[0]),'dv':float(d[1]),'c_real':float(c.real),'c_imag':float(c.imag)})
        else:
            row['jordan']=None; row['puiseux']=[]
        out['degeneracies'].append(row)
    for q in data['count_probes']:
        out['root_counts'].append({'u':float(q['u']),'v':float(q['v']),'count':boundary_count(p,float(q['u']),float(q['v']),data['spectral_region'])})
    return out

def main():
    if len(sys.argv)!=3: raise SystemExit('usage: solver.py INPUT_JSON OUTPUT_JSON')
    data=json.load(open(sys.argv[1])); out=solve(data); json.dump(out,open(sys.argv[2],'w'),separators=(',',':')); open(sys.argv[2],'a').write('\n')
if __name__=='__main__': main()
