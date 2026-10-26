#!/usr/bin/env python3
import cmath, json, math, pathlib, random
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
CASES = ROOT / 'tests' / 'cases'
GOLD = ROOT / 'tests' / 'goldens.json'

def cpair(z): return [float(np.real(z)), float(np.imag(z))]
def cmatrix(A): return [[cpair(z) for z in row] for row in A]

def unitary(seed,n):
    rng=np.random.default_rng(seed); Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); Q,R=np.linalg.qr(Z)
    d=np.diag(R); ph=np.where(np.abs(d)>0,d/np.abs(d),1); return Q@np.diag(np.conj(ph))

def newton_scalar(fun,dfun,z0):
    z=complex(z0)
    for _ in range(100):
        f=fun(z); df=dfun(z)
        if abs(df)<1e-14: break
        dz=f/df
        if abs(dz)>0.8: dz*=0.8/abs(dz)
        z-=dz
        if abs(dz)<2e-14*(1+abs(z)): break
    return z

def build_case(seed,name):
    rng=random.Random(seed); n=4
    ue=0.30+0.04*rng.random(); ve=0.30+0.04*rng.random(); ud=0.67+0.05*rng.random(); vd=0.66+0.05*rng.random()
    zep=complex(-0.48-0.06*rng.random(),2.15+0.24*rng.random())
    zdec=complex(-0.74-0.05*rng.random(),5.00+0.28*rng.random())
    A00=np.zeros((n,n),complex); Au=np.zeros_like(A00); Av=np.zeros_like(A00); dterms=[]
    # EP2 block, indices 0,1.
    tau1=0.43+0.04*rng.random(); q1=complex(0.23+0.03*rng.random(),0.05+0.015*rng.random()); c1=complex(-0.12,0.07)
    a=0.75+0.06*rng.random(); b=0.88+0.05*rng.random(); k=0.62+0.06*rng.random()
    lam=zep-c1-q1*cmath.exp(-tau1*zep)
    A00[:2,:2]=np.array([[c1+lam-a*ue,1],[-b*ve-1j*k*ue,c1+lam+a*ue]],complex)
    Au[:2,:2]=np.array([[a,0],[1j*k,-a]],complex); Av[:2,:2]=np.array([[0,0],[b,0]],complex)
    D=np.zeros((n,n),complex); D[:2,:2]=q1*np.eye(2); dterms.append((tau1,D))
    # Semisimple double root from two independent scalar nonlinear branches, indices 2,3.
    for idx in [2,3]:
        tau=0.27+0.06*(idx-2)+0.02*rng.random(); q=complex(0.15+0.025*rng.random(),(-1 if idx==2 else 1)*(0.025+0.01*rng.random()))
        c=complex(-0.03+0.02*(idx-2),-0.045+0.025*(idx-2))
        pu=complex((0.34 if idx==2 else -0.29)+0.03*rng.random(),(0.22 if idx==2 else 0.31)+0.03*rng.random())
        pv=complex((-0.27 if idx==2 else 0.38)+0.03*rng.random(),(0.30 if idx==2 else -0.20)+0.03*rng.random())
        target=zdec-c-q*cmath.exp(-tau*zdec); m0=target-pu*ud-pv*vd
        A00[idx,idx]=c+m0; Au[idx,idx]=pu; Av[idx,idx]=pv
        D=np.zeros((n,n),complex); D[idx,idx]=q; dterms.append((tau,D))
    Q=unitary(seed+991,n); A00=Q@A00@Q.conj().T; Au=Q@Au@Q.conj().T; Av=Q@Av@Q.conj().T; dterms=[(t,Q@D@Q.conj().T) for t,D in dterms]
    truth=[{'kind':'exceptional','u':ue,'v':ve,'z':zep},{'kind':'semisimple','u':ud,'v':vd,'z':zdec}]
    truth.sort(key=lambda e:(e['u'],e['v']))
    boxes=[]
    for t in truth:
        u,v,z=t['u'],t['v'],t['z']
        boxes.append({'u_min':u-0.065,'u_max':u+0.105,'v_min':v-0.095,'v_max':v+0.075,
                      'real_min':z.real-0.17,'real_max':z.real+0.27,'imag_min':z.imag-0.34,'imag_max':z.imag+0.22})
    payload={
        'dimension':n,
        'A0':{'base':cmatrix(A00),'u_slope':cmatrix(Au),'v_slope':cmatrix(Av)},
        'delays':[{'tau':float(t),'A':cmatrix(D)} for t,D in dterms],
        'parameter_domain':{'u_min':0.0,'u_max':1.0,'v_min':0.0,'v_max':1.0},
        'spectral_region':{'real_min':-1.8,'real_max':0.55,'imag_min':-6.6,'imag_max':6.6},
        'degeneracy_boxes':boxes,
        'loop':{'parameter_radius':0.028,'samples':16,'spectral_radius':0.34},
        'resolvent_contour':{'radius':0.072,'samples':192},
        'puiseux_directions':[[1.0,0.0],[0.0,1.0]],
        'count_probes':[{'u':0.08,'v':0.08},{'u':0.50,'v':0.14},{'u':0.47,'v':0.88},{'u':0.92,'v':0.91}],
        'guarantees':{
            'one_double_root_per_box':True,'double_roots_are_exactly_ep2_or_semisimple':True,'no_triple_roots':True,
            'local_pair_isolated_within_spectral_radius':True,'loop_topology_stable':True,
            'resolvent_contour_contains_only_the_box_double_root':True,'minimum_box_parameter_boundary_clearance':0.06
        }
    }
    return payload,truth

def decode_mat(obj): return np.array([[complex(*z) for z in row] for row in obj],complex)
def F_parts(case,u,v,z):
    n=case['dimension']; I=np.eye(n,dtype=complex); A0=decode_mat(case['A0']['base']); Au=decode_mat(case['A0']['u_slope']); Av=decode_mat(case['A0']['v_slope'])
    F=z*I-A0-u*Au-v*Av; Fz=I.copy(); Fzz=np.zeros_like(F)
    for d in case['delays']:
        tau=float(d['tau']); A=decode_mat(d['A']); e=np.exp(-tau*z); F-=e*A; Fz+=tau*e*A; Fzz-=tau*tau*e*A
    return F,Fz,Fzz,-Au,-Av

def canonical_vec(x):
    x=np.asarray(x,complex); x=x/np.linalg.norm(x); k=int(np.argmax(np.abs(x))); x*=np.exp(-1j*np.angle(x[k]));
    if x[k].real<0: x=-x
    return x

def projector_and_chain(case,u,v,z,kind):
    F,Fz,Fzz,Fu,Fv=F_parts(case,u,v,z); U,s,Vh=np.linalg.svd(F)
    if kind=='exceptional':
        x0=canonical_vec(Vh.conj().T[:,-1]); P=np.outer(x0,x0.conj()); n=len(x0); y=canonical_vec(U[:,-1])
        M=np.zeros((n+1,n+1),complex); M[:n,:n]=F; M[:n,n]=y; M[n,:n]=x0.conj(); rhs=np.zeros(n+1,complex); rhs[:n]=-Fz@x0
        x1=np.linalg.solve(M,rhs)[:n]; x1-=x0*np.vdot(x0,x1); return P,x0,x1,y
    X=Vh.conj().T[:,-2:]; return X@X.conj().T,None,None,None

def principal_sqrt(z):
    w=cmath.sqrt(z)
    if w.real<-1e-14 or (abs(w.real)<=1e-14 and w.imag<0): w=-w
    return w

def puiseux(case,u,v,z,x0,x1,y,d):
    F,Fz,Fzz,Fu,Fv=F_parts(case,u,v,z); Fp=d[0]*Fu+d[1]*Fv
    return principal_sqrt(-np.vdot(y,Fp@x0)/np.vdot(y,Fz@x1+0.5*Fzz@x0))

def moments(case,u,v,z0,r,N):
    n=case['dimension']; M0=np.zeros((n,n),complex); M1=np.zeros_like(M0)
    for j in range(N):
        th=2*math.pi*j/N; dz=r*cmath.exp(1j*th); R=np.linalg.inv(F_parts(case,u,v,z0+dz)[0]); M0+=dz*R/N; M1+=dz*dz*R/N
    return M0,M1

def detfun(case,u,v,z): return np.linalg.det(F_parts(case,u,v,z)[0])
def polish(case,u,v,z):
    for _ in range(80):
        f=detfun(case,u,v,z); h=1.5e-6*(1+abs(z)); fp=(detfun(case,u,v,z+h)-detfun(case,u,v,z-h))/(2*h)
        if abs(fp)<1e-16: break
        dz=f/fp
        if abs(dz)>0.45: dz*=0.45/abs(dz)
        z-=dz
        if abs(dz)<2e-13*(1+abs(z)): break
    return z

def local_pair(case,u,v,z0,r):
    roots=[]
    for rad in [0.25*r,0.5*r,0.8*r,0.96*r]:
        for j in range(40):
            z=polish(case,u,v,z0+rad*cmath.exp(2j*math.pi*(j+.31)/40))
            if abs(z-z0)<=r and abs(detfun(case,u,v,z))<2e-7 and all(abs(z-w)>2e-6 for w in roots): roots.append(z)
        if len(roots)>=2: break
    roots=sorted(roots,key=lambda z:(abs(z-z0),z.real,z.imag))[:2]
    if len(roots)!=2: raise RuntimeError(f'local pair {len(roots)}')
    return roots

def loop_trace(case,u0,v0,z0,pr,samples,sr):
    trace=[]; prev=None; init=None
    for j in range(samples+1):
        th=2*math.pi*j/samples; roots=local_pair(case,u0+pr*math.cos(th),v0+pr*math.sin(th),z0,sr)
        if prev is None: roots=sorted(roots,key=lambda z:(z.real,z.imag)); init=list(roots)
        else:
            a,b=roots
            if abs(prev[0]-a)+abs(prev[1]-b)>abs(prev[0]-b)+abs(prev[1]-a): roots=[b,a]
        trace.append({'theta':float(th),'roots':[cpair(roots[0]),cpair(roots[1])]}); prev=list(roots)
    return trace,([0,1] if abs(prev[0]-init[0])+abs(prev[1]-init[1])<=abs(prev[0]-init[1])+abs(prev[1]-init[0]) else [1,0])

def boundary_count(case,u,v,region,N=3200):
    x0,x1,y0,y1=region['real_min'],region['real_max'],region['imag_min'],region['imag_max']; per=N//4; pts=[]
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x0+(x1-x0)*t,y0))
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x1,y0+(y1-y0)*t))
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x1-(x1-x0)*t,y1))
    for t in np.linspace(0,1,per,endpoint=False): pts.append(complex(x0,y1-(y1-y0)*t))
    vals=np.array([detfun(case,u,v,z) for z in pts]); ph=np.unwrap(np.angle(vals)); total=ph[-1]-ph[0]+np.angle(vals[0]/vals[-1]); return int(round(total/(2*math.pi)))
def matparts(A): return ([[float(z.real) for z in row] for row in A],[[float(z.imag) for z in row] for row in A])

def golden(case,truth):
    out={'degeneracies':[],'root_counts':[]}; pr=case['loop']['parameter_radius']; ls=case['loop']['samples']; sr=case['loop']['spectral_radius']; rr=case['resolvent_contour']['radius']; rn=case['resolvent_contour']['samples']
    for i,t in enumerate(truth):
        kind,u,v,z=t['kind'],t['u'],t['v'],t['z']; P,x0,x1,y=projector_and_chain(case,u,v,z,kind); M0,M1=moments(case,u,v,z,rr,rn); loop,perm=loop_trace(case,u,v,z,pr,ls,sr)
        Pr,Pi=matparts(P); m0r,m0i=matparts(M0); m1r,m1i=matparts(M1)
        row={'id':f'd{i:03d}','kind':kind,'u':u,'v':v,'z_real':z.real,'z_imag':z.imag,'nullity':1 if kind=='exceptional' else 2,
             'projector_real':Pr,'projector_imag':Pi,'resolvent_m0_real':m0r,'resolvent_m0_imag':m0i,'resolvent_m1_real':m1r,'resolvent_m1_imag':m1i,'loop':loop,'monodromy':perm}
        if kind=='exceptional':
            row['jordan']={'x0_real':[float(q.real) for q in x0],'x0_imag':[float(q.imag) for q in x0],'x1_real':[float(q.real) for q in x1],'x1_imag':[float(q.imag) for q in x1]}
            row['puiseux']=[]
            for d in case['puiseux_directions']:
                c=puiseux(case,u,v,z,x0,x1,y,d); row['puiseux'].append({'du':d[0],'dv':d[1],'c_real':c.real,'c_imag':c.imag})
        else: row['jordan']=None; row['puiseux']=[]
        out['degeneracies'].append(row)
    for p in case['count_probes']: out['root_counts'].append({'u':p['u'],'v':p['v'],'count':boundary_count(case,p['u'],p['v'],case['spectral_region'])})
    return out

def main():
    CASES.mkdir(parents=True,exist_ok=True); allg={}
    for name,seed in [('case_a',1301),('case_b',2311),('case_c',3413),('case_d',4517),('case_e',5623)]:
        case,truth=build_case(seed,name); g=golden(case,truth); (CASES/f'{name}.json').write_text(json.dumps(case,separators=(',',':'))+'\n'); allg[name]=g
        print(name,[(r['kind'],round(r['u'],4),round(r['v'],4),round(r['z_real'],4),round(r['z_imag'],4),r['monodromy']) for r in g['degeneracies']],g['root_counts'])
    GOLD.write_text(json.dumps(allg,separators=(',',':'))+'\n')
if __name__=='__main__': main()
