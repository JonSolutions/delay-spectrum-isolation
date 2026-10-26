import json, math, os, pathlib, signal, subprocess, tempfile, time, shutil, sys
import numpy as np
import pytest

SOURCE=pathlib.Path('/app/epatlas/solver.py')
CASES=pathlib.Path('/tests/cases')
GOLDENS=json.loads(pathlib.Path('/tests/goldens.json').read_text())
UID=10001; GID=10001; RUN_LIMIT=15.0
LOC_TOL=3e-5; Z_TOL=4e-5; PROJ_TOL=3e-4; MOMENT_TOL=9e-4; LOOP_TOL=3e-4; PUIS_TOL=4e-3


def _proc_info(pid):
    try:
        status=pathlib.Path(f'/proc/{pid}/status').read_text(errors='ignore'); stat=pathlib.Path(f'/proc/{pid}/stat').read_text(errors='ignore').split()
        uid_line=next(x for x in status.splitlines() if x.startswith('Uid:')); return int(uid_line.split()[2]),stat[2],int(stat[4])
    except Exception: return None

def _candidate_processes(pgid=None):
    out=[]
    for e in pathlib.Path('/proc').iterdir():
        if not e.name.isdigit(): continue
        x=_proc_info(int(e.name))
        if x is None: continue
        euid,state,g=x
        if euid!=UID or state=='Z' or (pgid is not None and g!=pgid): continue
        out.append(int(e.name))
    return out

def _kill_uid():
    for _ in range(3):
        ps=_candidate_processes()
        if not ps: return
        for pid in ps:
            try: os.kill(pid,signal.SIGKILL)
            except Exception: pass
        time.sleep(.01)

def _run(cmd,timeout,cwd):
    env={'PATH':'/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin','HOME':str(cwd),'TMPDIR':str(cwd),'LANG':'C.UTF-8','LC_ALL':'C.UTF-8','PYTHONNOUSERSITE':'1'}
    full=['setpriv','--no-new-privs',f'--reuid={UID}',f'--regid={GID}','--clear-groups',*cmd]
    p=subprocess.Popen(full,cwd=str(cwd),env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True,close_fds=True)
    timed=False
    try: so,se=p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        timed=True
        try: os.killpg(p.pid,signal.SIGKILL)
        except Exception: pass
        _kill_uid(); so,se=p.communicate()
    finally:
        try: os.killpg(p.pid,signal.SIGKILL)
        except Exception: pass
        _kill_uid()
    return p.returncode,so,se,timed

@pytest.fixture(scope='session',autouse=True)
def artifact():
    assert SOURCE.is_file(),'required artifact /app/epatlas/solver.py is missing'
    os.chown(SOURCE,0,0); os.chmod(SOURCE,0o444)

def invoke(case):
    d=pathlib.Path(tempfile.mkdtemp(prefix='epatlas_',dir='/tmp'))
    try:
        inp=d/'input.json'; out=d/'output.json'; inp.write_text(json.dumps(case,separators=(',',':')))
        os.chown(d,UID,GID); os.chmod(d,0o700); os.chown(inp,UID,GID); os.chmod(inp,0o600)
        t=time.monotonic(); rc,so,se,to=_run([sys.executable,str(SOURCE),str(inp),str(out)],RUN_LIMIT,d); elapsed=time.monotonic()-t
        assert not to,f'candidate exceeded {RUN_LIMIT:.1f}s runtime limit'; assert rc==0,f'candidate exited {rc}\nstdout:\n{so}\nstderr:\n{se}'; assert elapsed<=RUN_LIMIT
        assert out.is_file(),'candidate did not create OUTPUT_JSON'; raw=out.read_text(); assert 'NaN' not in raw and 'Infinity' not in raw
        return json.loads(raw)
    finally: shutil.rmtree(d,ignore_errors=True)

def finite(x): return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(float(x))
def cmat(obj): return np.array([[complex(*z) for z in row] for row in obj],complex)
def decode_parts(case):
    A0=cmat(case['A0']['base']); Au=cmat(case['A0']['u_slope']); Av=cmat(case['A0']['v_slope']); D=[(float(x['tau']),cmat(x['A'])) for x in case['delays']]
    return A0,Au,Av,D

def parts(case,u,v,z):
    A0,Au,Av,D=decode_parts(case); n=case['dimension']; F=z*np.eye(n,dtype=complex)-A0-u*Au-v*Av; Fz=np.eye(n,dtype=complex); Fzz=np.zeros_like(F)
    for tau,A in D:
        e=np.exp(-tau*z); F-=e*A; Fz+=tau*e*A; Fzz-=tau*tau*e*A
    return F,Fz,Fzz,-Au,-Av

def principal_sqrt(z):
    w=np.sqrt(z+0j)
    if w.real < -1e-14 or (abs(w.real)<=1e-14 and w.imag<0): w=-w
    return complex(w)

def matrix_from(row,prefix): return np.array(row[prefix+'_real'],float)+1j*np.array(row[prefix+'_imag'],float)
def vec(row,rk,ik): return np.array(row[rk],float)+1j*np.array(row[ik],float)

def schema(case,got):
    assert isinstance(got,dict) and set(got)=={'degeneracies','root_counts'}
    assert isinstance(got['degeneracies'],list) and len(got['degeneracies'])==len(case['degeneracy_boxes'])
    n=case['dimension']
    for i,d in enumerate(got['degeneracies']):
        keys={'id','kind','u','v','z_real','z_imag','nullity','projector_real','projector_imag','resolvent_m0_real','resolvent_m0_imag','resolvent_m1_real','resolvent_m1_imag','jordan','puiseux','loop','monodromy'}
        assert isinstance(d,dict) and set(d)==keys; assert d['id']==f'd{i:03d}'; assert d['kind'] in {'exceptional','semisimple'}; assert d['nullity'] in {1,2}
        assert all(finite(d[k]) for k in ['u','v','z_real','z_imag'])
        for pre in ['projector','resolvent_m0','resolvent_m1']:
            R=d[pre+'_real']; I=d[pre+'_imag']; assert len(R)==n and len(I)==n and all(len(x)==n for x in R+I); assert all(finite(x) for row in R+I for x in row)
        assert isinstance(d['puiseux'],list); assert isinstance(d['loop'],list) and len(d['loop'])==case['loop']['samples']+1; assert d['monodromy'] in ([0,1],[1,0])
        for l in d['loop']:
            assert set(l)=={'theta','roots'} and finite(l['theta']) and len(l['roots'])==2 and all(len(z)==2 and all(finite(q) for q in z) for z in l['roots'])
        if d['kind']=='exceptional':
            assert isinstance(d['jordan'],dict) and set(d['jordan'])=={'x0_real','x0_imag','x1_real','x1_imag'}
            assert all(len(d['jordan'][k])==n for k in d['jordan']) and all(finite(x) for k in d['jordan'] for x in d['jordan'][k])
            assert len(d['puiseux'])==len(case['puiseux_directions'])
        else:
            assert d['jordan'] is None and d['puiseux']==[]
    assert isinstance(got['root_counts'],list) and len(got['root_counts'])==len(case['count_probes'])
    for r,q in zip(got['root_counts'],case['count_probes']): assert set(r)=={'u','v','count'} and finite(r['u']) and finite(r['v']) and isinstance(r['count'],int) and not isinstance(r['count'],bool) and abs(r['u']-q['u'])<1e-12 and abs(r['v']-q['v'])<1e-12

def check_case(name,case,got):
    gold=GOLDENS[name]; schema(case,got)
    for d,e,b in zip(got['degeneracies'],gold['degeneracies'],case['degeneracy_boxes']):
        assert d['kind']==e['kind']; assert d['nullity']==e['nullity']; assert abs(d['u']-e['u'])<=LOC_TOL; assert abs(d['v']-e['v'])<=LOC_TOL; assert abs(complex(d['z_real'],d['z_imag'])-complex(e['z_real'],e['z_imag']))<=Z_TOL
        assert b['u_min']<=d['u']<=b['u_max'] and b['v_min']<=d['v']<=b['v_max'] and b['real_min']<=d['z_real']<=b['real_max'] and b['imag_min']<=d['z_imag']<=b['imag_max']
        for pre in ['projector','resolvent_m0','resolvent_m1']:
            A=matrix_from(d,pre); B=matrix_from(e,pre); tol=PROJ_TOL if pre=='projector' else MOMENT_TOL; assert np.max(np.abs(A-B))<=tol,f'{d["id"]} {pre} mismatch'
        assert d['monodromy']==e['monodromy']
        for la,lb in zip(d['loop'],e['loop']):
            assert abs(la['theta']-lb['theta'])<1e-10
            for za,zb in zip(la['roots'],lb['roots']): assert abs(complex(*za)-complex(*zb))<=LOOP_TOL,f'{d["id"]} loop branch mismatch'
        u,v,z=float(d['u']),float(d['v']),complex(d['z_real'],d['z_imag']); F,Fz,Fzz,Fu,Fv=parts(case,u,v,z)
        s=np.linalg.svd(F,compute_uv=False); assert s[-1] <= 2e-5*(1+s[0])
        if d['kind']=='exceptional':
            assert s[-2] >= 2e-4*max(s[0],1e-12),'exceptional point must have one-dimensional nullspace'
            j=d['jordan']; x0=vec(j,'x0_real','x0_imag'); x1=vec(j,'x1_real','x1_imag'); assert abs(np.linalg.norm(x0)-1)<=3e-5; k=int(np.argmax(np.abs(x0))); assert abs(x0[k].imag)<=3e-5 and x0[k].real>=-3e-5; assert np.linalg.norm(F@x0)<=4e-5*(1+np.linalg.norm(F)); assert np.linalg.norm(F@x1+Fz@x0)<=8e-4*(1+np.linalg.norm(Fz)); assert abs(np.vdot(x0,x1))<=8e-5
            U,sv,Vh=np.linalg.svd(F); y=U[:,-1]; den=np.vdot(y,Fz@x1+0.5*Fzz@x0)
            for row,direction in zip(d['puiseux'],case['puiseux_directions']):
                assert set(row)=={'du','dv','c_real','c_imag'} and all(finite(row[k]) for k in row); assert abs(row['du']-direction[0])<1e-12 and abs(row['dv']-direction[1])<1e-12
                Fp=direction[0]*Fu+direction[1]*Fv; expected=principal_sqrt(-np.vdot(y,Fp@x0)/den); gotc=complex(row['c_real'],row['c_imag']); assert abs(gotc-expected)<=PUIS_TOL*(1+abs(expected))
        else:
            assert s[-2] <= 3e-5*(1+s[0]),'semisimple double root must have a two-dimensional nullspace'
    for r,e in zip(got['root_counts'],gold['root_counts']): assert r['count']==e['count']

@pytest.mark.parametrize('name',sorted(GOLDENS))
def test_scientific(name):
    case=json.loads((CASES/f'{name}.json').read_text()); got=invoke(case); check_case(name,case,got)

def test_determinism():
    case=json.loads((CASES/'case_c.json').read_text()); a=invoke(case); b=invoke(case); assert a==b
