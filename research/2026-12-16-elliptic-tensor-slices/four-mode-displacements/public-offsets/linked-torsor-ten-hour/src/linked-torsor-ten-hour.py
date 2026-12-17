"""One-off, resumable dual-worker linked-torsor experiment on a pinned synthetic panel."""
import datetime as dt
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import subprocess
import sys
import time
from runpy import run_path

HERE = Path(__file__).resolve().parent
RUN = HERE.parent if HERE.name == 'src' else HERE/'linked-torsor-ten-hour'
SRC = RUN/'src'
SELF = Path(__file__).name
DEPS = ('torsor-even-linked.py','torsor-linked-twist-self-bsgs.py','torsor-linked-twist.py',
        'torsor-tensor-bilinear.py','torsor-affine-center-menu.py','torsor-centered-power.py',
        'torsor-coordinate-jump.py','torsor-coordinate-walk.py','torsor-tensor-bilinear-native-grade.py')
LIMIT = 36000
WORKERS = 2
W = 128
BOUNDS = (255,2047,8191)
PREFIX = 'matched-torsor-ten-hour-dec17-v1-'
THREAD_ENV = {'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','VECLIB_MAXIMUM_THREADS':'1',
              'MKL_NUM_THREADS':'1','LC_ALL':'C','PATH':'/usr/bin:/bin'}


def utc(t=None):
    return dt.datetime.fromtimestamp(time.time() if t is None else t,dt.timezone.utc).isoformat(timespec='milliseconds')


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def atomic(path,obj):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w') as f:
        json.dump(obj,f,indent=2)
        f.write('\n'); f.flush(); os.fsync(f.fileno())
    os.replace(tmp,path)


def freeze():
    rows=json.loads((HERE/'ordinary-critical-cross-slice-freeze.json').read_bytes())['rows']
    assert len(rows)==len({n for _,_,n in rows})==28
    assert all(family=='matched' and label==f'matched-hard-{i}' for i,(family,label,n) in enumerate(rows))
    RUN.mkdir(exist_ok=False)
    SRC.mkdir()
    for name in (*DEPS,SELF):
        shutil.copyfile(HERE/name,SRC/name)
    manifest=dict(created_utc=utc(),wall_seconds=LIMIT,workers=WORKERS,worker_threads=1,
        rows=rows,width=W,B1_cycle=BOUNDS,clock='2^16*lcm(odd integers <= B1)',
        order='index t from zero: modulus row t%28, B1 from cycle indexed by floor(t/28)%3',
        seed_prefix=PREFIX,seed='new literal textual seed prefix followed by decimal task index, in both archived SHAKE streams',
        scope='28 matched synthetic control moduli only, no disclosed factors. Stop on first verified proper divisor (including construction and chart guards).',
        comparator='For each lane 128 babies at 2e*i and 128 giants at 2e*256*j. Linked 128-by-128 odd-multiple rectangle at e. Same candidate-pair cap per bank. Count each of the three banks separately.',
        replay='On first positive terminate further discovery; isolated deterministic rerun with exact division and independent affine finite-field check of field-level witness.',
        source_sha256={p.name:digest(p) for p in sorted(SRC.glob('*.py'))})
    atomic(RUN/'freeze.json',manifest)


def clock_value(bound):
    return (1<<16)*math.lcm(*range(1,bound+1,2))


def worker(n,i):
    from flint import fmpz, ctx
    ctx.threads=1
    g=run_path(str(HERE/'torsor-even-linked.py'))
    seed=PREFIX+str(i)
    bound=BOUNDS[(i//28)%len(BOUNDS)]
    e=clock_value(bound)
    t=time.process_time()
    setup,chart=g['SELF']['origins'](n,seed)
    out=dict(seed=seed,B1=bound,curve_id=None,linked_cells=0,aligned_cells=0,left_self_cells=0,
             right_self_cells=0,hits=[],canonical_checks=0)
    def hit(tag,factor,detail):
        f=int(factor)
        if 1<f<n:
            assert n%f==0 and f*(n//f)==n
            out['hits'].append(dict(kind=tag,factor=str(f),cofactor=str(n//f),detail=detail))
    for v in setup: hit('setup',v,{})
    if chart is not None:
        A,C,P,lam,Q,z=chart
        out['curve_id']=hashlib.sha256(f'{A}|{C}|{P}|{lam}|{Q}'.encode()).hexdigest()
        out['torsor_id']=hashlib.sha256(f'{A}|{C}'.encode()).hexdigest()
        R=fmpz(n)
        data=[]
        for side,F,G,T in [('left',A,C,P),('right',lam*A%n,lam*lam*C%n,Q)]:
            mult=g['J']['multiplier'](R,fmpz(F),fmpz(G),*map(fmpz,T))[0]
            entries,rec=g['lane'](n,F,G,T,mult(e))
            data.append(entries)
            out[side+'_self_cells']=rec['self']['tested']
            for key in ('initial_guards','linked_guards','self_guards'):
                for tag,j,kind,val in rec[key]:
                    if int(val)==n: out['canonical_checks']+=1
                    hit('guard',val,dict(side=side,tag=tag,j=j,coordinate=kind))
            for key in ('witness','sign_split'):
                row=rec['self'][key]
                if row: hit('self',row[-1],dict(side=side,i=row[0],j=row[1],ysign=(row[2] if key=='sign_split' else None)))
        comp=g['BASE']['compare'](n,*data,[pow(lam,-1,n)])
        out['linked_cells']=comp['rectangle_per_scale']
        out['aligned_cells']=comp['aligned_per_scale']
        for k in ('aligned','rectangle'):
            row=comp['scales'][0][k]
            if row: hit('linked',row[-1],dict(test=k,i=row[0],j=row[1]))
    out['cpu_s']=time.process_time()-t
    return out


def replay(n,i,raw):
    fresh=json.loads(subprocess.check_output([sys.executable,'-IB',str(SRC/SELF),'worker',str(n),str(i)],
                     cwd=SRC,env=THREAD_ENV,text=True,timeout=300))
    assert fresh['hits']==raw['hits'] and fresh['curve_id']==raw['curve_id']
    from flint import fmpz
    graph=run_path(str(HERE/'torsor-linked-twist-self-bsgs.py'))
    native=run_path(str(HERE/'torsor-tensor-bilinear-native-grade.py'))
    _,spec=graph['origins'](n,raw['seed'])
    e=clock_value(raw['B1'])
    receipts=[]
    for h in fresh['hits']:
        p,q=int(h['factor']),int(h['cofactor']); assert p*q==n and 1<p<n
        record=dict(**h,exact_division=True,prime_checks=[bool(fmpz(r).is_prime()) for r in (p,q)])
        assert all(record['prime_checks'])
        if h['kind']!='setup':
            A,C,P,lam,Q,_=spec
            d=h['detail']
            local=[]
            for r in (p,q):
                def pt(side,j):
                    a,c,t=(A,C,P) if side=='left' else (lam*A,lam*lam*C,Q)
                    return native['mul'](tuple(u%r for u in t),j*e,a%r,c%r,r)
                if h['kind']=='linked':
                    lft=pt('left',2*d['i']+1);rgt=pt('right',2*d['j']+1)
                    local.append(bool(lft and rgt and lft[0]*lam%r==rgt[0]))
                elif h['kind']=='self':
                    lft=pt(d['side'],2*d['i']);rgt=pt(d['side'],4*W*d['j'])
                    local.append(bool(lft and rgt and lft[0]==rgt[0] and
                        (d['ysign'] is None or (lft[1]-d['ysign']*rgt[1])%r==0)))
                else:
                    j=d['j']; k={'initial':1,'odd':2*j+1,'2e':2,'baby':2*(j+1),
                                'stride':4*W,'giant':4*W*(j+1)}[d['tag']]
                    v=pt(d['side'],k)
                    local.append(v is None if d['coordinate']=='infinity' else
                                 v is not None and v[0 if d['coordinate']=='zero_x' else 1]==0)
            record['independent_affine_at_factor_cofactor']=local
            assert local==[True,False]
        receipts.append(record)
    return dict(index=i,seed=raw['seed'],n=str(n),replay_utc=utc(),independent_divisibility=True,checks=receipts)


def supervise():
    lock=(RUN/'supervisor.lock').open('a+')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    manifest=json.loads((RUN/'freeze.json').read_bytes())
    for name,h in manifest['source_sha256'].items():
        assert digest(SRC/name)==h
    if (RUN/'summary.json').exists():
        return
    db=sqlite3.connect(RUN/'trials.sqlite3')
    db.execute('pragma journal_mode=WAL')
    db.execute('pragma synchronous=FULL')
    db.execute('create table if not exists meta(k text primary key, v text not null)')
    db.execute('''create table if not exists trials(
        task integer primary key, arm integer not null, state text not null,
        utc_started text not null, utc_ended text, attempts integer not null, pid integer,
        result text, error text)''')
    db.execute('insert or ignore into meta values (?,?)',('start',str(time.time())))
    db.commit()
    start=float(db.execute("select v from meta where k='start'").fetchone()[0])
    deadline=start+manifest['wall_seconds']
    for i,pid in db.execute("select task,pid from trials where state='running'").fetchall():
        if pid:
            proc=subprocess.run(['/bin/ps','-p',str(pid),'-o','command='],capture_output=True,text=True)
            if str(SRC/SELF)+' worker ' in proc.stdout and proc.stdout.strip().endswith(' '+str(i)):
                try: os.kill(pid,signal.SIGTERM)
                except ProcessLookupError: pass
    db.execute("update trials set state='interrupted',utc_ended=? where state='running'",(utc(),))
    db.commit()
    rows=manifest['rows']
    finished=set()
    attempted={r[0] for r in db.execute('select distinct arm from trials')}
    per_arm=[0]*len(rows)
    per_bound={}
    fingerprints=set()
    counts={k:0 for k in ('linked_cells','aligned_cells','left_self_cells','right_self_cells','canonical_checks')}
    cpu=0.
    positives=[]
    def absorb(i,raw):
        nonlocal cpu
        finished.add(i)
        per_arm[i%len(rows)]+=1
        b=str(raw['B1']); per_bound[b]=per_bound.get(b,0)+1
        if raw.get('torsor_id'): fingerprints.add(raw['torsor_id'])
        for key in counts: counts[key]+=raw[key]
        cpu+=raw['cpu_s']
        if raw['hits']: positives.append((i,raw))
    for i,data in db.execute("select task,result from trials where state in ('clear','hit') order by task"):
        absorb(i,json.loads(data))
    tasks={}
    halted=[]
    errors=[]
    for sig in (signal.SIGTERM,signal.SIGINT,signal.SIGHUP):
        if sig != signal.SIGHUP:
            signal.signal(sig,lambda num,frame:halted.append(num))
        else:
            signal.signal(sig,signal.SIG_IGN)
    def snapshot(state):
        return dict(state=state,updated_utc=utc(),start_utc=utc(start),deadline_utc=utc(deadline),
            pid=os.getpid(),elapsed_wall_seconds=round(time.time()-start,3),workers=WORKERS,
            completed_seeds=len(finished),completed_by_arm=per_arm,completed_by_B1=per_bound,
            distinct_synthetic_inputs_started=len(attempted),distinct_synthetic_inputs_completed=sum(x>0 for x in per_arm),
            distinct_synthetic_inputs_split=len({i%len(rows) for i,_ in positives}),
            distinct_torsors=len(fingerprints),cells=counts,worker_cpu_seconds=round(cpu,3),
            active_tasks={str(i):proc.pid for i,proc in tasks.items()},errors=errors)
    def stop_workers():
        for i,proc in tasks.items():
            if proc.poll() is None: proc.terminate()
        for i,proc in tasks.items():
            try: proc.communicate(timeout=3)
            except subprocess.TimeoutExpired: proc.kill(); proc.communicate()
            db.execute("update trials set state='interrupted',utc_ended=? where task=?",(utc(),i))
        db.commit()
        tasks.clear()
    i=0
    last_update=-100.
    try:
        while not positives and not errors and not halted and time.time()<deadline:
            for j,proc in list(tasks.items()):
                if proc.poll() is None: continue
                out,err=proc.communicate()
                del tasks[j]
                try:
                    if proc.returncode: raise RuntimeError(err[-3500:])
                    result=json.loads(out)
                    assert result['seed']==PREFIX+str(j)
                    n=int(rows[j%len(rows)][2])
                    for hitrec in result['hits']:
                        f=int(hitrec['factor']); assert 1<f<n and n%f==0 and int(hitrec['cofactor'])==n//f
                    db.execute("update trials set state=?,utc_ended=?,result=? where task=?",
                               ('hit' if result['hits'] else 'clear',utc(),json.dumps(result,separators=(',',':')),j))
                    db.commit()
                    absorb(j,result)
                except Exception as exc:
                    detail=repr(exc);errors.append(dict(task=j,detail=detail))
                    db.execute("update trials set state='error',utc_ended=?,error=? where task=?",(utc(),detail,j))
                    db.commit()
                if errors or positives: break
            while len(tasks)<WORKERS and not positives and not errors and not halted and time.time()<deadline:
                while i in finished or i in tasks: i+=1
                arm=i%len(rows)
                db.execute("""insert into trials(task,arm,state,utc_started,attempts) values(?,?,'running',?,1)
                    on conflict(task) do update set state='running',utc_started=excluded.utc_started,
                    utc_ended=null,attempts=trials.attempts+1,pid=null,error=null""",(i,arm,utc()))
                db.commit()
                child=subprocess.Popen([sys.executable,'-IB',str(SRC/SELF),'worker',str(rows[arm][2]),str(i)],
                    cwd=SRC,env=THREAD_ENV,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
                tasks[i]=child
                db.execute('update trials set pid=? where task=?',(child.pid,i))
                db.commit()
                attempted.add(arm)
                i+=1
            now=time.monotonic()
            if now-last_update>=10:
                atomic(RUN/'status.json',snapshot('running'))
                last_update=now
            if tasks: time.sleep(min(.12,max(0.,deadline-time.time())))
    finally:
        stop_workers()
    state='deadline' if time.time()>=deadline else 'paused'
    if errors: state='worker_error'
    if positives:
        state='verified_split'
        j,raw=positives[0]
        n=int(rows[j%len(rows)][2])
        winner={'input':rows[j%len(rows)][1],'n':str(n),'task':j,'discovery':raw}
        atomic(RUN/'winner.json',winner)
        try:
            winner['replay']=replay(n,j,raw)
        except Exception as exc:
            winner['replay_error']=repr(exc);state='verified_division_replay_needs_review'
        atomic(RUN/'winner.json',winner)
    final=snapshot(state)
    if state!='paused':
        atomic(RUN/'summary.json',final)
    atomic(RUN/'status.json',final)
    db.close()


if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='freeze':
        freeze()
    elif mode=='run':
        supervise()
    elif mode=='worker':
        print(json.dumps(worker(int(sys.argv[2]),int(sys.argv[3])),separators=(',',':')))
    elif mode=='status':
        print((RUN/'status.json').read_text())
    else:
        raise SystemExit('expected freeze, run, worker, or status')
