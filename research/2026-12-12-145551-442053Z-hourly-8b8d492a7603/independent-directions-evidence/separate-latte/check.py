import json,os,subprocess,tempfile
from pathlib import Path

def box(N,B,a,stop):
    rows=[[0,1,0,0],[B-1,-1,0,0],[0,0,1,0],[B-1,0,-1,0],
          [0,a,a+1,-N],[stop-1,-a,-a-1,N]]
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        path=root/'box'
        path.write_text('6 4\n'+''.join(' '.join(map(str,row))+'\n' for row in rows))
        proc=subprocess.run([os.environ.get('LATTE_COUNT','count'),str(path)],
                            cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
        return int((root/'numOfLatticePoints').read_text())
if __name__=='__main__':
    N=(1<<89)-1
    B=1<<70
    a=(N+1)//2
    half=box(N,B,a,2*B)
    full=box(N,B,a,N)
    assert (half,full)==(B*B//2,B*B)
    print(json.dumps(dict(N=N,B=B,a=a,half=half,full=full),indent=2,sort_keys=True))
