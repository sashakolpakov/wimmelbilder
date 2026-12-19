import sys, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sampler_full as b

def encode_matrix(M):
    return [[int(M[i,j]) for j in range(M.cols)] for i in range(M.rows)]

def main():
    N=b.RSA100
    records=[]
    for seed in range(3):
        res=b.run_field(N, seed=seed, max_attempts=50)
        if not res or res.get('status')!='ok':
            raise SystemExit(f'seed {seed} failed: {res}')
        rec=dict(seed=seed, N=N, degree=3,
                 points=[[int(x) for x in p] for p in res['points']],
                 r=int(res['r']), Q=int(res['Q']), ell=int(res['ell']), delta=int(res['delta']),
                 z1=int(res['z1']), z2=int(res['z2']), h1=int(res['h1']), h2=int(res['h2']),
                 v1=int(res['v1']), v2=int(res['v2']), w=int(res['w']), A=int(res['A']),
                 F=[int(x) for x in res['F']], g=[int(x) for x in res['g']],
                 disc=int(res['disc']), T0=int(res['T0']),
                 B1=encode_matrix(res['B1']), B2=encode_matrix(res['B2']),
                 J1=encode_matrix(res['J1']), J2=encode_matrix(res['J2']),
                 I1s=encode_matrix(res['I1s']), I2s=encode_matrix(res['I2s']),
                 J1s=encode_matrix(res['J1s']), J2s=encode_matrix(res['J2s']),
                 p_basis=encode_matrix(res['p_basis']),
                 idx_ok=bool(res['idx_ok']), p_idx_ok=bool(res['p_idx_ok']),
                 cert=[bool(x) for x in res['cert']], coprime=[bool(x) for x in res['coprime']],
                 sat_indices=[int(x) for x in res['sat_indices']],
                 attempts=int(res['attempts']), time=float(res['time']))
        records.append(rec)
    out=dict(schema='square-target-full-certificate-transcript-v1', modulus='RSA-100 / ARSE-100',
             bit_length=N.bit_length(), records=records)
    path=os.path.join(HERE,'transcript.json')
    with open(path,'w') as fh: json.dump(out,fh,indent=2)
    print('wrote',path)

if __name__=='__main__':
    main()
