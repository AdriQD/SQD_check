#!/usr/bin/env python3
"""Small exact benchmark for response-space selection in sample-based diagonalization.

Requires numpy and scipy. Runs an exactly diagonalizable spinful Anderson impurity
model, then compares fixed-size determinant selectors for particle-addition spectra.
The selectors are classical proxies for choosing the response subspace after SQD
has supplied a ground-state estimate and candidate determinants.
"""
from __future__ import annotations
import argparse, csv, time
import numpy as np
from scipy.linalg import eigh


def apply_c(bits, p):
    if bits >> p & 1: return None
    sign = -1 if (bits & ((1 << p)-1)).bit_count() % 2 else 1
    return bits | (1 << p), sign

def apply_a(bits, p):
    if not (bits >> p & 1): return None
    sign = -1 if (bits & ((1 << p)-1)).bit_count() % 2 else 1
    return bits ^ (1 << p), sign

def apply_ops(bits, ops):
    amp = 1
    for kind, p in ops: # operators are written in action order
        out = apply_c(bits,p) if kind == 'c' else apply_a(bits,p)
        if out is None: return None
        bits, s = out; amp *= s
    return bits, amp

def sector(nmodes, nelec):
    return [b for b in range(1 << nmodes) if b.bit_count() == nelec]

def anderson_matrix(norb, nelec, eps_bath, hybrid, U):
    """Spinful impurity orbital 0 plus (norb-1) bath orbitals; mode order up,down."""
    nm=2*norb; states=sector(nm,nelec); ix={b:i for i,b in enumerate(states)}
    H=np.zeros((len(states),len(states)))
    eps=[0.0]+list(eps_bath)
    for col,b in enumerate(states):
        nup=sum((b>>(2*p))&1 for p in range(norb))
        ndn=sum((b>>(2*p+1))&1 for p in range(norb))
        H[col,col]=sum(eps[p]*(((b>>(2*p))&1)+((b>>(2*p+1))&1)) for p in range(norb)) + U*((b&1)*((b>>1)&1))
        for p in range(1,norb):
            for spin in (0,1):
                i,j=2*0+spin,2*p+spin
                # c_i^dag c_j plus Hermitian conjugate. Action right-to-left.
                for ops in [[('a',j),('c',i)],[('a',i),('c',j)]]:
                    out=apply_ops(b,ops)
                    if out:
                        bb,sgn=out; H[ix[bb],col]+=hybrid*sgn
    return states,(H+H.T)/2

def creation_vector(states_out, states_in, psi, mode):
    idx={b:i for i,b in enumerate(states_out)}; v=np.zeros(len(states_out))
    for k,b in enumerate(states_in):
        out=apply_ops(b,[('c',mode)])
        if out:
            bb,s=out; v[idx[bb]] += s*psi[k]
    return v

def projected_response(H, b, ids, z):
    Hb=H[np.ix_(ids,ids)]; bb=b[ids]
    u=np.linalg.solve(z*np.eye(len(ids))-Hb,bb)
    u_full=np.zeros(len(b),dtype=complex); u_full[ids]=u
    r=np.asarray(b,dtype=complex)-(z*np.eye(len(b))-H)@u_full
    return np.vdot(bb,u), r

def run(args):
    # Four spatial orbitals = eight spin orbitals, N=4 gives 70 ground determinants.
    norb=4; nelec=4
    states,H=anderson_matrix(norb,nelec,[-0.65,0.25,0.8],0.35,args.U)
    e,vec=eigh(H); E0=float(e[0]); psi=vec[:,0]
    sout,Hp=anderson_matrix(norb,nelec+1,[-0.65,0.25,0.8],0.35,args.U)
    b=creation_vector(sout,states,psi,0) # add impurity spin-up electron
    ep=eigh(Hp,eigvals_only=True)
    w=np.linspace(args.wmin,args.wmax,args.nfreq); eta=args.eta
    zvals=E0+w+1j*eta
    exact=np.array([np.vdot(b,np.linalg.solve((z*np.eye(len(Hp))-Hp),b)) for z in zvals])
    # Candidate pool excludes exact-zero source determinants only for compactness.
    pool=np.flatnonzero(np.abs(b)>1e-12).tolist()
    pool=sorted(set(pool) | set(np.flatnonzero(np.max(np.abs(Hp),axis=0)>1e-12).tolist()))
    # Baseline: rank by source amplitude and retain determinants with largest direct weight.
    direct=np.abs(b)**2
    # Residual selector: greedily add the candidate with largest frequency-averaged
    # residual magnitude. Recompute the response in the selected subspace each round.
    selectors={"direct_source": sorted(pool,key=lambda i:direct[i],reverse=True)[:args.cap]}
    chosen=[]; remaining=set(pool); tic=time.perf_counter()
    for _ in range(min(args.cap,len(pool))):
        if not chosen:
            score={i:direct[i] for i in remaining}
        else:
            scores=np.zeros(len(Hp), dtype=float)
            for z in zvals:
                _,r=projected_response(Hp,b,chosen,z); scores += np.abs(r)**2
            score={i:scores[i] for i in remaining}
        best=max(remaining,key=lambda i:score[i]); chosen.append(best); remaining.remove(best)
    greedy_time=time.perf_counter()-tic
    selectors["adaptive_response_residual"]=chosen
    rows=[]
    for name,ids in selectors.items():
        start=time.perf_counter()
        approx=np.array([projected_response(Hp,b,ids,z)[0] for z in zvals])
        err=float(np.mean(np.abs(approx-exact)))
        rel=err/(float(np.mean(np.abs(exact)))+1e-15)
        rows.append(dict(selector=name,cap=len(ids),mean_abs_green_error=err,relative_mean_error=rel,
                         response_wall_s=time.perf_counter()-start,ground_energy=E0,
                         exact_sector_dim=len(Hp),candidate_pool=len(pool)))
    for row in rows: print("\n".join(f"{k}: {v}" for k,v in row.items()),"\n")
    if args.csv:
        with open(args.csv,"w",newline="") as f:
            wr=csv.DictWriter(f,fieldnames=rows[0].keys()); wr.writeheader(); wr.writerows(rows)
    print(f"Model: spinful Anderson impurity, orbitals={norb}, N={nelec}, U={args.U:g}")
    print(f"Adaptive selection cost: {greedy_time:.4f} s. Ground-state sector dimension: {len(H)}")
    print("Limitations: exact ground state is used here to isolate response-space selection;")
    print("this is a small classical benchmark, not a quantum advantage demonstration.")

if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--U',type=float,default=4.0); p.add_argument('--cap',type=int,default=10)
    p.add_argument('--eta',type=float,default=0.15); p.add_argument('--wmin',type=float,default=-3.0)
    p.add_argument('--wmax',type=float,default=3.0); p.add_argument('--nfreq',type=int,default=101)
    p.add_argument('--csv',default='sqd_selection_results.csv')
    run(p.parse_args())
