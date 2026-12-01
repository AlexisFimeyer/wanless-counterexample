#!/usr/bin/env python3
"""Verify the order-512 congruence and explicit counterexample certificate.
Default: reduce both stored enumerations, check matrix checksum and verify matrix.
--regenerate: also compile both C++ enumerators and reproduce every case.
Requires Python 3.10+ and a C++17 compiler (g++ by default, CXX overrides).
"""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import argparse, os, subprocess, tempfile
import hadamard512_reduce as r
ROOT=Path(__file__).resolve().parent
N=512
EXPECTED={
 (3,(7,7,7,7)):14,
 (4,(7,11,13,14)):13,
 (4,(7,11,13,15)):8,
 (4,(7,11,15,15)):12,
 (4,(15,15,15,15)):14,
 (5,(7,7,11,19,28,28)):8,
 (5,(7,7,25,25,30)):10,
 (5,(7,7,25,25,30,30)):8,
 (5,(7,7,25,26,28)):4,
 (5,(7,7,25,26,29)):8,
 (5,(7,11,21,25,30)):4,
 (5,(7,11,21,26,28)):8,
}
EXPECTED_RES={(4,(7,11,13,14)):5,(3,(7,7,7)):10}

def vf(u): return u-u.bit_count()
def cases():
    out={}
    # b>=3 and no singleton/pair. The necessary condition D<9
    # implies b<=7 and t<=28. All other terms vanish modulo 2^512.
    for b in range(3,8):
        for t in combinations_with_replacement(range(3,29),b):
            T=sum(t)
            if T>28: continue
            D=(T-1).bit_count()+sum(vf(u-1) for u in t)
            if D<9:
                M=9-D+sum(vf(u) for u in t)+sum(vf(c) for c in Counter(t).values())
                out[t]=M
    assert len(out)==30 and max(out.values())==19 and max(map(len,out))==6
    return out

def reduce_cases(path):
    expected=cases(); files=list(path.glob('*.txt')); assert len(files)==30
    seen=set(); total=defaultdict(int); modulus=1<<19
    for p in sorted(files):
        lines=p.read_text().splitlines(); assert lines[0].startswith('CASE ') and lines[-1]=='END'
        b,M,*t=map(int,lines[0].split()[1:]); t=tuple(t)
        assert len(t)==b and t not in seen and expected[t]==M;seen.add(t)
        d=defaultdict(int)
        for line in lines[1:-1]:
            c,*rr=map(int,line.split()); assert 0<c<(1<<M) and all(0<x<(1<<b) for x in rr)
            r.accumulate((b,tuple(sorted(rr))),c,d,1<<M)
        T=sum(t)
        num=(-1)**b*2**T*factorial(N-T)*prod(factorial(i-1) for i in t)
        den=prod(factorial(i) for i in t)*prod(factorial(i) for i in Counter(t).values())
        assert r.v2(num)-r.v2(den)==N-M
        u=(num>>r.v2(num))*pow(den>>r.v2(den),-1,1<<M)%(1<<M)
        for G,c in d.items(): total[G]=(total[G]+(c*u<<(19-M)))%modulus
    assert seen==set(expected)
    total={G:c for G,c in total.items() if c}
    assert all(c%(1<<15)==0 for c in total.values())
    table={G:c>>15 for G,c in total.items()};assert table==EXPECTED
    residual,const=r.reduce_aut(defaultdict(int,table),4)
    assert const==0 and {G:row[0] for G,row in residual.items()}==EXPECTED_RES
    # The two injective counts equal 24 Y and 36 X, respectively.
    assert r.aut((4,(7,11,13,14)))==24 and r.aut((3,(7,7,7)))==36
    assert (5*24)%16==(10*36)%16==8
    print(f'{path.name}: 30 cases; identical 12-core table; final residues 5 inj(crown)+10 inj(K3,3) modulo 16.',flush=True)
    return table

def compile_source(src,dst):
    subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',str(ROOT/src),'-o',str(dst)],check=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--regenerate',action='store_true');args=ap.parse_args()
    for name in ['primary','independent']:reduce_cases(ROOT/'certificate'/name)
    matrix=ROOT/'hadamard512_binary.txt'
    assert sha256(matrix.read_bytes()).hexdigest()=='ebacc25881506ae65f437f6af2df0fd026fc70f3002e74235fd230eadbc05d3f'
    rows=matrix.read_text().splitlines();assert len(rows)==512 and all(len(r)==512 and set(r)<=set('01') for r in rows)
    ints=[int(x,2) for x in rows];assert ints[0]==0 and all(x>>511==0 for x in ints)
    assert all((x^y).bit_count()==256 for i,x in enumerate(ints) for y in ints[:i])
    print('Python exact orthogonality and SHA-256 verified.',flush=True)
    with tempfile.TemporaryDirectory() as td:
        td=Path(td);compile_source('verify_matrix.cpp',td/'verify_matrix')
        subprocess.run([str(td/'verify_matrix'),str(matrix)],check=True)
        if args.regenerate:
            for name,src in [('primary','hadamard512_graph_search.cpp'),('independent','hadamard512_independent.cpp')]:
                exe=td/name;compile_source(src,exe);dest=td/(name+'_regenerated');dest.mkdir()
                for t in cases():
                    with (dest/('_'.join(map(str,t))+'.txt')).open('w') as f:
                        subprocess.run([str(exe),*map(str,t)],stdout=f,stderr=subprocess.DEVNULL,check=True)
                reduce_cases(dest)
    print('Verified: per(H*) = 0 modulo 2^512. The exact permanent is not computed.')
if __name__=='__main__':main()
