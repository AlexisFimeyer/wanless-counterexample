from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations
from math import factorial,prod
from pathlib import Path
import sys
N=512

def v2(x): return (x&-x).bit_length()-1 if x else 10000

def trans(G):
 b,rr=G
 return len(rr),tuple(sorted(sum(1<<i for i,x in enumerate(rr) if x>>j&1) for j in range(b)))

@lru_cache(None)
def perms(b):
 return [tuple(sum(1<<p[j] for j in range(b) if x>>j&1) for x in range(1<<b)) for p in permutations(range(b))]

@lru_cache(None)
def canonical(G):
 b,rr=G
 k=(b,min(tuple(sorted(p[x] for x in rr)) for p in perms(b)))
 return k

@lru_cache(None)
def low_reduce(G):
 b,rr=G
 for i,x in enumerate(rr):
  d=x.bit_count()
  if d<=2:
   rest=rr[:i]+rr[i+1:]
   if d==0:return ((N-1,(b,rest)),)
   if d==1:return ((N//2,(b,rest)),)
   a=x&-x;z=x^a;j=z.bit_length()-1
   def merge(y):
    if y&z:y|=a
    return (y&(z-1))|((y>> (j+1))<<j)
   return ((N//4,(b,rest)),(N//4,(b-1,tuple(sorted(map(merge,rest))))))
 if any(sum(x>>j&1 for x in rr)<=2 for j in range(b)):
  return tuple((f,trans(H)) for f,H in low_reduce(trans(G)))
 return None

def accumulate(G,c,out,mod):
 c%=mod
 if not c:return
 red=low_reduce(G)
 if red is not None:
  for f,H in red:accumulate(H,c*f,out,mod)
  return
 if G[0]==0 and not G[1]:G=(0,())
 else:G=canonical(G)
 out[G]=(out[G]+c)%mod

@lru_cache(None)
def aut(G):
 b,rr=G
 return sum(tuple(sorted(p[x] for x in rr))==rr for p in perms(b))*prod(factorial(n) for n in Counter(rr).values())

@lru_cache(None)
def partitions(n):
 if n==0:return [((),1)]
 result=[]
 for pp,mu in partitions(n-1):
  result.append((pp+(1<<(n-1),),mu))
  for i,s in enumerate(pp):
   result.append((pp[:i]+(s|1<<(n-1),)+pp[i+1:],-mu*s.bit_count()))
 return result

def quotient(G,p,q):
 b,rr=G
 new=[]
 for r in p:
  union=0
  for i,x in enumerate(rr):
   if r>>i&1:union|=x
  new.append(sum(1<<j for j,s in enumerate(q) if s&union))
 return (len(q),tuple(sorted(new)))

def reduce_aut(dic,M):
 mod=1<<M
 residual={}
 while True:
  keys=[G for G,c in dic.items() if c and G!=(0,())]
  if not keys:break
  G=max(keys,key=lambda g:(g[0]+len(g[1]),g))
  c=dic.pop(G);req=M-v2(c)
  a=v2(aut(G))
  if a<req:residual[G]=(c,req,a)
  # Still use exact identity hom=inj - sum of other terms, preserving the unresolved inj symbol.
  for p,mu in partitions(len(G[1])):
   for q,nu in partitions(G[0]):
    if len(p)==len(G[1]) and len(q)==G[0]:continue
    accumulate(quotient(G,p,q),-c*mu*nu,dic,mod)
 return residual,dic.get((0,()),0)


def read_case(p):
 lines=p.read_text().splitlines();b,M,*t=map(int,lines[0].split()[1:]); raw=[]
 for l in lines[1:-1]:
  c,*rr=map(int,l.split());raw.append(((b,tuple(rr)),c))
 return b,M,t,raw

if __name__=='__main__':
 cases=[read_case(p) for p in sorted(Path(sys.argv[1]).glob('*.txt'))];maxM=max(c[1] for c in cases);mod=1<<maxM
 total=defaultdict(int)
 for b,M,t,raw in cases:
  d=defaultdict(int)
  for G,c in raw:accumulate(G,c,d,1<<M)
  d={G:c for G,c in d.items() if c}
  # aggregate exact scaled coefficient
  S=sum(t);num=(-1)**b*2**S*factorial(N-S)*prod(factorial(i-1) for i in t);den=prod(factorial(i) for i in t)*prod(factorial(i) for i in Counter(t).values())
  assert v2(num)-v2(den)==N-M
  u=(num>>v2(num))*pow(den>>v2(den),-1,1<<M)%(1<<M)
  for G,c in d.items():total[G]=(total[G]+(c*u<<(maxM-M)))%mod
  res,const=reduce_aut(defaultdict(int,d),M)
  print(t, 'cores',len(d),'remaining',len(res),'const',const, 'res',[(G,req,a) for G,(c,req,a) in res.items()],flush=True)
 print('Total cores',len([c for c in total.values() if c]),flush=True)
 res,const=reduce_aut(total,maxM)
 print('TOTAL',len(res),'const',const,'remaining',[(G,c,req,a) for G,(c,req,a) in res.items()],flush=True)
