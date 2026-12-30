if not __debug__: raise RuntimeError("Run without -O")
from verify113 import *
def mask(p):return sum(1<<i for i,a in enumerate(A)if a in p)
U=list(map(mask,P))
N=list(map(mask,F))
adj=[0]*75
for i,j in it.combinations(range(75),2):
 a,b=U[i]|U[j],U[i]&U[j]
 if any(a&~(x|y)==0 and b&~(x&y)==0 for x in N if b&~x==0 for y in N):
  adj[i]|=1<<j
  adj[j]|=1<<i
import subprocess,tempfile
assert __debug__
assert set(A)<=set().union(*F)
weights=read(114,'weights')
assert len(weights)==12
for mode,cap in [('common',15),('variable',14)]:
 rows=[]
 for m,j,*w,mx,ids in weights:
  if m!=mode:continue
  w=list(map(int,w))
  assert len(w)==19 and min(w)>=0 and max(w[:-1])<=cap
  assert 1<=w[-1]<=20 and (mode!='common'or w[-1]==20)
  assert max(score(w,f)for f in F)==int(mx)<w[-1]
  assert list(map(int,ids.split()))==[i for i,p in enumerate(P)if score(w,p)>=w[-1]]
  rows.append(w)
 assert len(rows)==6
 for i,j,z,*_ in data:
  p=part(W[int(i)],j)
  assert any(score(w,p)>=w[-1]for w in rows)==(z=='pass')
 print(mode,'PASS',len(data))
anc=[6,26,30,63,73]
assert all(adj[i]>>j&1 for i,j in it.combinations(anc,2))
order=sorted(range(75),key=lambda i:-adj[i].bit_count())
calls=0
def walk(s,d,v):
 global calls
 calls+=1
 if not v:return True
 levels=[v]+[0]*6
 for q in d:
  for k in range(6,0,-1):levels[k]|=levels[k-1]&q
 if v!=levels[1]:return False
 r=next(v^x for x in levels[2:]+[0]if x!=v)
 i=next(i for i in order if r>>i&1)
 for j,x in enumerate(d):
  if x>>i&1:
   t=s[j]|1<<i
   free=x&~adj[i]
   for h in H[i]:
    rem=h&~t
    if rem&(rem-1)==0:free&=~rem
   if walk(s[:j]+[t]+s[j+1:],d[:j]+[free]+d[j+1:],v^(1<<i)):return True
 return False
v=(1<<75)-1-sum(1<<i for i in anc)
B=sorted(b for b in set(N)if not any(b!=c and b&c==b for c in N))
print('pairs',sum(a.bit_count()for a in adj)//2,'negatives',len(B))
with tempfile.TemporaryDirectory()as d:
 exe=d+'/check'
 subprocess.run(['g++','-std=c++17','-O3','check114.cpp','-o',exe],check=True)
 for case,T,cap,offset in [('T19',19,18,18),('C14',20,14,0),('V13',20,13,19)]:
  H=[[]for _ in P]
  groups=[]
  for mode,l in read(114,'groups'):
   if mode!=case:continue
   g=list(map(int,l.split()))
   assert g==sorted(set(g)) and 2<=len(g) and 0<=min(g)<=max(g)<75
   groups.extend([len(g),*g])
   m=sum(1<<i for i in g)
   for i in g:H[i].append(m)
  ng=sum(m==case for m,l in read(114,'groups'))
  args=[T,cap,offset,len(B),ng,*U,*B,*groups]
  r=subprocess.run([exe],input=' '.join(map(str,args)),text=True,capture_output=True,check=True)
  calls=0
  assert not walk([1<<i for i in anc]+[0],[v&~adj[i]for i in anc]+[v],v)
  print(case,r.stdout.strip(),calls,'color nodes',flush=True)
