import re,subprocess,tempfile
from pathlib import Path
base=Path(__file__).resolve().parent
s=(base.parent/'main.tex').read_text()
a,b,_=re.findall(r'\\begin\{verbatim\}(.*?)\\end\{verbatim\}',s,re.S)
assert len(a.split())==75 and len(b.split())==66
with tempfile.TemporaryDirectory() as d:
 exe=d+'/direct'
 subprocess.run(['g++','-std=c++17','-O3',str(base/'direct.cpp'),'-o',exe],check=True)
 result=subprocess.run([exe],input=a+' '+b,text=True,check=True,capture_output=True)
import itertools as it
from collections import Counter,defaultdict
rows=defaultdict(list)
for line in result.stdout.splitlines():
 if not line.startswith('VECTOR '):
  print(line)
  continue
 l,j,*v=map(int,line.split()[1:])
 rows[l,j].append(tuple(v))
P=list(map(int,a.split()))
N=list(map(int,b.split()))
def accept(v,m):
 return sum(x for i,x in enumerate(v[:-1])if m>>i&1)>=v[-1]
for (l,j),vs in rows.items():
 for v in vs:
  assert not any(accept(v,m)for m in N)
  assert all(accept(v,P[m])==(j==h)for h,m in enumerate([6,26,30,63,73]))
for j in [1,2,4,5]:assert rows[0,j]==rows[1,j]
def masks(v):
 return sum(1<<i for i,m in enumerate(P)if accept(v,m))
def guaranteed(vs):
 m=(1<<75)-1
 for v in vs:m&=masks(v)
 return m
other=0
for j in [1,2,4,5]:other|=guaranteed(rows[1,j])
pairs=[]
for l in [0,1]:
 for x,y in it.product(rows[l,0],rows[l,3]):
  if (other|masks(x)|masks(y))==(1<<75)-1:pairs.append(x+y)
assert len(pairs)==1672
# Union-find on all local pairs. No virtual layout edges or input component files.
def classify(vs):
 def encode(v):
  weights=[a for i,a in enumerate(v)if i%19!=18]
  return (sum(((1<<x)-1)<<(16*i)for i,x in enumerate(weights)),
          sum((x%2)<<i for i,x in enumerate(weights)),v[18::19])
 keys=list(map(encode,vs))
 groups=[list(range(len(keys)))for _ in range(5)]
 def root(g,i):
  while i!=g[i]:
   g[i]=g[g[i]];i=g[i]
  return i
 for i,(x,u,t) in enumerate(keys):
  for j in range(i):
   y,v,r=keys[j]
   d=(x^y).bit_count()
   if d>4 or (u^v).bit_count()!=d:continue
   delta=max(abs(m-n)for m,n in zip(t,r))
   if delta>1:continue
   for g in groups[0 if d==1 and not delta else d:]:
    g[root(g,i)]=root(g,j)
 return [list(Counter(root(g,i)for i in range(len(g))).values())for g in groups]
import math
sets=[classify(pairs)]+[classify(rows[1,j])for j in [1,2,4,5]]
for k,sizes in enumerate(zip(*sets)):
 hist=sorted(math.prod(v)for v in it.product(*sizes))
 print('mode',k,'components',len(hist),'min',hist[0],'max',hist[-1])
 assert sum(hist)==321024 and len(hist)==[92,46,12,4,1][k]
 if k==3:assert hist==[38016,42240,114048,126720]
print('DIRECT CHECK PASSED')
