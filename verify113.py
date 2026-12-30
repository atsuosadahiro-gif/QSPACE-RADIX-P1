from scan import W,read
import itertools as it,collections as co,csv,sys,io,math
from pathlib import Path
def part(w,s):return frozenset((int(i),w[int(i)-1]) for i in s)
data=read(111,'detail')
lab={}
for i,j,z,*_ in data:
 p=part(W[int(i)],j)
 assert lab.setdefault(p,z=='pass')==(z=='pass')
P=sorted([p for p in lab if lab[p] and all(not lab[p-{a}]for a in p)],key=lambda p:(len(p),sorted(p)))
F=[frozenset((int(i),v)for i,v in zip(s,map(int,t.split())))for _,_,s,t,_ in read(112,'maximal')]
assert len(P)==75 and len(F)==103
def emit(tag,rows):
 f=io.StringIO();csv.writer(f,lineterminator='\n').writerows(rows)
 p=Path('QSPACE-RADIX-01-S113-'+tag+'.csv')
 if '--build'in sys.argv:p.write_text(f.getvalue())
 assert p.read_text()==f.getvalue()
def desc(p):return ''.join(str(i)for i,v in sorted(p)),' '.join(str(v)for i,v in sorted(p))
def subsets(n):return (frozenset(s)for k in range(1,len(n)+1)for s in it.combinations(n,k))
D={i:sorted(set(w[i-1]for w in W))for i in range(1,9)}
def pack(S,feasible):
 for k in range(len(S),0,-1):
  for z in it.combinations(S,k):
   if all(not any(a in h and b in h for h in feasible)for a,b in it.combinations(z,2)):return z
def box(S,interval=False):
 U=frozenset().union(*(P[i] for i in S))
 if interval:
  U=frozenset((i,v)for i in dict(U)for v in D[i]if min(y for j,y in U if i==j)<=v<=max(y for j,y in U if i==j))
 return U
def safe(U):
 J=set(dict(U))
 return not any(J<=set(i for i,v in f&U)for f in F)
def solve(interval=False):
 for j in sorted(set(desc(p)[0]for p in P),key=lambda a:(len(a),a)):
  S={i for i,p in enumerate(P)if desc(p)[0]==j}
  A=[h for h in subsets(sorted(S)) if safe(box(h,interval))]
  B=[h for h in A if not any(h<k for k in A)]
  lo=pack(sorted(S),A)
  opts=[]
  for n in range(1,len(B)+1):
   opts=[t for t in it.combinations(B,n)if set.union(set(),*t)==S]
   if opts:break
  yield j,S,lo,opts
assert len(W)==57 and len(data)==14592 and len(set((i,j)for i,j,*_ in data))==14592
assert sum(z=='pass' for i,j,z,*_ in data)==10309
assert set(map(desc,P))=={(j,v)for j,v,t in read(111,'rules')}
assert all(lab[p]==any(x<=p for x in P) and lab[p]!=any(p<=x for x in F)for p in lab)
assert all(not lab[f]and not any(f<g for g in F)for f in F)
emit('atoms',[['id','observed','values']]+[[i,*desc(p)]for i,p in enumerate(P)])
rows=[['class','observed','allowed_per_window','atom_ids']]
lower=[['class','observed','atom_ids','blocking_failure_id']]
def fires(U,p):return set(dict(U))==set(dict(U&p))
for mode in ['interval','box']:
 rules=[]
 for j,S,L,opts in solve(mode=='interval'):
  assert len(opts[0])==len(L)<=2
  b=box(L,mode=='interval')
  f=next((k for k,x in enumerate(F)if fires(b,x)),None)
  assert (f is None)==(len(L)==1)
  lower.append([mode,j,' '.join(map(str,L)),f])
  for h in opts[0]:
   u=box(h,mode=='interval')
   rules.append(u)
   rows.append([mode,j,'|'.join(' '.join(str(v)for i,v in sorted(u)if i==int(a))for a in j),' '.join(map(str,sorted(h)))])
 assert len(rules)==(39 if mode=='interval' else 34)
 assert all(any(fires(u,p)for u in rules)==z for p,z in lab.items())
emit('rules',rows)
emit('lower',lower)
A=sorted(set().union(*P))
R=[[0, 8, 2, 4, 1, 23, 21, 21, 0, 0, 11, 0, 0, 41, 27, 11, 2, 2, 52], [5, 0, 6, 2, 0, 13, 2, 2, 0, 0, 6, 1, 0, 0, 0, 4, 4, 0, 19], [80, 87, 89, 0, 38, 9, 14, 6, 52, 36, 14, 14, 1, 5, 3, 14, 1, 4, 132], [3, 0, 0, 5, 5, 0, 0, 28, 12, 0, 29, 12, 0, 29, 27, 0, 1, 4, 39], [0, 0, 0, 3, 3, 4, 1, 0, 7, 7, 0, 1, 0, 0, 0, 14, 13, 0, 20], [1, 0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 1, 1, 1, 0, 0, 0, 3]]
assert len(R)==6 and all(len(w)==len(A)+1 and min(w)>=0 for w in R)
def score(w,p):return sum(t for a,t in zip(A,w)if a in p)
assert all(any(score(w,p)>=w[-1]for w in R)==z for p,z in lab.items())
emit('weights',[['rule']+[f'L{i}={v}'for i,v in A]+['threshold','max_fail','atoms']]+[[i,*w,max(score(w,f)for f in F),' '.join(str(k)for k,p in enumerate(P)if score(w,p)>=w[-1])]for i,w in enumerate(R,1)])
V={2,3,4,6,13,23,26,29,30,39,48,49,53,56,61,63,73}
anc=[6,26,30,63,73]
def counts(X,I):return co.Counter(a for k in I for a in X[k])
pairs=[(h,counts(F,h))for h in it.combinations_with_replacement(range(len(F)),2)]
E={}
for a in it.combinations(sorted(V),2):
 v=counts(P,a)
 for h,b in pairs:
  if v<=b:E[frozenset(a)]=h;break
assert all(frozenset(q)in E for q in it.combinations(anc,2))
def color(S,U):
 if not U:print([sorted(s) for s in S]);return 1
 def choices(i):return [k for k,s in enumerate(S)if not any(i in e and e<=s|{i}for e in E)]
 L,j=min(((choices(i),i)for i in sorted(U)),key=lambda t:len(t[0]))
 return sum(color(S[:k]+[S[k]|{j}]+S[k+1:],U-{j})for k in L)
def total():return color([{a}for a in anc],V-set(anc))
assert len(E)==71 and total()==1
E[frozenset([6,13,39])]=(16,59,70)
assert all(len(a)==len(h)and counts(P,a)<=counts(F,h)for a,h in E.items())
assert total()==0
emit('conflicts',[['atom_ids','failure_ids']]+[[' '.join(map(str,sorted(a))),' '.join(map(str,h))]for a,h in E.items()])
print('PASS',len(data),len(lab),len(P),39,34,len(R))
