if not __debug__:raise RuntimeError('Use Python without -O')
from verify113 import *
import subprocess
def mask(p):return sum(1<<i for i,a in enumerate(A)if a in p)
U=list(map(mask,P))
N=list(map(mask,F))
B=sorted(b for b in set(N)if not any(b!=c and b&c==b for c in N))
assert len(set(U))==75 and len(B)==66
assert all(not any(u&~b==0 for b in B)for u in U)
assert all(any((u^(1<<i))&~b==0 for b in B)for u in U for i in range(18)if u>>i&1)
rivals=[tuple(map(int,r[3].split()))for r in read(112,'cover')]
assert len(set(rivals))==93 and len(set(W))==57
assert len(data)==14592 and {(int(i),s)for i,s,*_ in data}=={(i,''.join(str(j+1)for j in range(8)if m>>j&1)) for i in range(57)for m in range(256)}
for i,s,z,*_ in data:
 p=part(W[int(i)],s)
 m=mask(p)
 assert (z=='fail')==any(part(v,s)==p for v in rivals)
 assert (z=='pass')==any(u&~m==0 for u in U)
 assert (z=='fail')==any(m&~b==0 for b in B)
assert len(lab)==4072
print('features',A)
print('boundary',U,B)
for u,v in [(6,16),(13,59),(39,70)]:print(u,U[u],v,N[v])
print('triple dominators',[[b for b in B if N[v]&~b==0]for v in (16,59,70)])
print('edges',sum(any(a&~(x|y)==0 and b&~(x&y)==0 for x in B if b&~x==0 for y in B)for i,j in it.combinations(V,2)for a,b in [(U[i]|U[j],U[i]&U[j])]))
import re
assert [(c,int(i),int(x))for c,i,x in list(csv.reader(open('boundary.csv')))[1:]]==[(c,i,x)for c,a in [('P',U),('N',B)]for i,x in enumerate(a)]
source=Path('main.tex').read_text()
blocks=re.findall(r'\\begin\{verbatim\}(.*?)\\end\{verbatim\}',source,re.S)
assert len(blocks)==3
assert [int(x)for x in blocks[0].split()]==U
assert [int(x)for x in blocks[1].split()]==B
assert [int(x)for x in blocks[2].split()]==[int(x)for r in read(115,'weights')if r[:2]==['V15','A']for x in r[3:22]]
for label in ['A','B']:
 vec=[[int(x)for x in r[3:22]]for r in read(116,'vectors')if r[:2]==[label,'1']]
 assert {(w[1],w[15],w[9])for w in vec}=={(x,y,z)for x,y in [(1,4),(1,5),(1,6),(2,4),(2,5)]for z in range(4,12)}
 assert all(len({w[k]for w in vec})==1 for k in set(range(19))-{1,15,9})
assert [N[i]for i in (16,59,70)]==[12306,16452,696]
assert list(map(mask,[P[6],P[13],P[39]]))==[8256,4608,16418]
print('PRINTED MASKS AND WITNESS MATCH')
for n in [114,115,116,117]:subprocess.run([sys.executable,f'verify{n}.py'],check=True)
# Match the explicit four-edit obstruction and witnesses in Section 7.
rows116=read(116,'vectors')
def vs(j):
 return {tuple(map(int,r[3:22]))for r in rows116 if int(r[1])==j}
tail=tuple(map(int,re.search(r'remaining weights in bit order equal to \$\(([0-9,]+)\)',source)[1].split(',')))
assert (5,5,4,4)+tail+(17,) in vs(4)
assert (6,6,5,5)+tail+(18,) in vs(4)
assert all(v[:4]==(5,5,4,4)or all(x>y for x,y in zip(v,(5,5,4,4))) for v in vs(4))
seed,=[v for v in vs(6)if v[-1]==19]
assert sorted(sum(abs(a-b)for a,b in zip(seed[:-1],v[:-1]))for v in vs(6)if v!=seed)==[4,4,5]
assert tuple(x+int(k in [7,8,10,13,18])for k,x in enumerate(seed))in vs(6)
print('SECTION 7 WITNESSES MATCH')
print('ALL CHECKS PASSED')
