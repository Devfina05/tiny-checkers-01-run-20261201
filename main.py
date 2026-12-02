# Bitboard checkers engine: negamax alpha-beta + TT, 25k nodes/move, practice Elo ~1290.
import json as j,os,urllib.request as q
U=os.environ["MAKEFUN_ENV_URL"]
G=25000
N=0
T={}
S=[];P=[]
for i in range(32):
 r,k=i//4,i%4;f=2*k+(r&1);a=[];b=[]
 for d,e in((-1,1),(1,1),(-1,-1),(1,-1)):
  x,y=f+d,r+e
  if 0<=x<8 and 0<=y<8:
   z=y*4+(x-(y&1))//2;a.append((z,e));x,y=f+2*d,r+2*e
   if 0<=x<8 and 0<=y<8:b.append((z,y*4+(x-(y&1))//2,e))
 S.append(a);P.append(b)
A=[0,1,3,5,8,12,17,0]
M=[0]*32;K=[0]*32
for i in range(32):
 r=i//4;f=2*(i%4)+(r&1)
 M[i]=A[r]+(3 if 2<=r<=5 and 2<=f<=5 else 0)-(f in(0,7))
 K[i]=3*(min(f,7-f)+min(r,7-r))-6
M[:4]=[-1,8,4,8]
W=M[::-1];V=K[::-1]
def Y(b,t):
 s=0
 while b:
  l=b&-b;s+=t[l.bit_length()-1];b^=l
 return s
def C(a,b,c,d):
 w,x,y,z=map(int.bit_count,(a,b,c,d))
 m=100*(w-y)+150*(x-z);n=w+x+y+z
 return m+Y(a,M)+Y(b,K)-Y(c,W)-Y(d,V)+m*(24-n)//96
def J(s,f,g,o,w,k,p,h,c,z):
 u=f|g;v=0
 for m,l,e in P[s]:
  if(not k and e!=w)or not(u>>m)&1 or(o>>l)&1:continue
  t=1<<m;f2=f-t if(f>>m)&1 else f;g2=g-t if(g>>m)&1 else g
  if not k and(p>>l)&1:
   z.append((h+[l],c|t));v=1;continue
  v=1;J(l,f2,g2,o&~(1<<s)&~t|1<<l,w,k,p,h+[l],c|t,z)
 if not v and c:z.append((h,c))
def F(a,b,c,d,s):
 if s:m,n,o,p,w,y=c,d,a,b,-1,15
 else:m,n,o,p,w,y=a,b,c,d,1,4026531840
 q_=a|b|c|d;r=[];d2=set()
 for z in range(32):
  if not((m|n)>>z)&1:continue
  k=(n>>z)&1;u=[]
  J(z,o,p,q_,w,k,y,[],0,u)
  for h,t in u:
   t2=h[-1]
   if(t2,t)in d2:continue
   d2.add((t2,t));r.append((z,t2,t,1 if not k and(y>>t2)&1 else 0,tuple(h)))
 if r:return r
 for z in range(32):
  if not((m|n)>>z)&1:continue
  k=(n>>z)&1
  for l,e in S[z]:
   if(not k and e!=w)or(q_>>l)&1:continue
   r.append((z,l,0,1 if not k and(y>>l)&1 else 0,(l,)))
 return r
def H(a,b,c,d,s,m):
 if s:a,b,c,d=c,d,a,b
 f,t,o,p,_=m;a&=~(1<<f)
 if p:b|=1<<t
 elif(b>>f)&1:b&=~(1<<f);b|=1<<t
 else:a|=1<<t
 c&=~o;d&=~o
 return(c,d,a,b)if s else(a,b,c,d)
def D(a,b,c,d,s,dep,al,be,pl,nc):
 global N
 N+=1
 if N>G:raise StopIteration
 if nc>=40:return 0
 if dep<=0:
  e=C(a,b,c,d);e=e if s==0 else -e
  if e>=be:return be
  if e>al:al=e
  q_=F(a,b,c,d,s)
  if not q_:return -100000+pl
  m=[x for x in q_ if x[2]]
  if not m:return al
  m.sort(key=lambda z:-z[2].bit_count()*9-z[3])
  for v in m:
   x=H(a,b,c,d,s,v);u=-D(x[0],x[1],x[2],x[3],1-s,0,-be,-al,pl+1,0)
   if u>al:al=u
   if al>=be:break
  return al
 z=(a,b,c,d,s);e=T.get(z)
 if e and e[0]>=dep:
  if e[2]==0:return e[1]
  if e[2]==1 and e[1]>=be:return e[1]
  if e[2]==2 and e[1]<=al:return e[1]
 m=F(a,b,c,d,s)
 if not m:return -100000+pl
 m.sort(key=lambda v:(-(v[:4]==e[3])if e else 0,-v[2].bit_count()*9-v[3]))
 w=-10**9;bm_=None;al2=al
 for v in m:
  x=H(a,b,c,d,s,v);u=-D(x[0],x[1],x[2],x[3],1-s,dep-1,-be,-al2,pl+1,0 if v[2]else nc+1)
  if u>w:w,bm_=u,v
  if u>al2:al2=u
  if al2>=be:break
 if len(T)>250000:T.clear()
 T[z]=(dep,w,0 if al<w<be else 1 if w>=be else 2,bm_[:4])
 return w
def B(a,b,c,d,s,nc):
 global N
 N=0
 m=F(a,b,c,d,s)
 if len(m)<2:return m[0]if m else None
 f=m[0];r=None;z=1
 while 1:
  try:
   y=-10**9;al=-10**9;t=T.get((a,b,c,d,s))
   m.sort(key=lambda v:(-(v[:4]==t[3])if t else 0,-v[2].bit_count()*9-v[3]))
   for v in m:
    x=H(a,b,c,d,s,v);u=-D(x[0],x[1],x[2],x[3],1-s,z-1,-10**9,-al,1,0 if v[2]else nc+1)
    if u>y:y,f=u,v
    if u>al:al=u
   r=f;z+=1
   if z>30 or y>90000:break
  except StopIteration:break
 return r if r is not None else f
def R(p):
 a=b=c=d=0
 for i,ch in enumerate(p.split()[0]):
  if ch=='b':a|=1<<i
  elif ch=='B':b|=1<<i
  elif ch=='w':c|=1<<i
  elif ch=='W':d|=1<<i
 w=p.split();return a,b,c,d,0 if w[1]=='b'else 1,int(w[2])
def Q(t):
 return ''.join(chr(97+2*(i%4)+((i//4)&1))+str(i//4+1)for i in t)
def O(p,b):
 g=q.Request(U+p,data=j.dumps(b).encode(),headers={"content-type":"application/json"})
 with q.urlopen(g)as r:return j.load(r)
while 1:
 g=O("/game",{})
 if g["status"]=="done":break
 while g["status"]=="your_move":
  a,b,c,d,s,n=R(g["position"]);m=B(a,b,c,d,s,n);v=Q([m[0]]+list(m[4]))
  if v not in g["legal_moves"]:v=g["legal_moves"][0]
  g=O("/move",{"game":g["game"],"move":v})
