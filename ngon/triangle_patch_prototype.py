import numpy as np
# Triangle = 3 quads. Halves U,V,W run boundary(0)->cut(n). Uniform unit spans on coarse level.
def basis(kn,p,x,der=0):
    kn=np.asarray(kn,float); m=len(kn)-1; x=np.atleast_1d(x)
    last=np.max(np.nonzero(kn[:-1]<kn[1:]))
    N=np.zeros((len(x),m))
    for a,xx in enumerate(x):
        s=min(max(np.searchsorted(kn,xx,'right')-1,0),last); N[a,s]=1
    def rec(q):
        if q==0: return N
        B=rec(q-1); R=np.zeros((len(x),m-q))
        for i in range(m-q):
            d1=kn[i+q]-kn[i]; d2=kn[i+q+1]-kn[i+1]
            if d1>0: R[:,i]+=(x-kn[i])/d1*B[:,i]
            if d2>0: R[:,i]+=(kn[i+q+1]-x)/d2*B[:,i+1]
        return R
    if der==0: return rec(p)
    B=rec(p-1); R=np.zeros((len(x),m-p))
    for i in range(m-p):
        d1=kn[i+p]-kn[i]; d2=kn[i+p+1]-kn[i+1]
        if d1>0: R[:,i]+=p/d1*B[:,i]
        if d2>0: R[:,i]-=p/d2*B[:,i+1]
    return R
def clamp(b,p): return [b[0]]*p+list(b)+[b[-1]]*p
class Tri:
    # nu,nv,nw coarse spans; r = refinement factor; cap: 'frozen' or 'shrink'
    def __init__(s,p,n,r,cap='frozen'):
        s.p=p; s.br=[np.linspace(0,m,m*r+1) for m in n]
        s.K=[clamp(b,p) for b in s.br]; nf=[len(k)-p-1 for k in s.K]; s.nf=nf
        U,V,W=0,1,2
        s.quads=[(U,V),(W,V),(U,W)] # A,B,C
        cnt=0; I=[-np.ones((nf[a],nf[b]),int) for a,b in s.quads]
        A,B,C=I
        def num(M):
            nonlocal cnt
            for ix in np.ndindex(M.shape):
                if M[ix]<0: M[ix]=cnt; cnt+=1
        num(A); B[-1,:]=A[-1,:]; C[:,-1]=A[:,-1]; num(B); C[-1,:]=B[:,-1]; num(C)
        s.I=I; s.n0=cnt
        # smooth rows for a spoke with along-knot k
        def smooth(k):
            v=n[k]*r
            if cap=='shrink': return range(v)
            tc=n[k]-p # frozen cap = last p coarse spans
            return [j for j in range(nf[k]) if s.K[k][j]<tc-1e-12 or (j<p and False) or (tc<=0 and j==0)]
        def cross(a,b): # smooth crossing functions in terms of clamped halves
            la=n[a]; lb=n[b]; full=clamp(np.r_[s.br[a],(la+lb-s.br[b][::-1])[1:]],p)
            xa=np.concatenate([np.linspace(l,h,p+2)[:-1] for l,h in zip(s.br[a][:-1],s.br[a][1:])]+[[la]])
            xb=np.concatenate([np.linspace(l,h,p+2)[:-1] for l,h in zip(s.br[b][:-1],s.br[b][1:])]+[[lb]])
            ea=np.linalg.lstsq(basis(s.K[a],p,xa),basis(full,p,xa),rcond=None)[0]
            eb=np.linalg.lstsq(basis(s.K[b],p,xb),basis(full,p,la+lb-xb),rcond=None)[0]
            u=len(s.br[a])-1; return ea[:,u:u+p],eb[:,u:u+p]
        cols=[]; touched=set()
        def spoke(a,b,k,fa,fb):
            ea,eb=cross(a,b)
            for j in smooth(k):
                for q in range(p):
                    c=np.zeros(cnt)
                    for i in range(nf[a]):
                        if abs(ea[i,q])>1e-10: c[fa(i,j)]=ea[i,q]
                    for i in range(nf[b]):
                        if abs(eb[i,q])>1e-10: c[fb(i,j)]=eb[i,q]
                    cols.append(c); touched.update(np.nonzero(c)[0])
        spoke(U,W,V,lambda i,j:A[i,j],lambda i,j:B[i,j])  # cut of AB
        spoke(V,W,U,lambda i,j:A[j,i],lambda i,j:C[j,i])  # cut of CA
        spoke(V,U,W,lambda i,j:B[j,i],lambda i,j:C[i,j])  # cut of BC
        for d in range(cnt):
            if d not in touched: c=np.zeros(cnt); c[d]=1; cols.append(c)
        s.P=np.array(cols).T
    def tab(s,ng):
        g,w=np.polynomial.legendre.leggauss(ng); T=[]
        for k in range(3):
            b=s.br[k]; h=np.diff(b); x=(b[:-1,None]+h[:,None]*(g+1)/2).ravel(); ww=(h[:,None]*w/2).ravel()
            T.append((x,ww,basis(s.K[k],s.p,x),basis(s.K[k],s.p,x,1)))
        return T
    def evalq(s,T,q,c,da=0,db=0):
        a,b=s.quads[q]; return T[a][2+da]@c[s.I[q]]@T[b][2+db].T
X=np.array([[0,0],[1,0],[0.3,0.9]])
def bil(tr,n,q,x,y): # C0 bilinear 3-quad split of straight triangle
    fA=n[0]/(n[0]+n[2]); mAB=X[0]+fA*(X[1]-X[0]); mAC=X[0]+n[1]/(n[1]+n[2])*(X[2]-X[0]); mBC=X[1]+n[1]/(n[1]+n[0])*(X[2]-X[1]); c=X.mean(0)
    P={0:(X[0],mAB,mAC),1:(X[1],mAB,mBC),2:(X[2],mBC,mAC)}[q]
    a,b=tr.quads[q]; s=(x/n[a])[:,None,None]; t=(y/n[b])[None,:,None]
    return (1-s)*(1-t)*P[0]+s*(1-t)*P[1]+(1-s)*t*P[2]+s*t*c
def lsq(tr,T,f,wt=None):
    M=np.zeros((tr.n0,)*2); F=np.zeros((tr.n0,2 if f[0].ndim==3 else 1))
    for q,(a,b) in enumerate(tr.quads):
        W=np.outer(T[a][1],T[b][1])*(1 if wt is None else wt[q]); Na,Nb=T[a][2],T[b][2]; I=tr.I[q].ravel()
        Mq=np.einsum('xi,xk,xy,yj,yl->ijkl',Na,Na,W,Nb,Nb,optimize=True).reshape(len(I),-1)
        M[np.ix_(I,I)]+=Mq; fq=f[q] if f[q].ndim==3 else f[q][:,:,None]
        np.add.at(F,I,np.einsum('xi,yj,xyd->ijd',Na,Nb,W[:,:,None]*fq,optimize=True).reshape(len(I),-1))
    return M,F
def geom(p,n):
    tr=Tri(p,n,1); T=tr.tab(p+2); f=[bil(tr,n,q,T[a][0],T[b][0]) for q,(a,b) in enumerate(tr.quads)]
    M,F=lsq(tr,T,f); P=tr.P; A=P.T@M@P; R=P.T@F
    # strong boundary fit: heavy penalty
    for q,(a,b) in enumerate(tr.quads):
        for side in (0,1):
            k=(a,b)[side]; N=T[k][2]; w=T[k][1]; I=tr.I[q][:,0] if side==0 else tr.I[q][0,:]
            z=np.array([0.]); g=bil(tr,n,q,T[a][0],z)[:,0] if side==0 else bil(tr,n,q,z,T[b][0])[0]
            B=N@P[I]; A+=1e8*B.T@(w[:,None]*B); R+=1e8*B.T@(w[:,None]*g)
    return P@np.linalg.solve(A,R)
f=lambda x,y:np.sin(3*x+1)*np.cos(4*y)
def run(p,n,r,mode):
    tr=Tri(p,n,r); T=tr.tab(p+2); 
    if mode=='bilinear': G=[bil(tr,n,q,T[a][0],T[b][0]) for q,(a,b) in enumerate(tr.quads)]; 
    if mode!='bilinear':
        c0=geom(p,n); tc=Tri(p,n,1)
        # exact refinement of coarse map, representation error in the refined constrained space
        G=[];
        for q,(a,b) in enumerate(tr.quads): G.append(np.einsum('xi,ijd,yj->xyd',basis(tc.K[a],p,T[a][0]),c0[tc.I[q]],basis(tc.K[b],p,T[b][0])))
        rep={}
        for cap in('frozen','shrink'):
            t2=Tri(p,n,r,cap); M,F=lsq(t2,T,G); P=t2.P; c=P@np.linalg.solve(P.T@M@P,P.T@F)
            rep[cap]=max(abs(np.einsum('xi,ijd,yj->xyd',T[a][2],c[t2.I[q]],T[b][2])-G[q]).max() for q,(a,b) in enumerate(t2.quads))
    # jacobian
    J=[]
    for q,(a,b) in enumerate(tr.quads):
        if mode=='bilinear':
            e=1e-5; x,y=T[a][0],T[b][0]
            Gx=(bil(tr,n,q,x+e,y)-bil(tr,n,q,x-e,y))/2/e; Gy=(bil(tr,n,q,x,y+e)-bil(tr,n,q,x,y-e))/2/e
        else:
            Ba,Bb=basis(tc.K[a],p,T[a][0]),basis(tc.K[b],p,T[b][0]); Da,Db=basis(tc.K[a],p,T[a][0],1),basis(tc.K[b],p,T[b][0],1); C=c0[tc.I[q]]
            Gx=np.einsum('xi,ijd,yj->xyd',Da,C,Bb);Gy=np.einsum('xi,ijd,yj->xyd',Ba,C,Db)
        d=Gx[...,0]*Gy[...,1]-Gx[...,1]*Gy[...,0]; J.append(d*(-1 if np.mean(d)<0 else 1))
    fs=[f(g[...,0],g[...,1]) for g in G]; M,F=lsq(tr,T,fs,J); out=[]
    for P in (tr.P,np.eye(tr.n0)):
        c=P@np.linalg.solve(P.T@M@P,P.T@F)[:,0]
        e2=sum(np.sum(np.outer(T[a][1],T[b][1])*J[q]*(tr.evalq(T,q,c)-fs[q])**2) for q,(a,b) in enumerate(tr.quads))
        out+= [P.shape[1],e2**.5]
    return out,min(j.min() for j in J)/max(j.max() for j in J),(rep if mode!='bilinear' else None),sum(np.sum(np.outer(T[a][1],T[b][1])*J[q]) for q,(a,b) in enumerate(tr.quads))
if __name__=='__main__':
  for p in (2,3):
    for n in ((p+1,)*3,(p+1,p+2,p+3)):
      t=Tri(p,n,1,'shrink'); u,v,w=n; P=t.P
      print('p',p,'n',n,'dofs',P.shape[1],'formula',u*v+v*w+u*w+p*(u+v+w)+3*p*p-3*p+1,'rank',np.linalg.matrix_rank(P),'PoU err',abs(P.sum(1)-1).max(),'min',P.min())
    n=(p+1,)*3
    for mode in('fitted','bilinear'):
      old=None
      for r in (1,2,4,8):
          o,j,rep,area=run(p,n,r,mode)
          rt='' if old is None else 'rates smooth %.2f C0 %.2f'%(np.log2(old[1]/o[1]),np.log2(old[3]/o[3])); old=o
          print(p,mode,'r',r,'smooth %d %.2e | C0 %d %.2e'%tuple(o),rt,'Jmin/Jmax %.3f area %.6f'%(j,area),rep or '')
  for m in range(3,13):
      S=np.zeros((m,m)); 
      for i in range(m): S[i,(i-1)%m]+=1; S[i,(i+1)%m]+=1
      print('n-gon',m,'nullity',m-np.linalg.matrix_rank(S),end='; ')
