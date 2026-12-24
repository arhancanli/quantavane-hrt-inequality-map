"""Section 10, a check without expansion in D = 5 (n = 3).  Extremal surfaces for the ten regions of Q_E, whose lenses are concentric rings in the
plane of the edge, so that everything depends on z and r = |y| only.  The value of Q_E = I(A:D|BE)+I(A:D|CE)+I(B:C|E)-I(A:D|E) is compared with -c4 delta^4.
Unknowns U = t-x, V = t+x.  Coordinates R = exp(s), z = R cos(th), r = R sin(th), U = R a(s,th), V = R b(s,th).
Area = 2 pi int cos^-3 sin (rho-1) ds dth, rho^2 = (1-Pi/2)^2 - |grad U|^2|grad V|^2/4, Pi = grad U.grad V.  Bilinear elements, 2x2 Gauss points,
fixed-point iteration with one LU factorisation.  c4 is computed twice: from the linear solutions on the same mesh, and from the exact kernel
(2/pi) z^4/(z^2+|y|^2)^3 with a separate quadrature.  There are no rigorous error bounds.
Usage: python3 nonlinear_d5.py NS NT     (numbers of elements in s and th; 144 40 takes some seconds, 288 80 less than a minute)"""
import sys,math,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
NS,NT=int(sys.argv[1]),int(sys.argv[2]); RING=[(.16,.06),(.34,.08),(1.2,.35),(2.2,.5)]     # centre, half width
beta=lambda x: np.where(abs(x)<1,(1-np.minimum(x*x,1))**4,0.); bump=lambda k,r: RING[k][1]*beta((r-RING[k][0])/RING[k][1])
s0,s1=math.log(.10)-3.2,math.log(2.7)+3.2; S=np.linspace(s0,s1,NS+1); T=np.linspace(0,math.pi/2,NT+1); hs,ht=S[1]-S[0],T[1]-T[0]; nn=(NS+1)*(NT+1); idx=lambda i,j:i*(NT+1)+j
I,Jj=np.meshgrid(np.arange(NS),np.arange(NT),indexing='ij'); I=I.ravel(); Jj=Jj.ravel(); EL=np.stack([idx(I,Jj),idx(I+1,Jj),idx(I,Jj+1),idx(I+1,Jj+1)],1)
g=[.5-.5/math.sqrt(3),.5+.5/math.sqrt(3)]; QP=[]
for x in g:
    for y in g:
        N=np.array([(1-x)*(1-y),x*(1-y),(1-x)*y,x*y]); Ns=np.array([-(1-y),1-y,-y,y])/hs; Nt=np.array([-(1-x),-x,1-x,x])/ht; th=T[Jj]+y*ht
        QP.append((N+Ns,Nt,2*math.pi*np.sin(th)/np.cos(th)**3*hs*ht/4))
K=sum(coo_matrix((np.einsum('e,ij->eij',W,np.outer(A,A)+np.outer(B,B)).ravel(),(np.repeat(EL,4,1).ravel(),np.tile(EL,(1,4)).ravel())),shape=(nn,nn)) for A,B,W in QP).tocsc()
bd=np.array([idx(i,NT) for i in range(NS+1)]); fr=np.setdiff1d(np.arange(nn),bd); LU=splu(K[fr][:,fr]); Kb=K[fr][:,bd]
def solve(vb,rhs=None):
    a=np.zeros(nn); a[bd]=vb; a[fr]=LU.solve(-Kb@vb-(0 if rhs is None else rhs[fr])); return a
gr=lambda a: [(a[EL]@A,a[EL]@B) for A,B,W in QP]
def parts(gu,gv): Pi=gu[0]*gv[0]+gu[1]*gv[1]; P=gu[0]**2+gu[1]**2; Q=gv[0]**2+gv[1]**2; r2=-Pi+(Pi*Pi-P*Q)/4; return Pi,P,Q,r2,np.sqrt(1+r2)
def area(ub,vb):
    if not ub.any() or not vb.any(): return 0.,0
    a,b=solve(ub),solve(vb); it=0
    while True:
        Ru=np.zeros(nn); Rv=np.zeros(nn); GU,GV=gr(a),gr(b)
        for (A,B,W),gu,gv in zip(QP,GU,GV):
            Pi,P,Q,r2,rho=parts(gu,gv); c=(1-Pi/2)/rho-1
            for Rr,x,y,p in ((Ru,gu,gv,P),(Rv,gv,gu,Q)):
                n0,n1=W*(c*x[0]+p*y[0]/(2*rho)),W*(c*x[1]+p*y[1]/(2*rho)); np.add.at(Rr,EL,n0[:,None]*A+n1[:,None]*B)
        a2,b2=solve(ub,Ru),solve(vb,Rv); d=max(abs(a2-a).max(),abs(b2-b).max()); a,b=a2,b2; it+=1
        if d<1e-14 or it>60: break
    return sum((W*(lambda p:p[3]/(1+p[4]))(parts(gu,gv))).sum() for (A,B,W),gu,gv in zip(QP,gr(a),gr(b))),it
rb=np.exp(S); data=[bump(k,rb)/rb for k in range(4)]; LIN=[gr(solve(d)) for d in data]
def fe(split):
    B,C,A,D=[LIN[k] for k in split]; dot=lambda x,y,q:x[q][0]*y[q][0]+x[q][1]*y[q][1]; W=[q[2] for q in QP]
    return .5*sum((W[q]*dot(B,C,q)*dot(A,D,q)).sum() for q in range(4)),-sum((W[q]*(dot(B,C,q)+dot(A,D,q))).sum() for q in range(4))
def kernel_c4(split,n1=60,n2=48,n3=40):
    x,w=np.polynomial.legendre.leggauss(10); ed=np.linspace(s0-1,s1+1,n1+1); s=((ed[1:]-ed[:-1])[:,None]*(x+1)/2+ed[:-1,None]).ravel(); ws=((ed[1:]-ed[:-1])[:,None]*w/2).ravel()
    t,wt=np.polynomial.legendre.leggauss(n2); th=(t+1)*math.pi/4; wt=wt*math.pi/4; R=np.exp(s)[:,None]; z,r=R*np.cos(th),R*np.sin(th); xr,wr=np.polynomial.legendre.leggauss(n3)
    def grad(k):
        c,h=RING[k]; gz=0;gy=0
        for a,b in zip(xr,wr):
            q=c+h*a; m=bump(k,q)*q*h*b*(2/math.pi)*2*math.pi; A=z*z+r*r+q*q; B=2*r*q; D=A*A-B*B; f=(A*A+B*B/2)*D**-2.5       # int dphi (A-B cos)^-3 = 2 pi f
            fA=2*A*D**-2.5-5*A*(A*A+B*B/2)*D**-3.5; fB=B*D**-2.5+5*B*(A*A+B*B/2)*D**-3.5
            gz=gz+m*(4*z**3*f+z**4*fA*2*z); gy=gy+m*z**4*(fA*2*r+fB*2*q)
        return gz,gy
    B,C,A,D=[grad(k) for k in split]; return .5*float((2*math.pi*np.sin(th)/np.cos(th)**3*wt*ws[:,None]*R**4/1.*(B[0]*C[0]+B[1]*C[1])*(A[0]*D[0]+A[1]*D[1])/R**4).sum())
SG={"ABE":1,"ACE":1,"ADE":1,"BDE":1,"CDE":1,"ABDE":-1,"ACDE":-1,"BCE":-1,"AE":-1,"DE":-1}
def QE(split,dl,eta):
    b,c,a,d=[data[k] for k in split]; tot=0.;mx=0
    for X,sg in SG.items():
        x=lambda p:float(p in X); u=-dl*((1-x("B"))*b+(1-x("C"))*c+eta*((1-x("A"))*a+(1-x("D"))*d)); v=-dl*(x("A")*a+x("D")*d+eta*(x("B")*b+x("C")*c)); F,it=area(u,v); tot+=sg*F; mx=max(mx,it)
    return tot,mx
print("D=5 rings (centre, half width):",RING,"mesh",NS,NT,"unknowns",2*len(fr)); ok=True
for name,split in (("B,C inner pair, A,D outer pair",(0,1,2,3)),("alternating B,A,C,D",(0,2,1,3))):
    c4,c2=fe(split); ck=kernel_c4(split); print("layout",name,": c4 mesh %.6e kernel %.6e | c2 mesh %.5e"%(c4,ck,c2)); L=[]
    for dl in (.1,.2,.3): 
        q,it=QE(split,dl,0.); L.append(q/dl**4); print("  eta=0 delta=%.1f 4G Q_E=%.8e  Q_E/delta^4=%.6e  -c4(mesh)=%.6e ratio %.5f  iterations %d"%(dl,q,L[-1],-c4,-L[-1]/c4,it),flush=True)
    ex=(4*L[0]-L[1])/3; print("  limit delta->0 from 0.1, 0.2: %.6e, difference to -c4(mesh) relative %.1e"%(ex,abs(ex/c4+1))); ok&=abs(ex/c4+1)<2e-3 and abs(ck/c4-1)<.05
    if c4>0:
        dl=.2; eta=c4/c2*dl**2/4; q,it=QE(split,dl,eta); print("  spacelike lenses: delta=0.2 eta=%.3e 4G Q_E=%.6e (leading orders %.6e)"%(eta,q,-c4*dl**4+c2*eta*dl**2)); ok&=q<0
print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED")
