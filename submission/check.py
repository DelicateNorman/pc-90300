"""Small independent diagnostics accompanying PC-90300. Run without -O."""
from itertools import combinations, product
from math import comb
import numpy as np

rng = np.random.default_rng(90300)


def basis(cols):
    piv, used = {}, set()
    for i, x in enumerate(cols):
        while x and x.bit_length() in piv:
            x ^= piv[x.bit_length()]
        if x:
            piv[x.bit_length()] = x
            used.add(i)
    return used


def binary():
    # Enumerate the subspaces of the even-weight hyperplane at length 8,
    # via unique RREF on the first seven coordinates. Use the ACTUAL
    # intersection and exclusive set sizes for a sharper enumerator check.
    cases, maxima = 0, {}
    for p in range(8):
        for piv in combinations(range(7), p):
            places = [(a, i) for a, j in enumerate(piv)
                      for i in range(j+1, 7) if i not in piv]
            for mask in range(1 << len(places)):
                rows = [1 << j for j in piv]
                for t, (a, i) in enumerate(places):
                    rows[a] |= ((mask >> t) & 1) << i
                rows = [x | ((x.bit_count() % 2) << 7) for x in rows]
                cols = [sum(((x >> i) & 1) << a for a, x in enumerate(rows))
                        for i in range(8)]
                gram = [sum(((x & y).bit_count() % 2) << a
                            for a, y in enumerate(rows)) for x in rows]
                rank = len(basis(gram))
                order = [i for i in range(8) if i not in piv] + list(piv)
                alt = {order[i] for i in basis([cols[i] for i in order])}
                t = len(alt.intersection(piv))
                assert len(alt) == p and t <= rank and rank % 2 == 0
                words = [0]
                for x in rows:
                    words += [x ^ y for y in words]
                count = sum(x.bit_count() == 4 for x in words)
                cap = 2*sum(comb(t,a)*sum(comb(p-t,j) for j in range((4-a)//2+1))
                            for a in range(5))
                assert count <= cap
                maxima[rank] = max(maxima.get(rank, 0), count)
                cases += 1
    assert cases == 29212
    print("Even binary spaces L=8:", cases, "max weight-four counts by rank", maxima)


I = np.eye(2)
X = I[::-1]
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1.,-1.])


def kron(*ops):
    x = np.ones((1,1))
    for op in ops:
        x = np.kron(x,op)
    return x


def jw(m):
    return np.array([kron(*([Z]*i+[op]+[I]*(m-i-1)))
                     for i in range(m) for op in (X,Y)])


def rngmat(a,b):
    return rng.normal(size=(a,b))+1j*rng.normal(size=(a,b))


def near(x,y):
    assert np.max(abs(x-y)) < 2e-9


def quartics(c):
    return np.array([a@b@d@e for a,b,d,e in combinations(c,4)])


def null(A):
    _, s, V = np.linalg.svd(A, full_matrices=True)
    return V[(s>1e-8).sum():].conj().T


def annihilators(c, W):
    return null((c @ W).reshape(len(c),-1).T)


def span(M):
    u,s,_ = np.linalg.svd(M,full_matrices=False)
    return u[:,s>1e-8]


def gaussian():
    n=4
    c=jw(n)
    f=jw(n-1)
    tested, wrong = 0, 0
    for rep in range(25):
        O = np.eye(8) if rep==0 else np.linalg.qr(rng.normal(size=(8,8)))[0]
        a = np.einsum('ij,jkl->ikl',O,c)
        for s in (2,3,4):
            S = a[:2*s:2]+1j*a[1:2*s:2]
            W = null(np.vstack(S))
            assert W.shape[1]==2**(n-s)
            U = O[:2*s:2].T+1j*O[1:2*s:2].T
            for b in range(2):
                V = span(W.reshape(2,8,-1)[b])
                if V.shape[1]==0:
                    continue
                assert annihilators(f,V).shape[1] >= s-1
                e = np.array([1,1j*(2*b-1)])
                near((X+e[1]*Y)[b],0.)

                for bra in (True,False):
                    L = U[2:] @ null(((e if bra else e.conj())@U[:2])[None])
                    err = np.max(abs(np.einsum('ir,ijk,kl->rjl',L,f,V)))
                    if bra:
                        assert err<1e-9
                    else:
                        wrong += int(err>1e-6)
                tested += 1
    assert wrong>100
    print("Occupation contractions:",tested,"wrong ket convention rejected:",wrong)
    q = quartics(c)
    errs = []
    for _ in range(16):
        O=np.linalg.qr(rng.normal(size=(8,8)))[0]
        t=quartics(np.einsum('ij,jkl->ikl',O,c))
        U=span(rngmat(16,3))
        vals=[np.sum(abs(U.conj().T@a@U)**2) for a in (q,t)]
        near(vals[0],vals[1])
        errs.append(abs(vals[0]-vals[1]))
    print("Quartic rotation tests:",len(errs),"max residual %.2g"%max(errs))


def gadgets(dim):
    # Random instrument on a qubit memory and dim states of the fresh copy.
    T=np.linalg.qr(rngmat(2*dim,2*dim))[0]
    return T.reshape(dim,2,2,dim)


def hidden(M,G):
    # Build the two operations from the SAME B_s with different weights.
    out=[]
    for T in M:
        W = span(T.reshape(4,-1).conj().T)
        eig, vec = np.linalg.eigh(W.conj().T @ G @ W)
        B=np.einsum('oid,ds->soi',T,W@vec)/np.sqrt(G.shape[0])
        out.append((B,eig,W))
    return out


def apply(B,s):
    return B@s@B.conj().transpose(0,2,1)


def direct(M,s,rho):
    T=M.reshape(len(M),2,-1)
    return T@kron(s,rho)@T.conj().transpose(0,2,1)


def adaptive():
    theta=3/8
    d=8
    flat=np.eye(d)/d
    A=gadgets(d)
    second=[gadgets(d) for i in range(d)]
    s=kron(np.array([[.8,.2j],[-.2j,.2]]))
    p=direct(A,s,flat)
    pairs=0
    gaps=[]
    for G in quartics(jw(3)):
        blocks=hidden(A,G)
        ref=[hidden(M,G) for M in second]
        for z in (-1,1):
            alt=flat@(np.eye(d)+z*theta*G)
            q=direct(A,s,alt)
            KL,KLhi,budget=0.,0.,0.
            for i,(B,l,W) in enumerate(blocks):
                P=apply(B,s)
                a=1+z*theta*l
                near(P.sum(0),p[i])
                near((P*a[:,None,None]).sum(0),q[i])
                budget += (P.trace(axis1=1,axis2=2).real @ (l*l))
                D0=direct(second[i],p[i],flat)
                D1=direct(second[i],q[i],alt)
                for j,(C,t,V) in enumerate(ref[i]):
                    joint=C[None]@P[:,None]@C.conj().transpose(0,2,1)[None]
                    ratios=a[:,None]*(1+z*theta*t)[None,:]
                    near(joint.sum((0,1)),D0[j])
                    near((joint*ratios[:,:,None,None]).sum((0,1)),D1[j])
                    prob=joint.trace(axis1=2,axis2=3).real
                    KLhi -= np.sum(prob*np.log(ratios))
                    # Final measurement of the retained qubit in Z.
                    x,y=np.diag(D0[j]).real,np.diag(D1[j]).real
                    KL += x@np.log(x/y)
                    # Charge using the original averaged memory, not P_s.
                    T=second[i][j]
                    R=(
                        np.einsum("ij,ojd,oie->de",p[i],T.conj(),T)/d)
                    w=(R@G@V@V.conj().T@G).trace().real
                    near(w, prob.sum(axis=0)@(t*t))
                    budget += w
            upper=budget*theta**2/(2*(1-theta))
            assert KL>0 and KL<KLhi<upper
            gaps.append((KLhi-KL,upper-KLhi))
            pairs += d*d
    print("Adaptive 2-round paths incl. both signs:",pairs,
          "min KL gaps %.3g, %.3g"%tuple(np.min(gaps,axis=0)))


def boundary():
    # Occupation masks from actual Jordan-Wigner Pauli actions.
    for r in range(2,13):
        masks=[(1<<i)^(1<<j) for i,j in combinations(range(r),2)]
        W={0,*masks}
        pairs=[(1<<(i//2))^(1<<(j//2)) for i,j in combinations(range(2*r),2)]
        from collections import Counter
        freq=Counter(pairs)
        def charge(w):
            return freq[0]*sum(freq[w^v] for v in W)
        c=charge(0)
        assert c==r*r+2*r*r*(r-1)
        weighted=(c+sum(charge(w) for w in masks)/len(masks))/2
        assert weighted >= r*r*(r-1)
        assert len(W)==1+comb(r,2)
    print("Vacuum/two-flip obstruction: r=2..12 verified")
    # Dense effect validation of the Pauli twirl at r=2.
    R=np.diag([.5,0,0,.5]+[0]*12)
    Q=np.array([kron(*a) for a in product([I,X,Y,Z],repeat=4)])
    effects=(Q@R@Q)/16
    near(effects.sum(0),np.eye(16))
    c=jw(4)
    words=[a@b@f@g for a,b in combinations(c[:4],2) for f,g in combinations(c[4:],2)]
    val=sum(np.trace(effects@G@(32*effects)@G,axis1=1,axis2=2).sum()/16 for G in words)
    near(val,12)
    print("Twirl: 256 effects complete, total charge",round(val.real))


def cover():
    tested=0
    for n in range(2,10):
        for k in range(4,2*n+1):
            b=k//4
            for a in combinations(range(2*n),2):
                for f in combinations(range(2*n),2):
                    modes={a[0]//2,a[1]//2,n+f[0]//2,n+f[1]//2}
                    groups={i//b for i in modes}
                    assert len(groups)*b<=k
                    tested+=1
    print("Assigned targets respecting k-qubit limit:",tested)


def candidate():
    # Deterministic small hard-family instances as input for [1].
    c=jw(4)
    G=-c[0]@c[1]@c[4]@c[5]
    H=-c[2]@c[3]@c[6]@c[7]
    base=(np.eye(16)+3/8*G)/16
    states=[base,base@(np.eye(16)+3/8*H),base@(np.eye(16)-3/8*H)]
    near(np.max(abs(np.imag(states))),0)
    import json
    from pathlib import Path
    data=dict(n=2,mode="state",states=np.real(states).tolist())
    path=Path(__file__).with_name("candidate.json")
    assert json.loads(path.read_text())==data
    for state,true in zip(states,[0,3/8,-3/8]):
        near((state@G).trace(),3/8)
        near((state@H).trace(),true)
    print("Small-state file: one base and two signed extensions verified")


def geometry():
    # Independent test of (7): start from occupation slices and physically
    # rotate their state vectors by quadratic unitaries in Fock space.
    m=4
    c=jw(m)
    g=quartics(c)
    quarter=[-x@y@u@v for x,y in combinations(c[:4],2)
             for u,v in combinations(c[4:],2)]
    pairs=np.array([1j*x@y for x,y in combinations(c,2)])
    runs=0
    for _ in range(10):
        U=np.eye(2**m)
        for a,b in combinations(c,2):
            t=rng.uniform(-2.,2.)
            U=(np.cos(t)*np.eye(16)+np.sin(t)*a@b)@U
        near(U.conj().T@U,np.eye(16))
        for l in range(m+1):
            T=U[:,:2**l]
            mats=T.conj().T@g@T
            val=comb(m-l,2)+(m-l)*comb(2*l,2)+comb(2*l,4)
            near(np.sum(mats.conj().transpose(0,2,1)@mats,axis=0),val*np.eye(2**l))
            runs+=1
        assert np.min(abs(np.diagonal(U.conj().T@pairs@U, axis1=1,axis2=2)))>1e-10
        for z in (-1,1):
            for e in range(len(quarter)):
                f=len(quarter)-1-e
                # Complementary pairs on each side (n=2).
                A=(np.eye(16)+z*3/8*quarter[e])@quarter[f]
                assert min(abs(np.diag(U.conj().T@A@U)))>1e-10
    print("Gaussian energy identities:",runs,"bilinear/occupied visibility:",
          10*16*len(pairs),10*16*2*len(quarter))


if __name__=="__main__":
    binary()
    gaussian()
    adaptive()
    boundary()
    cover()
    candidate()
    geometry()
