"""Schwarzschild check in two frames, including the nabla-nabla-Riemann term (paper Sec. 5).

Schwarzschild with M = 1 at r0 = 32/7 (f = 1 - 2M/r0 = 9/16, so every frame component is rational), equator.
Riemann and nabla nabla Riemann are computed from the metric, transformed to an orthonormal frame of
(a) the static frame and (b) a frame boosted tangentially (along e_phi) with speed v = 3/5.
Checks: Ricci-flatness of R and of nabla nabla R; the Ricci identity
[nabla_m, nabla_n] R_abcd = -R^p_amn R_pbcd - ... (exact); E^2 = 6 M^2 / r0^6 in the static frame.
Then the diamond volume at order l^4 (acd.acd_volume) with and without the -(1/20) nabla nabla R term of the
metric, in both frames. The two frames give two linear equations for (alpha, beta) in alpha E^2 + beta B^2.
Finally, the nabla nabla R contribution is shown to be exactly zero while a random (non-geometric) 6-index
array in the same slot gives a nonzero volume, so the code path is live.
"""
import os, sys, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from itertools import product
from acd import acd_volume, EB_of, check_riemann
t0=time.time()
T_,R_,th,ph=sp.symbols('t r theta phi'); X=[T_,R_,th,ph]; M=1
f=1-2*M/R_
g=sp.diag(-f,1/f,R_**2,R_**2*sp.sin(th)**2); gi=g.inv(); N=range(4)
Gam=[[[sp.simplify(sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in N)/2) for c in N] for b in N] for a in N]
# R^a_bcd = d_c Gam^a_db - d_d Gam^a_cb + Gam^a_ce Gam^e_db - Gam^a_de Gam^e_cb (MTW)
Rup=[[[[sp.simplify(sp.diff(Gam[a][d][b],X[c])-sp.diff(Gam[a][c][b],X[d])+sum(Gam[a][c][e]*Gam[e][d][b]-Gam[a][d][e]*Gam[e][c][b] for e in N)) for d in N] for c in N] for b in N] for a in N]
Rl=[[[[sp.simplify(sum(g[a,p]*Rup[p][b][c][d] for p in N)) for d in N] for c in N] for b in N] for a in N]
def nabla(Tn, rank):
    # Tn: nested list rank 'rank' (all lower); returns rank+1 with derivative index FIRST
    out={}
    for idx in product(N,repeat=rank+1):
        e=idx[0]; rest=idx[1:]
        get=lambda ii: Tn[ii[0]][ii[1]][ii[2]][ii[3]] if rank==4 else Tn[ii[0]][ii[1]][ii[2]][ii[3]][ii[4]]
        v=sp.diff(get(rest),X[e])
        for k in range(rank):
            for p in N:
                G=Gam[p][e][rest[k]]
                if G!=0:
                    rr=list(rest); rr[k]=p; v-=G*get(rr)
        out[idx]=v
    return out
def tolist(dct,rank):
    if rank==5: return [[[[[dct[(a,b,c,d,e)] for e in N] for d in N] for c in N] for b in N] for a in N]
dR=nabla(Rl,4); dR={k:sp.simplify(v) for k,v in dR.items()}
pt={R_:sp.Rational(32,7),th:sp.pi/2}
dRl=tolist(dR,5)
ddR={}
for idx in product(N,repeat=6):
    m=idx[0]; rest=idx[1:]
    v=sp.diff(dRl[rest[0]][rest[1]][rest[2]][rest[3]][rest[4]],X[m])
    for k in range(5):
        for p in N:
            G=Gam[p][m][rest[k]]
            if G!=0:
                rr=list(rest); rr[k]=p; v-=G*dRl[rr[0]][rr[1]][rr[2]][rr[3]][rr[4]]
    w=sp.simplify(v.subs(pt))
    if w.has(sp.nan) or w.has(sp.zoo):
        w=sp.simplify(sp.simplify(v.rewrite(sp.sin)).subs(pt))
    assert not (w.has(sp.nan) or w.has(sp.zoo)), idx
    ddR[idx]=sp.sympify(w)
print('ddR done',time.time()-t0,flush=True)
fv=f.subs(pt); rv=pt[R_]
# orthonormal static frame components: e_0=d_t/sqrt f, e_1=sqrt f d_r, e_2=d_th/r, e_3=d_ph/r
scale=[1/sp.sqrt(fv), sp.sqrt(fv), 1/rv, 1/rv]
Rf=[[[[sp.sympify(Rl[a][b][c][d].subs(pt)*scale[a]*scale[b]*scale[c]*scale[d]) for d in N] for c in N] for b in N] for a in N]
Tf={idx: v*sp.prod([scale[i] for i in idx]) for idx,v in ddR.items()}
def boost(v):
    gm=1/sp.sqrt(1-v**2)
    L=[[gm,0,0,gm*v],[0,1,0,0],[0,0,1,0],[gm*v,0,0,gm]]  # new e_A = L[A][B] old e_B
    return L
def transform(comp, rank, L):
    cur=dict(comp)
    for k in range(rank):
        new={}
        for idx in product(N,repeat=rank):
            new[idx]=sum(L[idx[k]][B]*cur[idx[:k]+(B,)+idx[k+1:]] for B in N if L[idx[k]][B]!=0)
        cur=new
    return cur
Rdict={(a,b,c,d):Rf[a][b][c][d] for a,b,c,d in product(N,repeat=4)}
res={}
for name,v in [('static',0),('boost_v=3/5',sp.Rational(3,5))]:
    L=boost(v)
    Rb=transform(Rdict,4,L); Tb=transform(Tf,6,L)
    C=[[[[sp.sympify(Rb[(a,b,c,d)]) for d in N] for c in N] for b in N] for a in N]
    T=[[[[[[sp.sympify(Tb[(a,b,c,d,e,f_)]) for f_ in N] for e in N] for d in N] for c in N] for b in N] for a in N]
    check_riemann(C)
    Em,Bm=EB_of(C); E2=sum(x**2 for x in Em); B2=sum(x**2 for x in Bm)
    # consistency: contracted Bianchi grad^a C_abcd = 0 cannot be checked at second order here; check
    # Ricci-flatness of grad-grad-R: eta^{ac} T_{mn a b c d} = 0
    eta=[-1,1,1,1]
    ric=max(abs(sum(eta[a]*T[m][n_][a][b][a][d] for a in N)) for m,n_,b,d in product(N,repeat=4))
    # commutator check: T_mn - T_nm = Riemann*Riemann terms (Ricci identity), max mismatch
    def comm(m,n_,a,b,c,d):
        lhs=T[m][n_][a][b][c][d]-T[n_][m][a][b][c][d]
        rhs=0
        for idx_pos,(i) in enumerate((a,b,c,d)):
            for p in N:
                Rp=eta[p]*C[p][i][m][n_]  # R^p_{i m n}
                if Rp!=0:
                    ii=[a,b,c,d]; ii[idx_pos]=p; rhs-=Rp*C[ii[0]][ii[1]][ii[2]][ii[3]]
        return lhs-rhs
    cm=sum(1 for ix in product(N,repeat=6) if sp.simplify(comm(*ix))!=0)
    print(name,'E2',E2,'B2',B2,' 6/r^6=',6/rv**6,' Ricci(ddR)=',ric,' Ricci-identity: number of mismatched components =',cm,flush=True)
    o_full=acd_volume(C,T); o_noT=acd_volume(C,None)
    print('  with ddR :',o_full,flush=True); print('  without  :',o_noT,flush=True)
    res[name]=(E2,B2,o_full,o_noT)
al,be=sp.symbols('alpha beta')
for key in ['total4','boundary']:
    for which,ix in [('with ddR',2),('without ddR',3)]:
        (E1,B1,*o1),(E2_,B2_,*o2)=res['static'],res['boost_v=3/5']
        sol=sp.solve([al*E1+be*B1-o1[ix-2][key], al*E2_+be*B2_-o2[ix-2][key]],[al,be])
        print(key,which,'alpha=',sol[al],' beta=',sol[be],' alpha+beta=',sp.sympify(sol[al]+sol[be]))


ok = True
for name,(E2v,B2v,of,on) in res.items():
    ok = ok and of == on
st = res['static']
ok = ok and st[0] == sp.Rational(6) / sp.Rational(32, 7) ** 6 and st[1] == 0
print('static frame: (V/V_flat - 1)/l^4 =', st[2]['total4'], ' = 17/630 E^2 :', st[2]['total4'] == sp.Rational(17, 630) * st[0],
      '  i.e. 17 M^2/(105 r^6) :', st[2]['total4'] == sp.Rational(17, 105) / sp.Rational(32, 7) ** 6)
print('Wang Eq. 79 would give 254 M^2/(1575 r^6): ratio corrected/Wang =', sp.Rational(17, 105) / sp.Rational(254, 1575))
E1, B1, o1, _ = res['static']; E2b, B2b, o2, _ = res['boost_v=3/5']
sol = sp.solve([al * E1 + be * B1 - o1['total4'], al * E2b + be * B2b - o2['total4']], [al, be])
ok = ok and sol[al] == sp.Rational(17, 630) and sol[be] == sp.Rational(1, 210)
# nabla nabla R alone, and a random array in the same slot
Z = [[[[0] * 4 for _ in N] for _ in N] for _ in N]
Tl = [[[[[[sp.sympify(Tf[(a, b, c, d, e, f_)]) for f_ in N] for e in N] for d in N] for c in N] for b in N] for a in N]
oT = acd_volume(Z, Tl)
rng = random.Random(0)
Tr = [[[[[[sp.Rational(rng.randint(-3, 3)) for f_ in N] for e in N] for d in N] for c in N] for b in N] for a in N]
oR = acd_volume(Z, Tr)['total4']
print('volume from the nabla nabla R term alone (static frame):', oT['total4'], '   random array in the same slot:', oR)
ok = ok and oT['total4'] == 0 and oR != 0
# closed form for a tangential boost with speed v: E^2 and B^2 from the static E = (M/r^3) diag(-2, 1, 1), B = 0
from acd import weyl_from_EB, EB_invariants
v_ = sp.symbols('v', positive=True)
Cst = weyl_from_EB([[-2, 0, 0], [0, 1, 0], [0, 0, 1]], [[0] * 3] * 3)   # units M/r^3 = 1, frame (r, theta, phi)
Lv = boost(v_)
Cv = transform({(a, b, c, d): Cst[a][b][c][d] for a, b, c, d in product(N, repeat=4)}, 4, Lv)
Cv = [[[[sp.simplify(Cv[(a, b, c, d)]) for d in N] for c in N] for b in N] for a in N]
E2v, B2v, _ = EB_invariants(Cv)
E2v, B2v = sp.factor(sp.simplify(E2v)), sp.factor(sp.simplify(B2v))
relv = sp.factor(sp.simplify(sp.Rational(17, 630) * E2v + B2v / 210))
print('tangential boost v (units M^2/r^6): E^2 =', E2v, ', B^2 =', B2v)
print('   (V/V_flat - 1)/l^4 = M^2/r^6 *', relv, '  [= (17 + 26 v^2 + 17 v^4)/(105 (1 - v^2)^2)]:',
      sp.simplify(relv - (17 + 26 * v_ ** 2 + 17 * v_ ** 4) / (105 * (1 - v_ ** 2) ** 2)) == 0)
chk = sp.simplify(relv.subs(v_, sp.Rational(3, 5)) / sp.Rational(32, 7) ** 6 - res['boost_v=3/5'][2]['total4'])
print('   agrees with the full v = 3/5 computation above:', chk == 0)
ok = ok and chk == 0
print('PASS' if ok else 'FAIL', ' time', round(time.time() - t0, 1), 's')
