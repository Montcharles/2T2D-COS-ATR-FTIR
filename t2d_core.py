"""2T2D-COS core (Noda 2018): homo-mode maps per region, hetero-mode C=O/amide x CH, noise floor,
exact permutation tests, sign consistency, reference-inversion identity and preprocessing sensitivity."""
import sys; sys.path.insert(0,'/home/claude/ftir/code')
import numpy as np, pandas as pd, itertools, pickle
from scipy import stats
from scipy.ndimage import maximum_filter
from scipy.signal import savgol_filter
from prep import load, preprocess, rubberband, GROUPS, REPS, SG, CUT, REG_NORM

COMPS=[('IONPs','Control'),('IONPs@OA','Control'),('IONPs@OA','IONPs')]
REGIONS={'CH':(2800,3000),'FP':(1350,1800),'CARB':(950,1200)}
STEP=2           # 0.5 cm-1 grid -> 1 cm-1 for correlation analysis
ASSIGN=[(2960,'νasCH3'),(2924,'νasCH2'),(2874,'νsCH3'),(2853,'νsCH2'),(1746,'νC=O ester'),(1739,'νC=O ester'),
        (1725,'νC=O (COOH)'),(1692,'amide I (β-turn/antiparallel β)'),(1679,'amide I (β-turn)'),(1661,'amide I (turns)'),
        (1652,'amide I (α-helix)'),(1644,'amide I (unordered)'),(1633,'amide I (β-sheet)'),(1625,'amide I (β-sheet)'),
        (1605,'νasCOO−/aromatic C=C'),(1594,'νasCOO−/aromatic C=C'),(1546,'amide II'),(1536,'amide II'),(1515,'aromatic C=C'),
        (1454,'δCH2/δasCH3'),(1414,'νsCOO−'),(1397,'νsCOO−'),(1370,'δCH3/δC–H'),(1158,'νasC–O–C'),(1103,'νC–O/νC–C'),
        (1072,'νC–O'),(1050,'νC–O'),(1032,'νC–O (carbohydrates)'),(1008,'νC–O'),(956,'νC–C/δC–O')]
def assign(v,tol=8):
    d=[(abs(v-p),a) for p,a in ASSIGN]; m=min(d); return m[1] if m[0]<=tol else '—'

def t2d(s,r):
    return 0.5*(np.outer(s,s)+np.outer(r,r)), 0.5*(np.outer(s,r)-np.outer(r,s))
def t2d_het(sx,rx,sy,ry):
    return 0.5*(np.outer(sx,sy)+np.outer(rx,ry)), 0.5*(np.outer(sx,ry)-np.outer(rx,sy))

def region_data(nu2,P,reg,mode='rubber'):
    lo,hi=REGIONS[reg]; m=(nu2>=lo)&(nu2<=hi); w=nu2[m][::STEP]
    D={}
    for g in GROUPS:
        Y=P[g][:,m]
        if reg=='CH' or mode=='linear':     # local two-point linear baseline (OH shoulder under CH; sensitivity option)
            k=10
            a=Y[:,:k].mean(1,keepdims=True); b=Y[:,-k:].mean(1,keepdims=True); x=np.linspace(0,1,Y.shape[1])
            Y=Y-(a+(b-a)*x)
        D[g]=Y[:,::STEP]
    return w,D

def floor_sigma(D,het=None):
    """SD of asynchronous intensities from all within-group replicate pairs (18 pairs)."""
    vals=[]
    for g in GROUPS:
        for i,j in itertools.combinations(range(4),2):
            if het is None:
                _,Ps=t2d(D[g][i],D[g][j]); vals.append(Ps[np.triu_indices(Ps.shape[0],1)])
            else:
                Hx,Hy=het; _,Ps=t2d_het(Hx[g][i],Hx[g][j],Hy[g][i],Hy[g][j]); vals.append(Ps.ravel())
    v=np.concatenate(vals); return v.std(ddof=1)

SPLITS=list(itertools.combinations(range(8),4))       # 70 ordered labelings (35 distinct partitions x 2 orientations)
def perm_p(S,R,i,k,Sy=None,Ry=None):
    """exact two-sided permutation p for Psi at (i,k); homo if Sy is None."""
    A=np.vstack([S,R]); Ay=A if Sy is None else np.vstack([Sy,Ry])
    def psi(ix):
        jx=[q for q in range(8) if q not in ix]
        s=A[list(ix)].mean(0); r=A[jx].mean(0); sy=Ay[list(ix)].mean(0); ry=Ay[jx].mean(0)
        return 0.5*(s[i]*ry[k]-r[i]*sy[k])
    obs=psi(tuple(range(4)))
    null=np.array([psi(ix) for ix in SPLITS])
    return obs,(np.abs(null)>=abs(obs)-1e-18).mean()

def consistency(S,R,i,k,sign,Sy=None,Ry=None):
    Sy=S if Sy is None else Sy; Ry=R if Ry is None else Ry
    v=[np.sign(0.5*(S[a][i]*Ry[b][k]-R[b][i]*Sy[a][k])) for a in range(4) for b in range(4)]
    return np.mean(np.array(v)==sign)

def find_peaks(Psi,w,thr,homo=True,size=11):
    A=np.abs(Psi); loc=(A==maximum_filter(A,size=size,mode='constant'))&(A>thr)
    if homo:
        I,K=np.where(loc); keep=[(i,k) for i,k in zip(I,K) if w[i]>w[k]+3]   # ν1 > ν2 (upper triangle in wavenumber)
    else:
        I,K=np.where(loc); keep=list(zip(I,K))
    return keep

def run(P,nu2,tag='main',mode='rubber',want_maps=True):
    out={'regions':{},'peaks':[],'floors':[]}
    for reg in REGIONS:
        w,D=region_data(nu2,P,reg,mode); sig=floor_sigma(D); thr=3*sig
        out['floors'].append(dict(analysis='homo-mode',region=reg,range_cm1=f'{REGIONS[reg][1]}–{REGIONS[reg][0]}',
                                   sigma=sig,threshold_3sigma=thr,n_pairs=18))
        maps={}
        for s,r in COMPS:
            S,R=D[s],D[r]; Phi,Psi=t2d(S.mean(0),R.mean(0)); maps[(s,r)]=(Phi,Psi)
            for i,k in find_peaks(Psi,w,thr):
                v=Psi[i,k]; sg=np.sign(v)
                _,p=perm_p(S,R,i,k); c=consistency(S,R,i,k,sg)
                rs=S.mean(0)[i]/S.mean(0)[k]; rr=R.mean(0)[i]/R.mean(0)[k]
                out['peaks'].append(dict(analysis='homo-mode',region=reg,sample=s,reference=r,nu1=w[i],nu2=w[k],
                    assignment_nu1=assign(w[i]),assignment_nu2=assign(w[k]),Psi=v,sign='+' if v>0 else '−',
                    Psi_over_3sigma=abs(v)/thr,sign_consistency_16pairs=c,perm_p_exact=p,
                    ratio_I1_I2_sample=rs,ratio_I1_I2_reference=rr,
                    reading=f'I{w[i]:.0f}/I{w[k]:.0f} {"higher" if v>0 else "lower"} in {s} than in {r}'))
        out['regions'][reg]=dict(w=w,D=D,thr=thr,maps=maps if want_maps else None)
    # hetero-mode: x = 1800–1350 (C=O/amide/bending), y = 3000–2800 (CH stretching)
    wx,Dx=region_data(nu2,P,'FP',mode); wy,Dy=region_data(nu2,P,'CH',mode)
    sig=floor_sigma(None,het=(Dx,Dy)); thr=3*sig
    out['floors'].append(dict(analysis='hetero-mode',region='FP x CH',range_cm1='1800–1350 x 3000–2800',sigma=sig,threshold_3sigma=thr,n_pairs=18))
    hm={}
    for s,r in COMPS:
        Phi,Psi=t2d_het(Dx[s].mean(0),Dx[r].mean(0),Dy[s].mean(0),Dy[r].mean(0)); hm[(s,r)]=(Phi,Psi)
        for i,k in find_peaks(Psi,None,thr,homo=False):
            v=Psi[i,k]; sg=np.sign(v)
            _,p=perm_p(Dx[s],Dx[r],i,k,Dy[s],Dy[r]); c=consistency(Dx[s],Dx[r],i,k,sg,Dy[s],Dy[r])
            out['peaks'].append(dict(analysis='hetero-mode',region='FP x CH',sample=s,reference=r,nu1=wx[i],nu2=wy[k],
                assignment_nu1=assign(wx[i]),assignment_nu2=assign(wy[k]),Psi=v,sign='+' if v>0 else '−',
                Psi_over_3sigma=abs(v)/thr,sign_consistency_16pairs=c,perm_p_exact=p,
                ratio_I1_I2_sample=Dx[s].mean(0)[i]/Dy[s].mean(0)[k],ratio_I1_I2_reference=Dx[r].mean(0)[i]/Dy[r].mean(0)[k],
                reading=f'I{wx[i]:.0f}/I{wy[k]:.0f} {"higher" if v>0 else "lower"} in {s} than in {r}'))
    out['hetero']=dict(wx=wx,wy=wy,Dx=Dx,Dy=Dy,thr=thr,maps=hm)
    pk=pd.DataFrame(out['peaks'])
    pk['q_BH (within analysis)']=np.nan
    for a in pk.analysis.unique():
        m=pk.analysis==a; pk.loc[m,'q_BH (within analysis)']=stats.false_discovery_control(pk.loc[m,'perm_p_exact'],method='bh')
    out['peaks']=pk; out['floors']=pd.DataFrame(out['floors'])
    return out

if __name__=='__main__':
    nu,X=load(); nu2,P=preprocess(nu,X)
    res=run(P,nu2)
    # reference-inversion identity
    ident=[]
    for reg,d in res['regions'].items():
        for s,r in COMPS:
            _,Psr=t2d(d['D'][s].mean(0),d['D'][r].mean(0)); _,Prs=t2d(d['D'][r].mean(0),d['D'][s].mean(0))
            ident.append(dict(region=reg,sample=s,reference=r,max_abs_Psi=np.abs(Psr).max(),
                              max_abs_Psi_sr_plus_Psi_rs=np.abs(Psr+Prs).max(),
                              sign_agreement_after_inversion=float(np.mean(np.sign(Psr[np.abs(Psr)>d['thr']])==-np.sign(Prs[np.abs(Psr)>d['thr']]))) if (np.abs(Psr)>d['thr']).any() else np.nan))
    res['inversion']=pd.DataFrame(ident)
    # preprocessing sensitivity: alternative pipelines, sign of each accepted peak
    import prep as PR
    alts={}
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    def als(y,lam=1e6,p=0.001,niter=10):
        L=len(y); Dm=sparse.diags([1,-2,1],[0,-1,-2],shape=(L,L-2)); DD=lam*Dm.dot(Dm.T); w=np.ones(L)
        for _ in range(niter):
            Wm=sparse.spdiags(w,0,L,L); z=spsolve((Wm+DD).tocsc(),w*y); w=p*(y>z)+(1-p)*(y<z)
        return z
    def prep_alt(kind):
        m=(nu>=CUT[0])&(nu<=CUT[1]); n2=nu[m]; mask=np.zeros(m.sum(),bool)
        for a,b in REG_NORM: mask|=(n2>=a)&(n2<=b)
        out={}
        for g,Y in X.items():
            Z=[]
            for y in Y[:,m]:
                if kind!='no smoothing': y=savgol_filter(y,**(SG if kind!='SG 13 pt' else dict(window_length=13,polyorder=2)))
                z=y-(als(y) if kind=='ALS baseline' else rubberband(n2,y))
                if kind=='SNV (not recommended)': z=(y-y[mask].mean())/y[mask].std()
                else: z=z/(np.abs(z[mask]).sum() if kind=='area normalisation' else np.linalg.norm(z[mask]))
                Z.append(z)
            out[g]=np.array(Z)
        return n2,out
    pk=res['peaks']; sens=pk[['analysis','region','sample','reference','nu1','nu2','sign']].copy()
    for kind in ['no smoothing','SG 13 pt','area normalisation','ALS baseline','linear region baseline','SNV (not recommended)']:
        if kind=='linear region baseline': n2,PA=nu2,P; mode='linear'
        else: n2,PA=prep_alt(kind); mode='rubber'
        rr=run(PA,n2,mode=mode,want_maps=True)
        col=[]
        for _,q in pk.iterrows():
            if q.analysis=='homo-mode':
                d=rr['regions'][q.region]; w=d['w']; i=np.argmin(abs(w-q.nu1)); k=np.argmin(abs(w-q.nu2)); v=d['maps'][(q['sample'],q.reference)][1][i,k]; thr=d['thr']
            else:
                h=rr['hetero']; i=np.argmin(abs(h['wx']-q.nu1)); k=np.argmin(abs(h['wy']-q.nu2)); v=h['maps'][(q['sample'],q.reference)][1][i,k]; thr=h['thr']
            col.append(('+' if v>0 else '−')+(' (≥3σ)' if abs(v)>=thr else ' (<3σ)'))
        sens[kind]=col
    res['sensitivity']=sens
    pickle.dump(res,open('/home/claude/ftir/out/t2d_core.pkl','wb'))
    pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
    print(res['floors']); print(res['inversion'])
    pk=res['peaks']; print(pk.groupby(['analysis','region','sample','reference']).size())
    print(pk[['analysis','region','sample','reference','nu1','nu2','sign','Psi_over_3sigma','sign_consistency_16pairs','perm_p_exact']].sort_values('Psi_over_3sigma',ascending=False).head(40).round(3).to_string())
    s=sens.copy()
    for kind in ['no smoothing','SG 13 pt','area normalisation','ALS baseline','linear region baseline','SNV (not recommended)']:
        print(kind,'same sign:',np.mean([a[0]==b for a,b in zip(s[kind],s.sign)]).round(3),' still ≥3σ:',np.mean(['≥3σ' in a for a in s[kind]]).round(3))
