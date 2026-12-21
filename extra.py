"""CH2 band positions, 2T2D log-ratio spectra with bootstrap CI, amide I curve fitting, PERMANOVA/PERMDISP."""
import sys; sys.path.insert(0,'/home/claude/ftir/code')
import numpy as np, pandas as pd, itertools, pickle
from scipy import stats
from scipy.optimize import least_squares
from prep import load, preprocess, GROUPS, REPS
from statkit import battery
nu,X=load(); nu2,P=preprocess(nu,X)
core=pickle.load(open('/home/claude/ftir/out/t2d_core.pkl','rb'))
lab=np.repeat(GROUPS,4); rep=np.tile(REPS,3)
OUT={}

# ---------- 1. CH2 stretching positions (conformational order of alkyl chains) ----------
m=(nu2>=2800)&(nu2<=3000); w=nu2[m]
def cog(y,lo,hi,frac=0.8):
    k=(w>=lo)&(w<=hi); ww=w[k]; yy=y[k]; t=yy.max()*frac; s=yy>=t
    # contiguous block around maximum
    i=np.argmax(yy); a=i
    while a>0 and s[a-1]: a-=1
    b=i
    while b<len(s)-1 and s[b+1]: b+=1
    return np.sum(ww[a:b+1]*(yy[a:b+1]-t))/np.sum(yy[a:b+1]-t)
rows=[]
for g in GROUPS:
    for r,y in zip(REPS,P[g]):
        Y=y[m]; k=20; a=Y[:k].mean(); b=Y[-k:].mean(); Y=Y-(a+(b-a)*np.linspace(0,1,len(Y)))
        rows.append(dict(group=g,rep=r,**{'νasCH2 position (cm-1)':cog(Y,2905,2940),'νsCH2 position (cm-1)':cog(Y,2840,2865),
                                           'νasCH3 position (cm-1)':cog(Y,2950,2970)}))
CHPOS=pd.DataFrame(rows)
R_ch,PH_ch=battery(CHPOS,list(CHPOS.columns[2:]),'CH positions')
OUT['CHPOS']=CHPOS; OUT['R_ch']=R_ch; OUT['PH_ch']=PH_ch

# ---------- 2. 2T2D log-ratio spectra L(ν)=log2[s(ν)/r(ν)], bootstrap 95% CI ----------
rng=np.random.default_rng(7); NB=4000; LR={}
for reg,d in core['regions'].items():
    W=d['w']; D=d['D']
    for s,r in [('IONPs','Control'),('IONPs@OA','Control'),('IONPs@OA','IONPs')]:
        S,Rr=D[s],D[r]; mag=np.sqrt(0.5*(S.mean(0)**2+Rr.mean(0)**2)); valid=mag>=0.10*mag.max()
        obs=np.log2(np.clip(S.mean(0),1e-12,None)/np.clip(Rr.mean(0),1e-12,None))
        bs=np.empty((NB,len(W)))
        for b in range(NB):
            bs[b]=np.log2(np.clip(S[rng.integers(0,4,4)].mean(0),1e-12,None)/np.clip(Rr[rng.integers(0,4,4)].mean(0),1e-12,None))
        lo,hi=np.percentile(bs,[2.5,97.5],axis=0)
        obs[~valid]=np.nan; lo[~valid]=np.nan; hi[~valid]=np.nan
        LR[(reg,s,r)]=pd.DataFrame({'wavenumber_cm-1':W,'log2_ratio':obs,'CI95_low':lo,'CI95_high':hi})
OUT['LR']=LR

# ---------- 3. Amide I curve fitting ----------
CEN=[1746,1737,1725,1692,1679,1661,1652,1644,1633,1625,1606,1594,1560]
AMIDE={1692:'β-sheet',1679:'β-turn',1661:'β-turn',1652:'α-helix',1644:'unordered',1633:'β-sheet',1625:'β-sheet'}
CLS=['α-helix','β-sheet','β-turn','unordered']
fr=(nu2>=1570)&(nu2<=1770); wf=nu2[fr]
def model(p,x):
    n=len(CEN); A,C,Wd=p[:n],p[n:2*n],p[2*n:3*n]
    return (A[:,None]*np.exp(-4*np.log(2)*((x[None,:]-C[:,None])/Wd[:,None])**2)).sum(0)+p[-1]
def fit(y):
    n=len(CEN); c0=np.array(CEN,float)
    A0=np.interp(c0,wf,y)*0.5; W0=np.where(c0==1560,40,np.where(c0>1700,18,20))
    lb=np.r_[np.zeros(n),c0-np.where(c0==1560,12,3),np.where(c0==1560,20,np.where(c0>1700,8,10)),-0.05*y.max()]
    ub=np.r_[np.full(n,y.max()*2),c0+np.where(c0==1560,12,3),np.where(c0==1560,80,np.where(c0>1700,30,32)),0.05*y.max()]
    p0=np.clip(np.r_[A0,c0,W0,0],lb+1e-12,ub-1e-12)
    r=least_squares(lambda p:model(p,wf)-y,p0,bounds=(lb,ub),max_nfev=20000)
    yhat=model(r.x,wf); ss=((y-yhat)**2).sum(); st=((y-y.mean())**2).sum()
    return r.x,1-ss/st,np.sqrt(ss/len(y))
rows=[];FITS={}
for g in GROUPS:
    for r_,Y in zip(REPS,P[g]):
        y=Y[fr]; p,r2,rmse=fit(y); n=len(CEN)
        A,C,Wd=p[:n],p[n:2*n],p[2*n:3*n]; area=A*Wd*np.sqrt(np.pi/(4*np.log(2)))
        am=[i for i,c in enumerate(CEN) if c in AMIDE]; tot=area[am].sum()
        d=dict(group=g,rep=r_,R2=r2,RMSE=rmse)
        for i in am: d[f'{CEN[i]} cm-1 fitted centre']=C[i]; d[f'{CEN[i]} cm-1 FWHM']=Wd[i]; d[f'{CEN[i]} cm-1 area %']=100*area[i]/tot
        for c in CLS: d[f'{c} (%)']=sum(100*area[i]/tot for i in am if AMIDE[CEN[i]]==c)
        d['β-sheet/α-helix']=d['β-sheet (%)']/d['α-helix (%)']
        rows.append(d); FITS[(g,r_)]=p
AF=pd.DataFrame(rows)
# compositional data: test on centred log-ratio (CLR) coordinates of the four classes
comp=AF[[f'{c} (%)' for c in CLS]].values; clr=np.log(comp)-np.log(comp).mean(1,keepdims=True)
for j,c in enumerate(CLS): AF[f'CLR {c}']=clr[:,j]
AF['ln(β-sheet/α-helix)']=np.log(AF['β-sheet/α-helix'])
R_af,PH_af=battery(AF,[f'CLR {c}' for c in CLS]+['ln(β-sheet/α-helix)'],'amide I classes')
OUT.update(AF=AF,R_af=R_af,PH_af=PH_af,FITS=FITS,wf=wf,CEN=CEN,AMIDE=AMIDE,fitmask=fr)

# ---------- 4. PERMANOVA / PERMDISP (exact, Euclidean, all analysed regions) ----------
Z=np.hstack([np.vstack([core['regions'][reg]['D'][g] for g in GROUPS]) for reg in ['CH','FP','CARB']])
def pseudoF(Z,lab):
    gs=np.unique(lab); n=len(Z); a=len(gs)
    sst=((Z-Z.mean(0))**2).sum(); ssw=sum(((Z[lab==g]-Z[lab==g].mean(0))**2).sum() for g in gs)
    return ((sst-ssw)/(a-1))/(ssw/(n-a)), 1-ssw/sst
def disp(Z,lab):
    gs=np.unique(lab); d=np.zeros(len(Z))
    for g in gs: d[lab==g]=np.linalg.norm(Z[lab==g]-Z[lab==g].mean(0),axis=1)
    return d
def partitions(idx,k=4):
    idx=list(idx)
    if not idx: yield []; return
    first=idx[0]
    for rest in itertools.combinations(idx[1:],k-1):
        grp=(first,)+rest; remain=[i for i in idx if i not in grp]
        for p in partitions(remain,k): yield [grp]+p
def labels_from(parts,n):
    L=np.empty(n,object)
    for j,g in enumerate(parts):
        for i in g: L[i]=f'g{j}'
    return L
PARTS=list(partitions(range(12)))
F0,R20=pseudoF(Z,lab); Fn=np.array([pseudoF(Z,labels_from(p,12))[0] for p in PARTS])
d0=disp(Z,lab); Fd0=stats.f_oneway(*[d0[lab==g] for g in GROUPS]).statistic
Fdn=[]
for p in PARTS:
    L=labels_from(p,12); dd=disp(Z,L); Fdn.append(stats.f_oneway(*[dd[L==g] for g in np.unique(L)]).statistic)
Fdn=np.array(Fdn)
glob=[dict(test='PERMANOVA (exact, 5775 partitions)',groups='all three',pseudo_F=F0,R2=R20,p=np.mean(Fn>=F0-1e-12)),
      dict(test='PERMDISP (exact, 5775 partitions)',groups='all three',pseudo_F=Fd0,R2=np.nan,p=np.mean(Fdn>=Fd0-1e-12))]
pw=[]
for a,b in itertools.combinations(GROUPS,2):
    k=np.isin(lab,[a,b]); Zk=Z[k]; lk=lab[k]; f0,r2=pseudoF(Zk,lk)
    null=[pseudoF(Zk,np.where(np.isin(np.arange(8),c),'x','y'))[0] for c in itertools.combinations(range(8),4)]
    dk=disp(Zk,lk); fd=stats.f_oneway(dk[lk==a],dk[lk==b]).statistic
    nulld=[]
    for c in itertools.combinations(range(8),4):
        L=np.where(np.isin(np.arange(8),c),'x','y'); dd=disp(Zk,L); nulld.append(stats.f_oneway(dd[L=='x'],dd[L=='y']).statistic)
    pw.append(dict(test='pairwise PERMANOVA (exact, 35 partitions)',groups=f'{a} vs {b}',pseudo_F=f0,R2=r2,p=np.mean(np.array(null)>=f0-1e-12),
                   PERMDISP_F=fd,PERMDISP_p=np.mean(np.array(nulld)>=fd-1e-12)))
PW=pd.DataFrame(pw); PW['q (BH-FDR)']=stats.false_discovery_control(PW.p,method='bh')
OUT['PERM']=pd.concat([pd.DataFrame(glob),PW],ignore_index=True)
pickle.dump(OUT,open('/home/claude/ftir/out/extra.pkl','wb'))
pd.set_option('display.width',250); pd.set_option('display.max_columns',40)
print(R_ch[['variable','Control mean','IONPs mean','IONPs@OA mean','Shapiro–Wilk p','Brown–Forsythe p','test','p']].round(4).to_string())
print(PH_ch.round(4).to_string())
print(AF[['group','rep','R2','RMSE']+[f'{c} (%)' for c in CLS]].round(3).to_string())
print(R_af[['variable','Shapiro–Wilk p','Brown–Forsythe p','test','p',R_af.columns[-1]]].round(4).to_string()); print(PH_af.round(4).to_string())
print(OUT['PERM'].round(4).to_string())
