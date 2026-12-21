import sys; sys.path.insert(0,'/home/claude/ftir/code')
import numpy as np, pandas as pd, itertools
from scipy import stats
from scipy.signal import savgol_filter
import pingouin as pg
from prep import *
nu,X=load(); nu2,P=preprocess(nu,X)
grand=np.vstack([P[g] for g in GROUPS]).mean(0)
d2=savgol_filter(grand,25,3,deriv=2)
def pos(lo,hi):            # band position = 2nd-derivative minimum of grand mean
    m=(nu2>=lo)&(nu2<=hi); return nu2[m][np.argmin(d2[m])]
B={'νasCH3':2960,'νasCH2':2924,'νsCH3':2874,'νsCH2':2853,'νC=O ester':1739,'Amide I':1650,'Amide II':1536,
   'δCH2':1451,'νsCOO−':1397,'νC–O (carb.)':1037}   # nominal positions of Table 1 (νsCH3 2874 added for the CH2/CH3 index)
def height(y,p,isCH):
    yy=local_linear(nu2,y,2800,3000) if isCH else y
    m=abs(nu2-p)<=2; return yy[m].mean()
rows=[]
for g in GROUPS:
    for r,y in zip(REPS,P[g]):
        h={k:height(y,p,k.startswith('ν') and 'CH' in k) for k,p in B.items()}
        rows.append(dict(group=g,rep=r,**{f'I_{k}':v for k,v in h.items()}))
H=pd.DataFrame(rows)
I=lambda k:H[f'I_{k}']
IDX=pd.DataFrame({'group':H.group,'rep':H.rep,
 'Total lipids (I2853+I2924)':I('νsCH2')+I('νasCH2'),
 'Total proteins (I1650+I1536)':I('Amide I')+I('Amide II'),
 'Fatty-acid chain elongation ((I2853+I2924)/(I2874+I2960))':(I('νsCH2')+I('νasCH2'))/(I('νsCH3')+I('νasCH3')),
 'Lipid / protein ((I2853+I2924)/(I1650+I1536))':(I('νsCH2')+I('νasCH2'))/(I('Amide I')+I('Amide II')),
 'Ester C=O / amide I (I1739/I1650)':I('νC=O ester')/I('Amide I'),
 'Amide I / amide II (I1650/I1536)':I('Amide I')/I('Amide II'),
 'Carbohydrate / protein (I1037/(I1650+I1536))':I('νC–O (carb.)')/(I('Amide I')+I('Amide II')),
 'COO− / amide I (I1397/I1650)':I('νsCOO−')/I('Amide I')})
def cld(groups,sig):       # compact letter display (insert-absorb)
    letters=[set(groups)]
    for a,b in sig:
        new=[]
        for L in letters:
            if a in L and b in L: new+= [L-{a},L-{b}]
            else: new.append(L)
        letters=[L for L in new if not any(L<M for M in new if M is not L)]
        letters=list({frozenset(L) for L in letters})
    letters=sorted(letters,key=lambda L:min(groups.index(x) for x in L))
    out={g:''.join(chr(97+i) for i,L in enumerate(letters) if g in L) for g in groups}
    return out
res=[];post=[];letters={}
for col in IDX.columns[2:]:
    df=IDX[['group',col]].rename(columns={col:'y'})
    resid=df.y-df.groupby('group').y.transform('mean')
    sw=stats.shapiro(resid); lev=stats.levene(*[df.y[df.group==g] for g in GROUPS],center='median')
    sr=resid/np.sqrt(((resid**2).sum())/(len(df)-3)); outl=int((abs(sr)>3).sum())
    normal=sw.pvalue>0.05; homo=lev.pvalue>0.05
    if normal and homo:
        a=pg.anova(df,dv='y',between='group',detailed=True); F=a.F[0]; p=a['p_unc'][0]
        ss_b,ss_w,df_b,df_w=a.SS[0],a.SS[1],a.DF[0],a.DF[1]; ms_w=ss_w/df_w
        es=(ss_b-df_b*ms_w)/(ss_b+ss_w+ms_w); test='One-way ANOVA'; stat=f'F({df_b},{df_w}) = {F:.2f}'
        ph=pg.pairwise_tukey(df,dv='y',between='group'); ph['p']=ph['p_tukey']; phn='Tukey HSD'
    elif normal and not homo:
        a=pg.welch_anova(df,dv='y',between='group'); F=a.F[0]; p=a['p_unc'][0]; es=a.np2[0]
        test='Welch ANOVA'; stat=f'F({a.ddof1[0]:.0f},{a.ddof2[0]:.2f}) = {F:.2f}'
        ph=pg.pairwise_gameshowell(df,dv='y',between='group'); ph['p']=ph['pval']; phn='Games–Howell'
    else:
        k=stats.kruskal(*[df.y[df.group==g] for g in GROUPS]); p=k.pvalue; es=(k.statistic-3+1)/(len(df)-3)
        test='Kruskal–Wallis'; stat=f'H(2) = {k.statistic:.2f}'
        ph=pg.pairwise_tests(df,dv='y',between='group',parametric=False,padjust='holm'); ph=ph.rename(columns={'p_corr':'p'}); phn='Dunn/Mann–Whitney (Holm)'
    res.append(dict(index=col,**{f'{g} mean':df.y[df.group==g].mean() for g in GROUPS},**{f'{g} SD':df.y[df.group==g].std(ddof=1) for g in GROUPS},
        **{'Shapiro–Wilk W (residuals)':sw.statistic,'Shapiro p':sw.pvalue,'Brown–Forsythe/Levene p':lev.pvalue,'|stud. resid|>3':outl,
        'Test':test,'Statistic':stat,'p':p,'Effect size':es,'Effect size type':'ω²' if test=='One-way ANOVA' else ('η²p' if test=='Welch ANOVA' else 'ε²_H'),'Post hoc':phn}))
    for _,r in ph.iterrows():
        g1,g2=r['A'],r['B']; y1,y2=df.y[df.group==g1],df.y[df.group==g2]
        hg=pg.compute_effsize(y1,y2,eftype='hedges')
        post.append(dict(index=col,A=g1,B=g2,diff=y1.mean()-y2.mean(),p_adj=r['p'],hedges_g=hg))
R=pd.DataFrame(res); R['p (BH-FDR across indices)']=stats.false_discovery_control(R.p,method='bh')
PH=pd.DataFrame(post)
for col in IDX.columns[2:]:
    sub=PH[PH['index']==col]; omni=R.loc[R['index']==col,'p'].item()
    sig=[(a,b) for a,b,pp in zip(sub.A,sub.B,sub.p_adj) if pp<0.05] if omni<0.05 else []
    letters[col]=cld(GROUPS,sig)
LET=pd.DataFrame(letters).T
if __name__=='__main__':
    pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
    print({k:float(v) for k,v in B.items()})
    print(R[['index','Shapiro p','Brown–Forsythe/Levene p','|stud. resid|>3','Test','Statistic','p','p (BH-FDR across indices)','Effect size']].round(4))
    print(LET); print(PH.round(4))
