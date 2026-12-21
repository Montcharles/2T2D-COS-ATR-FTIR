import numpy as np, pandas as pd, pingouin as pg
from scipy import stats
GROUPS=['Control','IONPs','IONPs@OA']
def test3(df,name):
    """df: columns group,y. Assumption-driven one-way test + post hoc + Hedges g."""
    resid=df.y-df.groupby('group').y.transform('mean')
    sw=stats.shapiro(resid); lev=stats.levene(*[df.y[df.group==g] for g in GROUPS],center='median')
    sr=resid/np.sqrt(((resid**2).sum())/(len(df)-3)); outl=int((abs(sr)>3).sum())
    normal=sw.pvalue>0.05; homo=lev.pvalue>0.05
    if normal and homo:
        a=pg.anova(df,dv='y',between='group',detailed=True); F=a.F[0]; p=a['p_unc'][0]
        ss_b,ss_w,df_b,df_w=a.SS[0],a.SS[1],a.DF[0],a.DF[1]; ms_w=ss_w/df_w
        es=(ss_b-df_b*ms_w)/(ss_b+ss_w+ms_w); test='One-way ANOVA'; stat=f'F({df_b},{df_w}) = {F:.2f}'; est='ω²'
        ph=pg.pairwise_tukey(df,dv='y',between='group'); ph['p']=ph['p_tukey']; phn='Tukey HSD'
    elif normal:
        a=pg.welch_anova(df,dv='y',between='group'); F=a.F[0]; p=a['p_unc'][0]; es=a.np2[0]; est='η²p'
        test='Welch ANOVA'; stat=f'F({a.ddof1[0]:.0f}, {a.ddof2[0]:.2f}) = {F:.2f}'
        ph=pg.pairwise_gameshowell(df,dv='y',between='group'); ph['p']=ph['pval']; phn='Games–Howell'
    else:
        k=stats.kruskal(*[df.y[df.group==g] for g in GROUPS]); p=k.pvalue; es=(k.statistic-3+1)/(len(df)-3); est='ε²H'
        test='Kruskal–Wallis'; stat=f'H(2) = {k.statistic:.2f}'
        ph=pg.pairwise_tests(df,dv='y',between='group',parametric=False,padjust='holm').rename(columns={'p_corr':'p'}); phn='Mann–Whitney (Holm)'
    row=dict(variable=name,**{f'{g} mean':df.y[df.group==g].mean() for g in GROUPS},**{f'{g} SD':df.y[df.group==g].std(ddof=1) for g in GROUPS},
             **{'Shapiro–Wilk W (residuals)':sw.statistic,'Shapiro–Wilk p':sw.pvalue,'Brown–Forsythe p':lev.pvalue,
                'n |studentized residual| > 3':outl,'test':test,'statistic':stat,'p':p,'effect size':es,'effect size type':est,'post hoc':phn})
    post=[]
    for _,r in ph.iterrows():
        y1,y2=df.y[df.group==r['A']],df.y[df.group==r['B']]
        post.append(dict(variable=name,A=r['A'],B=r['B'],mean_difference_A_minus_B=y1.mean()-y2.mean(),p_adjusted=r['p'],
                         hedges_g=pg.compute_effsize(y1,y2,eftype='hedges'),post_hoc=phn))
    return row,post
def battery(frame,cols,family):
    rows=[];posts=[]
    for c in cols:
        r,p=test3(frame[['group',c]].rename(columns={c:'y'}),c); rows.append(r); posts+=p
    R=pd.DataFrame(rows); R['q (BH-FDR, '+family+')']=stats.false_discovery_control(R.p,method='bh')
    return R,pd.DataFrame(posts)
