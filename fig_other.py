import sys; sys.path.insert(0,'/home/claude/ftir/code')
import numpy as np, pandas as pd, pickle, itertools
from scipy.signal import savgol_filter
from figlib import *
from prep import load, preprocess, REPS
from statkit import battery
import bands
core=pickle.load(open('/home/claude/ftir/out/t2d_core.pkl','rb'))
ex=pickle.load(open('/home/claude/ftir/out/extra.pkl','rb'))
nu,X=load(); nu2,P=preprocess(nu,X)
COMPS=[('IONPs','Control'),('IONPs@OA','Control'),('IONPs@OA','IONPs')]
def L(ax,t,x=-0.02): ax.set_title(f'({t})',loc='left',fontweight='bold',fontsize=10,pad=3,x=x)

# ================= Figure 2: spectra + second derivative =================
REG=[('i',3000,2800,'#F6C9C9'),('ii',1800,1600,'#CFE2F3'),('iii',1600,1350,'#D9EAD3'),('iv',1200,950,'#FCE5CD')]
fig=plt.figure(figsize=(W16,17.5*CM),layout='constrained')
gs=fig.add_gridspec(3,2,height_ratios=[1.25,1,1])
ax=fig.add_subplot(gs[0,:]); step=0.55*max(P[g].mean(0).max() for g in GROUPS)
for i,g in enumerate(GROUPS[::-1]):
    m=P[g].mean(0); sd=P[g].std(0,ddof=1); o=i*step
    ax.fill_between(nu2,m-sd+o,m+sd+o,color=COL[g],alpha=.30,lw=0); ax.plot(nu2,m+o,color=COL[g],lw=0.9,label=g)
    ax.text(2400,o+m[(nu2>2300)&(nu2<2500)].max()+0.06*step,g,fontsize=7.5,color=COL[g],fontweight='bold',ha='center',va='bottom')
ytop=ax.get_ylim()[1]*1.02; ax.set_ylim(top=ytop)
for lab,a,b,c in REG:
    ax.axvspan(b,a,color=c,alpha=.7,lw=0,zorder=0); ax.text((a+b)/2,ytop*0.985,f'({lab})',ha='center',va='top',fontsize=7.5)
ax.set_xlim(3800,900); ax.set_yticks([]); ax.tick_params(left=False,right=False); ax.set_xlabel(WN); ax.set_ylabel('Normalized absorbance (a.u.)')
ax.xaxis.set_major_locator(plt.MultipleLocator(400)); ax.xaxis.set_minor_locator(AutoMinorLocator(4)); L(ax,'A')
D2={g:savgol_filter(P[g],41,3,deriv=2,axis=1) for g in GROUPS}
BANDS=[2960,2924,2874,2853,1739,1725,1652,1633,1594,1546,1515,1454,1414,1370,1158,1103,1072,1050,1032,1008]
for k,((lab,a,b,c),pos) in enumerate(zip(REG,[(1,0),(1,1),(2,0),(2,1)])):
    ax=fig.add_subplot(gs[pos]); m=(nu2<=a)&(nu2>=b); lo,hi=np.inf,-np.inf
    for g in GROUPS:
        mu=D2[g][:,m].mean(0); sd=D2[g][:,m].std(0,ddof=1)
        ax.fill_between(nu2[m],mu-sd,mu+sd,color=COL[g],alpha=.25,lw=0); ax.plot(nu2[m],mu,color=COL[g],lw=0.9,label=g)
        lo=min(lo,(mu-sd).min()); hi=max(hi,(mu+sd).max())
    rng=hi-lo; ax.set_ylim(lo-0.05*rng,hi+0.32*rng)
    for p in BANDS:
        if b+9<p<a-9:
            ax.axvline(p,color='0.6',lw=0.45,ls=(0,(2,2)),zorder=0)
            ax.text(p,hi+0.30*rng,str(p),rotation=90,ha='center',va='top',fontsize=6.3,color='0.15')
    ax.set_xlim(a,b); ax.axhline(0,color='0.3',lw=0.4); ax.set_xlabel(WN); ax.set_ylabel('Second derivative (a.u.)')
    ax.xaxis.set_minor_locator(AutoMinorLocator(2)); sci(ax,'y',(-1,1)); ax.yaxis.get_offset_text().set_fontsize(6.5)
    L(ax,'BCDE'[k])
    ax.set_title(f'({lab}) {a}–{b} cm$^{{-1}}$',fontsize=7.5,pad=3)
save(fig,'Figure_2_FTIR_spectra_second_derivative')

# ================= Figure 3: band-ratio indices =================
IDX=bands.IDX; cols=list(IDX.columns[2:])
R3,PH3=battery(IDX,cols,'indices'); qcol=R3.columns[-1]
TIT=['Total lipids\n(I$_{2853}$+I$_{2924}$)','Total proteins\n(I$_{1650}$+I$_{1536}$)',
     'Fatty acid chain elongation\n(I$_{2853}$+I$_{2924}$)/(I$_{2874}$+I$_{2960}$)','Lipid/protein\n(I$_{2853}$+I$_{2924}$)/(I$_{1650}$+I$_{1536}$)',
     'Ester C=O/amide I\n(I$_{1739}$/I$_{1650}$)','Amide I/amide II\n(I$_{1650}$/I$_{1536}$)',
     'Carbohydrate/protein\nI$_{1037}$/(I$_{1650}$+I$_{1536}$)','COO$^{-}$/amide I\n(I$_{1397}$/I$_{1650}$)']
fig,axs=plt.subplots(2,4,figsize=(W16,12.4*CM),layout='constrained')
for k,(ax,col,t) in enumerate(zip(axs.flat,cols,TIT)):
    vals={g:IDX[IDX.group==g][col].values for g in GROUPS}; rr=R3[R3.variable==col].iloc[0]; sub=PH3[PH3.variable==col]
    barpanel(ax,vals,'Absorbance (a.u.)' if k<2 else 'Ratio (a.u.)',title=None,posthoc=list(zip(sub.A,sub.B,sub.p_adjusted)),omnibus_ok=rr[qcol]<0.05)
    ax.set_title(t,fontsize=7,pad=3); ax.set_title(f'({"ABCDEFGH"[k]})',loc='left',fontweight='bold',fontsize=10,pad=3,x=-0.30)
save(fig,'Figure_3_band_ratio_indices')
pickle.dump(dict(R3=R3,PH3=PH3),open('/home/claude/ftir/out/indices_stats.pkl','wb'))

# ================= Figure 7: amide I curve fitting =================
CEN=ex['CEN']; AM=ex['AMIDE']; wf=ex['wf']; fr=ex['fitmask']; AF=ex['AF']
CLS=['α-helix','β-sheet','β-turn','unordered']
CC={'α-helix':'#C0392B','β-sheet':'#2471A3','β-turn':'#229954','unordered':'#8E44AD','other':'#9E9E9E'}
def gauss(A,C,Wd,x): return A*np.exp(-4*np.log(2)*((x-C)/Wd)**2)
def comps(p):
    n=len(CEN); return p[:n],p[n:2*n],p[2*n:3*n],p[-1]
sys.argv=['x']
from scipy.optimize import least_squares
def fitmean(y):
    n=len(CEN); c0=np.array(CEN,float)
    lb=np.r_[np.zeros(n),c0-np.where(c0==1560,12,3),np.where(c0==1560,20,np.where(c0>1700,8,10)),-0.05*y.max()]
    ub=np.r_[np.full(n,y.max()*2),c0+np.where(c0==1560,12,3),np.where(c0==1560,80,np.where(c0>1700,30,32)),0.05*y.max()]
    p0=np.clip(np.r_[np.interp(c0,wf,y)*0.5,c0,np.where(c0==1560,40,np.where(c0>1700,18,20)),0],lb+1e-12,ub-1e-12)
    f=lambda p:sum(gauss(*q,wf) for q in zip(*comps(p)[:3]))+p[-1]
    r=least_squares(lambda p:f(p)-y,p0,bounds=(lb,ub),max_nfev=20000); return r.x,f
fig=plt.figure(figsize=(W16,13.2*CM),layout='constrained')
gs=fig.add_gridspec(2,1,height_ratios=[1.15,1])
top=gs[0].subgridspec(2,3,height_ratios=[4,1.1],hspace=0.0)
for j,g in enumerate(GROUPS):
    y=P[g][:,fr].mean(0); p,f=fitmean(y); A,C,Wd,b=comps(p)
    ax=fig.add_subplot(top[0,j]); ar=fig.add_subplot(top[1,j],sharex=ax)
    ax.plot(wf,y,'o',ms=1.2,color='0.25',mew=0,label='mean spectrum')
    for a,c,wd in zip(A,C,Wd):
        k=min(CEN,key=lambda q:abs(q-c)); cl=AM.get(k,'other')
        ax.fill_between(wf,b,gauss(a,c,wd,wf)+b,color=CC[cl],alpha=0.35 if cl!='other' else 0.18,lw=0)
        ax.plot(wf,gauss(a,c,wd,wf)+b,color=CC[cl],lw=0.6)
    ax.plot(wf,f(p),color='k',lw=0.9,label='fit')
    ar.plot(wf,(y-f(p))*1e3,color='0.3',lw=0.6); ar.axhline(0,color='0.5',lw=0.4)
    ax.set_xlim(1770,1570); ax.tick_params(labelbottom=False); ax.set_yticks([]); ax.tick_params(left=False,right=False)
    ar.set_xlabel(WN); ar.yaxis.set_major_locator(MaxNLocator(2)); ar.xaxis.set_minor_locator(AutoMinorLocator(2))
    if j==0: ax.set_ylabel('Absorbance (a.u.)'); ar.set_ylabel('Res. ×10$^{3}$',fontsize=6.5)
    ax.set_title(g,fontsize=7.5,pad=2); ax.set_title(f'({"ABC"[j]})',loc='left',fontweight='bold',fontsize=10,pad=2,x=-0.05)
    if j==2:
        from matplotlib.patches import Patch
        fig.legend(handles=[Patch(color=CC[c],alpha=.5,label=c) for c in CLS]+[Patch(color=CC['other'],alpha=.3,label='ester C=O, COO$^-$, amide II (not amide I)')],
                  fontsize=6.5,loc='outside upper center',ncol=5,handlelength=1.2,columnspacing=1.2)
bot=gs[1].subgridspec(1,4)
R_af=ex['R_af']; PH_af=ex['PH_af']; qc=R_af.columns[-1]
for k,c in enumerate(CLS):
    ax=fig.add_subplot(bot[k]); vals={g:AF[AF.group==g][f'{c} (%)'].values for g in GROUPS}
    rr=R_af[R_af.variable==f'CLR {c}'].iloc[0]; sub=PH_af[PH_af.variable==f'CLR {c}']
    barpanel(ax,vals,f'{c} (%)' ,posthoc=list(zip(sub.A,sub.B,sub.p_adjusted)),omnibus_ok=rr[qc]<0.05,ylim0=False)
    ax.yaxis.set_major_formatter(plt.FormatStrFormatter('%.0f'))
    ax.set_title(f'({"DEFG"[k]})',loc='left',fontweight='bold',fontsize=10,pad=3,x=-0.34)
save(fig,'Figure_7_amide_I_secondary_structure')

# ================= Figure S3: 2T2D log-ratio spectra =================
LR=ex['LR']; fig,axs=plt.subplots(3,3,figsize=(W16,15.5*CM),layout='constrained',gridspec_kw=dict(width_ratios=[200,450,250]))
for i,(s,r) in enumerate(COMPS):
    for j,reg in enumerate(['CH','FP','CARB']):
        ax=axs[i,j]; d=LR[(reg,s,r)]; w=d['wavenumber_cm-1']
        ax.fill_between(w,d.CI95_low,d.CI95_high,color=COL[s] if r=='Control' else '0.45',alpha=.35,lw=0)
        ax.plot(w,d.log2_ratio,color=COL[s] if r=='Control' else '0.1',lw=0.9)
        ax.axhline(np.nanmedian(d.log2_ratio),color='0.4',lw=0.5,ls=(0,(3,2)))
        ax.set_xlim(w.max(),w.min()); ax.xaxis.set_minor_locator(AutoMinorLocator(2)); ax.yaxis.set_major_locator(MaxNLocator(4))
        if j==0: ax.set_ylabel(f'log$_2$[s($\\nu$)/r($\\nu$)]\n{s} vs {r}',fontsize=7)
        if i==2: ax.set_xlabel(WN)
        ax.set_title(f'({"ABCDEFGHI"[i*3+j]})',loc='left',fontweight='bold',fontsize=10,pad=2,x=-0.12 if j else -0.3)
save(fig,'Figure_S3_2T2D_log_ratio_spectra')

# ================= Figure S4: disrelation (asynchronous slice) spectra =================
fig,axs=plt.subplots(1,3,figsize=(W16,6.2*CM),layout='constrained',gridspec_kw=dict(width_ratios=[450,450,200]))
for k,(reg,vp,lab) in enumerate([('FP',1654,'amide I, 1654'),('FP',1594,r'$\nu_{as}$COO$^-$, 1594'),('CH',2918,r'$\nu_{as}$CH$_2$, 2918')]):
    d=core['regions'][reg]; w=d['w']; thr=d['thr']; kk=np.argmin(abs(w-vp)); ax=axs[k]
    for (s,r),ls in zip(COMPS,['-','--',':']):
        ax.plot(w,d['maps'][(s,r)][1][:,kk]/thr,color=COL[s] if r=='Control' else '0.1',ls=ls,lw=0.9,label=f'{s} vs {r}')
    ax.axhspan(-1,1,color='0.88',lw=0,zorder=0); ax.axhline(0,color='0.4',lw=0.5)
    ax.set_xlim(w.max(),w.min()); ax.set_xlabel(r'$\nu_1$ (cm$^{-1}$)'); ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_ylabel(f'Ψ($\\nu_1$, {lab} cm$^{{-1}}$) / 3σ',fontsize=7)
    ax.set_title(f'({"ABC"[k]})',loc='left',fontweight='bold',fontsize=10,pad=2,x=-0.22)
fig.legend(*axs[0].get_legend_handles_labels(),fontsize=6.5,loc='outside upper center',ncol=3,handlelength=2.4)
save(fig,'Figure_S4_disrelation_slice_spectra')

# ================= Figure S5: validation =================
d=core['regions']['FP']; w=d['w']; thr=d['thr']; S,R=d['D']['IONPs@OA'],d['D']['IONPs']
from t2d_core import t2d
_,Psr=t2d(S.mean(0),R.mean(0)); _,Prs=t2d(R.mean(0),S.mean(0)); _,Pn=t2d(S[0],S[1])
va=np.abs(Psr).max()
cons=np.zeros_like(Psr);
for a in range(4):
    for b in range(4):
        _,Pab=t2d(S[a],R[b]); cons+=(np.sign(Pab)==np.sign(Psr))
cons=cons/16; cons[np.abs(Psr)<thr]=np.nan
G=MapGrid(2,ncols=2,right=1.6); fig=G.fig
for (i,j),M,t,top,Lt in [((0,0),Psr,'IONPs@OA (s) vs IONPs (r)',[(S.mean(0),COL['IONPs@OA'],'-'),(R.mean(0),COL['IONPs'],'--')],'A'),
                       ((0,1),Prs,'IONPs (s) vs IONPs@OA (r), reference inverted',[(R.mean(0),COL['IONPs'],'-'),(S.mean(0),COL['IONPs@OA'],'--')],'B'),
                       ((1,0),Pn,'IONPs@OA R1 vs R2 (within-group noise)',[(S[0],COL['IONPs@OA'],'-'),(S[1],COL['IONPs@OA'],'--')],'C')]:
    ax,at=G.cells[i][j]; draw_map(ax,at,w,w,M,'async',va,thr,top=top,ylabel=(j==0),xstep=100,ystep=100)
    b=at.get_position(); fig.text((b.x0+b.x1)/2,b.y1+0.04/G.H,t,fontsize=7,ha='center',va='bottom'); G.letter(i,j,Lt)
cbar(fig,G.cax(0),va,'async',thr,label='Ψ')
ax,at=G.cells[1][1]
X_,Y_=np.meshgrid(w,w); GR=mcolors.LinearSegmentedColormap.from_list('g',['#F2F2F2','#A9D18E','#38761D'])
ax.contourf(X_,Y_,cons.T,levels=np.linspace(0.5,1.0001,11),cmap=GR,extend='min')
draw_map(ax,at,w,w,np.zeros_like(Psr),'async',va,thr,top=[(S.mean(0),COL['IONPs@OA'],'-'),(R.mean(0),COL['IONPs'],'--')],ylabel=False,symbol='',xstep=100,ystep=100)
for t_ in ax.texts:
    if 'below' in t_.get_text(): t_.set_visible(False)
b=at.get_position(); fig.text((b.x0+b.x1)/2,b.y1+0.04/G.H,'Sign consistency over 16 replicate pairs',fontsize=7,ha='center',va='bottom'); G.letter(1,1,'D')
cb=fig.colorbar(plt.cm.ScalarMappable(mcolors.Normalize(0.5,1),GR),cax=G.cax(1)); cb.ax.tick_params(labelsize=6,length=2); cb.set_label('Fraction of pairs with the same sign',fontsize=7)
save(fig,'Figure_S5_2T2D_validation')

print('other figs done')
