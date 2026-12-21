import sys; sys.path.insert(0,'/home/claude/ftir/code')
import numpy as np, pandas as pd, pickle
from figlib import *
core=pickle.load(open('/home/claude/ftir/out/t2d_core.pkl','rb'))
ex=pickle.load(open('/home/claude/ftir/out/extra.pkl','rb'))
COMPS=[('IONPs','Control'),('IONPs@OA','Control'),('IONPs@OA','IONPs')]
def title(s,r): return f'{s} (sample) vs {r} (reference)'

def homo_block(G,reg,row0=0,letters='ABCDEF',xstep=None):
    d=core['regions'][reg]; w=d['w']; thr=d['thr']
    vs=max(d['maps'][c][0].max() for c in COMPS); va=max(max(np.abs(d['maps'][c][1]).max() for c in COMPS),2*thr)
    for row,kind in enumerate(['sync','async']):
        for j,(s,r) in enumerate(COMPS):
            Phi,Psi=d['maps'][(s,r)]; M=Phi if kind=='sync' else Psi
            ax,at=G.cells[row0+row][j]
            draw_map(ax,at,w,w,M,kind,vs if kind=='sync' else va,thr,
                     top=[(d['D'][s].mean(0),COL[s],'-'),(d['D'][r].mean(0),COL[r],'--')],
                     symbol='Φ' if kind=='sync' else 'Ψ',ylabel=(j==0),xstep=xstep,ystep=xstep)
            G.letter(row0+row,j,letters[row*3+j])
            if row0+row==0: G.coltitle(j,f'{s} vs {r}')
    cbar(G.fig,G.cax(row0),vs,'sync',label='Φ'); cbar(G.fig,G.cax(row0+1),va,'async',thr,label='Ψ')

# ---------------- Figure 5: 1800–1350 cm-1 ----------------
G=MapGrid(2); homo_block(G,'FP',xstep=100); save(G.fig,'Figure_5_2T2D_1800-1350')
# ---------------- Figure S2: 1200–950 cm-1 ----------------
G=MapGrid(2); homo_block(G,'CARB',xstep=50); save(G.fig,'Figure_S2_2T2D_1200-950')
# ---------------- Figure 4: CH stretching + CH2/CH3 positions ----------------
G=MapGrid(2,bottom_extra=5.0); homo_block(G,'CH',xstep=50); fig=G.fig
CP=ex['CHPOS']; R=ex['R_ch']; PH=ex['PH_ch']
for j,(col,lab) in enumerate([('νasCH2 position (cm-1)',r'$\nu_{as}$CH$_2$ position (cm$^{-1}$)'),
                              ('νsCH2 position (cm-1)',r'$\nu_{s}$CH$_2$ position (cm$^{-1}$)'),
                              ('νasCH3 position (cm-1)',r'$\nu_{as}$CH$_3$ position (cm$^{-1}$)')]):
    ax0=G.cells[0][j][0].get_position()
    sh=(0.25 if j==0 else 0.55)/G.W; ax=fig.add_axes([ax0.x0+sh,1.25/G.H,ax0.width-sh,3.3/G.H]); vals={g:CP[CP.group==g][col].values for g in GROUPS}
    rr=R[R.variable==col].iloc[0]; ok=rr[R.columns[-1]]<0.05; sub=PH[PH.variable==col]
    barpanel(ax,vals,lab,posthoc=list(zip(sub.A,sub.B,sub.p_adjusted)),omnibus_ok=ok,ylim0=False)
    ax.yaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))
    b=ax.get_position(); fig.text(b.x0-(1.2 if j==0 else 1.15)/G.W,b.y1+0.1/G.H,f'({"GHI"[j]})',fontsize=10,fontweight='bold',ha='left',va='bottom')
save(fig,'Figure_4_2T2D_CH_stretching')

# ---------------- Figure 6: hetero-mode ----------------
h=core['hetero']; wx,wy,thr=h['wx'],h['wy'],h['thr']; va=max(np.abs(h['maps'][c][1]).max() for c in COMPS)
G=MapGrid(1,ratio=200/450*1.25,bottom_extra=5.2); fig=G.fig
for j,(s,r) in enumerate(COMPS):
    ax,at=G.cells[0][j]
    draw_map(ax,at,wx,wy,h['maps'][(s,r)][1],'async',va,thr,homo=False,
             top=[(h['Dx'][s].mean(0),COL[s],'-'),(h['Dx'][r].mean(0),COL[r],'--')],
             xlab=r'$\nu$ (cm$^{-1}$)',ylab=r'$\mu$ (cm$^{-1}$)',ylabel=(j==0),symbol=r'Ψ$_{het}$',xstep=100,ystep=50)
    G.letter(0,j,'ABC'[j]); G.coltitle(j,f'{s} vs {r}')
cbar(fig,G.cax(0),va,'async',thr,label=r'Ψ$_{het}$')
b0=G.cells[0][0][0].get_position(); b2=G.cells[0][2][0].get_position()
a1=fig.add_axes([b0.x0,1.15/G.H,(b2.x0-b0.x0)-1.4/G.W,3.2/G.H]); a2=fig.add_axes([b2.x0,1.15/G.H,b2.width,3.2/G.H])
k2918=np.argmin(abs(wy-2918)); i1654=np.argmin(abs(wx-1654))
for (s,r),ls in zip(COMPS,['-','--',':']):
    Psi=h['maps'][(s,r)][1]; c=COL[s] if r=='Control' else '0.1'
    a1.plot(wx,Psi[:,k2918]/thr,color=c,ls=ls,lw=0.9,label=f'{s} vs {r}')
    a2.plot(wy,Psi[i1654,:]/thr,color=c,ls=ls,lw=0.9)
for a,(lo,hi),xl in [(a1,(wx.min(),wx.max()),r'$\nu$ (cm$^{-1}$)'),(a2,(wy.min(),wy.max()),r'$\mu$ (cm$^{-1}$)')]:
    a.axhspan(-1,1,color='0.88',lw=0,zorder=0); a.axhline(0,color='0.4',lw=0.5)
    a.set_xlim(hi,lo); a.set_xlabel(xl); a.xaxis.set_minor_locator(AutoMinorLocator(2))
a1.set_ylabel(r'Ψ$_{het}$($\nu$, 2918 cm$^{-1}$) / 3σ'); a2.set_ylabel(r'Ψ$_{het}$(1654 cm$^{-1}$, $\mu$) / 3σ')
a1.set_ylim(-2.4,None); a2.set_ylim(-2.4,None); a1.legend(loc='lower center',ncol=3,fontsize=6.2,handlelength=1.8,columnspacing=0.8,handletextpad=0.4,borderaxespad=0.3)
for a,L in [(a1,'D'),(a2,'E')]:
    b=a.get_position(); fig.text(b.x0-(0.95 if L=='D' else 0.62)/G.W,b.y1+0.1/G.H,f'({L})',fontsize=10,fontweight='bold',ha='left',va='bottom')
save(fig,'Figure_6_hetero_2T2D')
print('maps done')
