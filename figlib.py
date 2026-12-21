import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.colors as mcolors
from matplotlib.ticker import ScalarFormatter, MaxNLocator, AutoMinorLocator
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
CM=1/2.54; W16=16.0*CM          # full text width of an A4 page with 2.5 cm margins
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7.5,'axes.linewidth':0.8,'axes.labelsize':8.5,
 'xtick.labelsize':7,'ytick.labelsize':7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
 'xtick.major.size':3,'ytick.major.size':3,'xtick.minor.size':1.6,'ytick.minor.size':1.6,'xtick.major.width':0.8,'ytick.major.width':0.8,
 'legend.frameon':False,'legend.fontsize':7,'mathtext.default':'regular','axes.titlesize':8,'figure.dpi':100,
 'figure.constrained_layout.h_pad':0.02,'figure.constrained_layout.w_pad':0.02,'figure.constrained_layout.hspace':0.02,
 'figure.constrained_layout.wspace':0.02,'lines.linewidth':1.0,'axes.unicode_minus':True})
COL={'Control':'#5E9A2E','IONPs':'#9C5A1E','IONPs@OA':'#EE9B1E'}
GROUPS=['Control','IONPs','IONPs@OA']
OUTDIR='/home/claude/ftir/final/figures'
# literature convention for 2D correlation maps (2DShige / corr2D): red = positive, blue = negative, symmetric about zero
NODA=mcolors.LinearSegmentedColormap.from_list('noda2d',['#00006A','#0000E0','#1E90FF','#9FD8FF','#FFFFFF',
                                                          '#FFF07A','#FFB000','#FF3000','#B00000','#5A0000'])
SYNC=mcolors.LinearSegmentedColormap.from_list('sync2d',['#FFFFFF','#FFF07A','#FFB000','#FF3000','#B00000','#5A0000'])
WN=r'Wavenumber (cm$^{-1}$)'
def letter(ax,L,x=0.0,y=1.0,ha='left',va='bottom',fs=10,transform=None):
    ax.text(x,y,f'({L})',transform=transform or ax.transAxes,fontsize=fs,fontweight='bold',ha=ha,va=va)
def sci(ax,axis='y',lim=(-2,3)):
    f=ScalarFormatter(useMathText=True); f.set_powerlimits(lim)
    (ax.yaxis if axis=='y' else ax.xaxis).set_major_formatter(f)
def save(fig,name):
    import os; os.makedirs(OUTDIR,exist_ok=True)
    eng=fig.get_layout_engine()
    if eng is not None and hasattr(eng,'set'): eng.set(rect=(0.035,0.0,0.965,1.0))
    fig.savefig(f'{OUTDIR}/{name}.tif',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(f'{OUTDIR}/{name}.jpg',dpi=600,pil_kwargs={'quality':95})
    fig.savefig(f'{OUTDIR}/{name}.png',dpi=150)   # preview only
    plt.close(fig)
def gbar(ax,x,h,sd,color,w=.62):
    c=np.array(mcolors.to_rgb(color)); grad=np.linspace(0,1,256)[:,None]
    img=np.dstack([c[k]+(1-c[k])*0.78*grad for k in range(3)])          # dark at the base, light at the top
    im=ax.imshow(img,extent=[x-w/2,x+w/2,0,h],aspect='auto',origin='lower',zorder=2,interpolation='bicubic')
    rect=plt.Rectangle((x-w/2,0),w,h,fc='none',ec='0.1',lw=.7,zorder=3); ax.add_patch(rect); im.set_clip_path(rect)
    ax.errorbar(x,h,yerr=sd,color='0.05',capsize=3,lw=.8,capthick=.8,zorder=4)
def stars(p): return '***' if p<0.001 else ('**' if p<0.01 else ('*' if p<0.05 else None))
def brackets(ax,tops,pairs,span):
    """pairs: (A,B,p_adj); returns highest y used"""
    pairs=sorted([q for q in pairs if stars(q[2])],key=lambda q:(abs(GROUPS.index(q[0])-GROUPS.index(q[1])),GROUPS.index(q[0])))
    used=[]; ytop=max(tops)
    for a,b,p in pairs:
        i,j=sorted([GROUPS.index(a),GROUPS.index(b)])
        y=max(tops[i:j+1])+0.06*span
        for (ui,uj,uy) in used:
            if not (j<ui or i>uj) or True:
                if not (j<=ui or i>=uj): y=max(y,uy+0.10*span)
        h=0.025*span
        ax.plot([i+.05,i+.05,j-.05,j-.05],[y,y+h,y+h,y],color='0.05',lw=.7,zorder=5)
        ax.text((i+j)/2,y+h*0.4,stars(p),ha='center',va='bottom',fontsize=8.5,zorder=5)
        used.append((i,j,y+h)); ytop=max(ytop,y+h+0.07*span)
    return ytop
def barpanel(ax,vals,ylabel,title=None,posthoc=None,omnibus_ok=False,ylim0=True):
    """vals: dict group -> array of replicate values"""
    mu=np.array([np.mean(vals[g]) for g in GROUPS]); sd=np.array([np.std(vals[g],ddof=1) for g in GROUPS])
    if not ylim0:
        base=(mu-sd).min()-0.6*(mu+sd-(mu-sd).min()).max()
    for i,g in enumerate(GROUPS):
        if ylim0: gbar(ax,i,mu[i],sd[i],COL[g])
        else:
            c=np.array(mcolors.to_rgb(COL[g])); grad=np.linspace(0,1,256)[:,None]
            img=np.dstack([c[k]+(1-c[k])*0.78*grad for k in range(3)])
            im=ax.imshow(img,extent=[i-.31,i+.31,base,mu[i]],aspect='auto',origin='lower',zorder=2,interpolation='bicubic')
            rect=plt.Rectangle((i-.31,base),.62,mu[i]-base,fc='none',ec='0.1',lw=.7,zorder=3); ax.add_patch(rect); im.set_clip_path(rect)
            ax.errorbar(i,mu[i],yerr=sd[i],color='0.05',capsize=3,lw=.8,capthick=.8,zorder=4)
    lo=0 if ylim0 else base
    span=(mu+sd).max()-lo; top=(mu+sd).max()
    if omnibus_ok and posthoc is not None:
        top=brackets(ax,list(mu+sd),posthoc,span)
    ax.set_ylim(lo,max(top,(mu+sd).max()+0.12*span)+0.02*span); ax.set_xlim(-.6,2.6)
    ax.set_xticks(range(3)); ax.set_xticklabels(GROUPS,rotation=35,ha='right',rotation_mode='anchor')
    ax.tick_params(axis='x',which='both',top=False,bottom=False,pad=2); ax.xaxis.set_minor_locator(plt.NullLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator(2)); ax.tick_params(axis='y',which='minor',left=True,right=True)
    ax.set_ylabel(ylabel,fontsize=7.5,labelpad=2)
    if title: ax.set_title(title,fontsize=7.5,pad=3)
    ax.yaxis.set_major_locator(MaxNLocator(5)); sci(ax,'y',(-2,3))
    return mu,sd

def ticks_for(lo,hi):
    span=hi-lo
    st=50 if span<=260 else (100 if span<=520 else 200)
    t=np.arange(np.ceil(lo/st)*st,hi+1e-9,st); return t[(t>lo+0.04*span)&(t<hi-0.04*span)]
def draw_map(ax,at,wx,wy,M,kind,vmax,thr=None,top=None,homo=True,symbol='Ψ',nlev=12,
             xlab=r'$\nu_1$ (cm$^{-1}$)',ylab=r'$\nu_2$ (cm$^{-1}$)',ylabel=True,xstep=None,ystep=None):
    X,Y=np.meshgrid(wx,wy); Z=M.T
    if kind=='sync':
        lev=np.linspace(0,vmax,nlev+1); lev[0]=min(0,Z.min())-1e-30
        ax.contourf(X,Y,Z,levels=lev,cmap=SYNC,vmin=0,vmax=vmax,extend='max')
        ax.contour(X,Y,Z,levels=lev[1:],colors='k',linewidths=0.2,alpha=0.6)
    else:
        if np.abs(Z).max()>thr:
            pos=np.linspace(thr,vmax,nlev); norm=mcolors.TwoSlopeNorm(0,-vmax,vmax)
            ax.contourf(X,Y,Z,levels=pos,cmap=NODA,norm=norm,extend='max')
            ax.contourf(X,Y,Z,levels=-pos[::-1],cmap=NODA,norm=norm,extend='min')
            ax.contour(X,Y,Z,levels=pos,colors='k',linewidths=0.2,alpha=0.6)
            ax.contour(X,Y,Z,levels=-pos[::-1],colors='k',linewidths=0.2,alpha=0.6,linestyles='--')
        else:
            ax.text(0.5,0.5,'all |Ψ| below 3σ',transform=ax.transAxes,ha='center',va='center',fontsize=7,color='0.35')
    if homo: ax.plot([wx.max(),wx.min()],[wx.max(),wx.min()],ls=(0,(3,2)),lw=0.5,color='0.3')
    ax.set_xlim(wx.max(),wx.min()); ax.set_ylim(wy.max(),wy.min())
    def tk(lo,hi,st):
        t=np.arange(np.ceil(lo/st)*st,hi+1e-9,st); sp=hi-lo; return t[(t>lo+0.03*sp)&(t<hi-0.03*sp)]
    xs=xstep or (50 if np.ptp(wx)<=260 else (100 if np.ptp(wx)<=520 else 200)); ys=ystep or (50 if np.ptp(wy)<=260 else (100 if np.ptp(wy)<=520 else 200))
    ax.set_xticks(tk(wx.min(),wx.max(),xs)); ax.set_yticks(tk(wy.min(),wy.max(),ys))
    ax.xaxis.set_minor_locator(AutoMinorLocator(2)); ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which='both',top=True,right=True,labelsize=6.5,pad=1.5)
    ax.set_xlabel(xlab,fontsize=7.5,labelpad=1)
    if ylabel: ax.set_ylabel(ylab,fontsize=7.5,labelpad=1)
    ax.text(0.035,0.035,symbol,transform=ax.transAxes,fontsize=8,fontstyle='italic',ha='left',va='bottom',
            bbox=dict(boxstyle='round,pad=0.12',fc='white',ec='none',alpha=0.85))
    if at is not None:
        for sp in ['left','right','top']: at.spines[sp].set_visible(False)
        at.spines['bottom'].set_visible(False)
        at.tick_params(left=False,right=False,top=False,bottom=False,labelleft=False,labelbottom=False)
        mx=0
        for y,c,ls in (top or []): at.plot(wx,y,color=c,lw=0.85,ls=ls); mx=max(mx,np.nanmax(y))
        at.set_xlim(wx.max(),wx.min()); at.set_ylim(min(0,min(np.nanmin(t[0]) for t in top)),mx*1.08)
class MapGrid:
    """manual layout in cm so every map has the same size and the figure is exactly 16 cm wide"""
    def __init__(self,nrows,ncols=3,ratio=1.0,mt=0.55,x0=1.0,pitch_extra=0.72,right=1.45,title=0.42,xlab=0.80,
                 bottom_extra=0.0,top_extra=0.0,width=16.0):
        s=(width-x0-(ncols-1)*pitch_extra-right)/ncols; h=s*ratio
        self.s,self.h=s,h; rowh=mt+h+xlab
        self.H=top_extra+title+nrows*rowh+bottom_extra+0.05; self.W=width
        self.fig=plt.figure(figsize=(width*CM,self.H*CM))
        self.cells=[]
        for i in range(nrows):
            row=[]
            for j in range(ncols):
                left=x0+j*(s+pitch_extra); top_y=self.H-(top_extra+title+i*rowh)
                ax=self.fig.add_axes([left/width,(top_y-mt-h)/self.H,s/width,h/self.H])
                at=self.fig.add_axes([left/width,(top_y-mt)/self.H,s/width,mt*0.92/self.H])
                row.append((ax,at))
            self.cells.append(row)
        self.x0,self.pitch_extra,self.mt,self.title,self.rowh,self.top_extra=x0,pitch_extra,mt,title,rowh,top_extra
        self.ncols=ncols
    def cax(self,i):
        ax=self.cells[i][-1][0]; b=ax.get_position()
        return self.fig.add_axes([b.x1+0.22/self.W,b.y0+0.06*b.height,0.20/self.W,0.88*b.height])
    def letter(self,i,j,L):
        ax,at=self.cells[i][j]; b=at.get_position()
        self.fig.text(b.x0-0.95/self.W if j==0 else b.x0-0.62/self.W,b.y1+0.02/self.H,f'({L})',fontsize=10,fontweight='bold',ha='left',va='bottom')
    def coltitle(self,j,t):
        ax,at=self.cells[0][j]; b=at.get_position()
        self.fig.text((b.x0+b.x1)/2,b.y1+0.05/self.H,t,fontsize=7.5,ha='center',va='bottom')
def cbar(fig,cax,vmax,kind,thr=None,label=''):
    if kind=='sync':
        sm=plt.cm.ScalarMappable(mcolors.Normalize(0,vmax),SYNC)
    else:
        sm=plt.cm.ScalarMappable(mcolors.TwoSlopeNorm(0,-vmax,vmax),NODA)
    cb=fig.colorbar(sm,cax=cax)
    e=int(np.floor(np.log10(vmax)))
    from matplotlib.ticker import FuncFormatter
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v/10**e:.1f}'.replace('-','\u2212')))
    cb.ax.tick_params(labelsize=6,length=2)
    if thr is not None:
        for t in (-thr,thr): cb.ax.axhline(t,color='k',lw=0.6)
    label=f'{label} (×10$^{{{e}}}$ a.u.)'
    cb.set_label(label,fontsize=7,labelpad=2)
    return cb
