import numpy as np, pandas as pd
from scipy.spatial import ConvexHull
from scipy.signal import savgol_filter
SG=dict(window_length=21,polyorder=3)   # 10 cm-1 window at 0.5 cm-1 spacing
GROUPS=['Control','IONPs','IONPs@OA']; FILES={'Control':'control.csv','IONPs':'ionps.csv','IONPs@OA':'ionps_oa.csv'}
REPS=['R1','R2','R3','R4']
def load():
    D={g:pd.read_csv('/home/claude/ftir/'+FILES[g]) for g in GROUPS}
    nu=D['Control'].iloc[:,0].values[::-1]          # ascending
    X={g:D[g][REPS].values.T[:,::-1] for g in GROUPS}  # (4, n) ascending
    return nu,X
def rubberband(nu,y):
    pts=np.c_[nu,y]; h=ConvexHull(pts); v=np.roll(h.vertices,-h.vertices.argmin())
    v=v[:v.argmax()+1]                               # lower hull (ascending x)
    return np.interp(nu,nu[v],y[v])
CUT=(900,3800)
REG_NORM=[(950,1800),(2800,3000)]                   # biochemical regions for normalisation
def preprocess(nu,X):
    m=(nu>=CUT[0])&(nu<=CUT[1]); nu2=nu[m]; out={}
    mask=np.zeros(m.sum(),bool)
    for a,b in REG_NORM: mask|=(nu2>=a)&(nu2<=b)
    for g,Y in X.items():
        Z=[]
        for y in Y[:,m]:
            y=savgol_filter(y,**SG)
            z=y-rubberband(nu2,y)
            z=z/np.linalg.norm(z[mask])               # vector normalisation over biochemical regions
            Z.append(z)
        out[g]=np.array(Z)
    return nu2,out
def local_linear(nu,y,a,b):
    """linear baseline between a and b (used for CH stretching region on the OH shoulder)"""
    ia,ib=np.argmin(abs(nu-a)),np.argmin(abs(nu-b))
    return y-np.interp(nu,[nu[ia],nu[ib]],[y[ia],y[ib]])
