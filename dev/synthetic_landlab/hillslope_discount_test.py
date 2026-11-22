"""Why the hillslope chi_h of chi_three_integrals.py is 23 percent low in
slope on the model landscape: the share of the erosion that stream power
does on the hillslope. (Andy, 22 November 2026: "is the offset because of
enhanced erosion due to the sum with fluvial processes?")

With dz/dt = U - K A^m S + D lap z at steady state, along a tube of flow
lines of width w the diffusive flux Q = D S w obeys
    dQ/ds = (U - K A^m S) w = U w - (A / A_0)^m Q / l_c,
so D S = U a f, where f = 1 - (the mean of K A^m S / U over the area
upslope) <= 1, and f follows from A alone: the area upslope accumulated with
each link discounted by exp(-(A / A_0)^m ds / l_c). Here f is accumulated
down the D8 links ("f predicted") and compared with 1 - the accumulated known
share I of known_share.py. Then, for the channel of
chi_three_integrals_known.py (model top 14) and for all convex cells with
I < 1/2, A >= 40 m^2 and >= 50 m from the edge (cuts of Claude's; proposals),
the gradient is compared with (U/D) a f and with (U/D) a, for a from the
traced lines and from D8 (A / cell). Run and paths are fixed below
(uniform_dep0).

    python3 dev/synthetic_landlab/hillslope_discount_test.py
"""
import os, sys, json
import numpy as np
from osgeo import gdal
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path[:0]=[R, R+'/dev/flowline_heads', R+'/dev/synthetic_landlab']
import head_profiles as hp, hillslope_channel_split as hs, known_share
from rivernetworkx import dreich
from scipy.spatial import cKDTree
run=R+'/dev/synthetic_landlab/runs/uniform_dep0'; lines=run+'/flowline'
gt=gdal.Open(run+'/dem_2m.tif').GetGeoTransform(); dx=gt[1]
p,fields,_=known_share.load(run)
r=np.load(lines+'/rasters.npz'); filled=r['filled']
fi=dreich.build_flowinfo(filled,cellsize=dx); dreich.contributing_area(fi); dreich.distance_from_outlet(fi)
row,col,recv,N,fd=fi['row_of'],fi['col_of'],fi['recv'],fi['N'],fi['fd']
area=fi['ncontrib']*dx*dx; z=filled[row,col].astype(float)
step=np.where(fi['flc']==2,np.sqrt(2)*dx,dx)
a=np.maximum(r['a_line'][row,col].astype(float),dx*dx)/dx
K,D,U=p['K'],p['D_m2_per_yr'],p['U_m_per_yr']; kA=K*hs.A_0**hs.M_OVER_N; lc=D/kA; ks=U/kA
inc=np.nan_to_num(known_share.share(p,fields,row,col,area,(z-z[recv])/step))
order=np.argsort(fi['ncontrib'],kind='stable')
Q=np.full(N,dx*dx); QI=inc*dx*dx
disc=np.exp(-(area/hs.A_0)**hs.M_OVER_N*step/lc)
for n in order:
    rc=recv[n]
    if rc!=n:
        Q[rc]+=Q[n]*disc[n]; QI[rc]+=QI[n]
f=Q/area; fk=1-QI/area
x=gt[0]+(col+.5)*dx; y=gt[3]-(row+.5)*dx
tops=np.loadtxt(lines+'/model_tops.csv',delimiter=',',skiprows=1)
tree=cKDTree(np.c_[x,y]); h=int(tree.query(tops[14])[1])
path,k0=hp.main_stem(fi,h,int(hp.A_STOP/dx**2)); e=int(np.argmax(area[path]>=hs.A_ENDS[-1]))+1; P=path[:e]
def integ(i):
    w=(step[P]*i)[:-1]; return np.r_[np.cumsum(w[::-1])[::-1],0.]
ic=1/(area[P]/hs.A_0)**hs.M_OVER_N
cands={'chi_h = a/lc':a[P]/lc,'chi_D blend':1/(1/ic+lc/a[P]),'a f/lc, f predicted':a[P]*f[P]/lc,'a (1-Ibar)/lc, known I':a[P]*fk[P]/lc,
       'A_eff/dx/lc (all D8)':Q[P]/dx/lc}
print('known k_s %.4f; l_c %.3f; head index %d of %d'%(ks,lc,k0,e))
print('f predicted vs 1-Ibar known along path (every 4th hillslope cell):'); print(np.c_[area[P],a[P],f[P],fk[P],inc[P]][:k0+3:3].round(3))
for nm,i in cands.items():
    c=integ(i); zz=z[P]
    out=[]
    for sl in (slice(0,e),slice(0,k0+1),slice(k0,e)):
        q=np.polyfit(c[sl],zz[sl],1); out.append('%.4f / %.2f'%(q[0],(zz[sl]-np.polyval(q,c[sl])).std()))
    print('%-26s slope / RMS: whole %s; crest-head %s; head-end %s'%(nm,*out))
print()
gy,gx=np.gradient(filled.astype(float),dx); G=np.hypot(gx,gy)[row,col]
Spath=(z-z[recv])/step
hsl=P[:k0+1]
pred=U/D*a[hsl]*f[hsl]; predD8=U/D*Q[hsl]/dx
print('hillslope cells of the path: |grad z| / path slope: quartiles',np.percentile(G[hsl]/Spath[hsl],[25,50,75]).round(3))
print('|grad z| / [(U/D) a_line f]: quartiles',np.percentile(G[hsl]/pred,[25,50,75]).round(3))
print('|grad z| / [(U/D) A_eff/dx]: quartiles',np.percentile(G[hsl]/predD8,[25,50,75]).round(3))
print('straight-line crest-head distance %.1f m; D8 path length %.1f m'%(np.hypot(x[P[0]]-x[P[k0]],y[P[0]]-y[P[k0]]),fd[P[0]]-fd[P[k0]]))
# all convex hillslope cells in the landscape, interior
lap=(np.gradient(gy,dx,axis=0)+np.gradient(gx,dx,axis=1))[row,col]
m=(lap<0)&(inc<0.5)&(area>=40)&(row>25)&(row<filled.shape[0]-25)&(col>25)&(col<filled.shape[1]-25)
for nm,pr in (('a_line f',U/D*a*f),('a_line (no discount)',U/D*a),('A_eff/dx',U/D*Q/dx),('A/dx (no discount)',U/D*area/dx)):
    print('all convex cells with I<1/2, A>=40 m^2 (%d): |grad z| / [(U/D) %s]: quartiles %s'%(m.sum(),nm,np.percentile(G[m]/pr[m],[25,50,75]).round(3)))
print('steady-state check on those cells: (K A^m |grad z| - D lap)/U quartiles',np.percentile((K*area[m]**p['m']*G[m]-D*lap[m])/U,[25,50,75]).round(3))
