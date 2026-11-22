"""What is amiss with the specific catchment area from the traced lines?
(Andy, 22 November 2026.) Found: direction. flowline_convergence.py counts a
line once in each cell that holds one of its points (points every STEP of a
cell), and a = a_line / cell divides by one cell width. A square cell crossed
at an angle t from the grid axis catches lines over a width of
    W = cos t + sin t - STEP sin t cos t   cells
(the band cos t + sin t, less the corner chords shorter than a step that can
fall between two points), so a is too large by W: 1 along the axes, 1.164 on
the diagonal for STEP = 0.5.

Test on the model landscape uniform_dep0, where the hillslope gradient is
known: G = (U/D) a f (hillslope_discount_test.py; f the discount for the
fluvial share, from D8). Cells: convex, known fluvial share < 1/2,
A >= 40 m^2, >= 50 m from the edge (cuts of Claude's; proposals). Printed:
the median of G / [(U/D) a f] by the angle of the gradient from the nearest
grid axis, with a = a_line / cell and with a = a_line / (cell W); then by
drainage area and by a itself. a_line comes in whole lines of
(SEED_SPACING cell)^2 = 16 m^2, so a comes in steps of 8 m here.

    python3 dev/synthetic_landlab/a_line_width_test.py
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
gy,gx=np.gradient(filled.astype(float),dx); G=np.hypot(gx,gy)[row,col]
lap=(np.gradient(gy,dx,axis=0)+np.gradient(gx,dx,axis=1))[row,col]
m=(lap<0)&(inc<0.5)&(area>=40)&(row>25)&(row<filled.shape[0]-25)&(col>25)&(col<filled.shape[1]-25)
th=np.degrees(np.arctan2(np.abs(gy),np.abs(gx)))[row,col]; th=np.minimum(th,90-th)   # 0 = along a grid axis, 45 = diagonal
ratio=G/(U/D*a*f); r8=G/(U/D*Q/dx)
alost=r['a_lost'][row,col]/dx
t=np.radians(th); s=0.5
W=np.cos(t)+np.sin(t)-s*np.sin(t)*np.cos(t)
rw=ratio*W
print('W = cos + sin - STEP sin cos. Columns: angle bin; median G/[(U/D) a f] with a = a_line/dx; with a = a_line/(dx W); 1/W at bin center')
for lo in range(0,45,5):
    k=m&(th>=lo)&(th<lo+5); tc=np.radians(lo+2.5)
    print('%2d-%2d  %.3f  %.3f  %.3f'%(lo,lo+5,np.median(ratio[k]),np.median(rw[k]),1/(np.cos(tc)+np.sin(tc)-s*np.sin(tc)*np.cos(tc))))
print('all %d cells: median %.3f -> %.3f; quartiles %s -> %s'%(m.sum(),np.median(ratio[m]),np.median(rw[m]),np.percentile(ratio[m],[25,75]).round(3),np.percentile(rw[m],[25,75]).round(3)))
for lo,hi in ((40,70),(70,100),(100,150),(150,200),(200,400)):
    k=m&(area>=lo)&(area<hi); print('A %g-%g: %d cells; median %.3f -> %.3f; median a_line/dx %.1f m, A_d8/dx %.1f m'%(lo,hi,k.sum(),np.median(ratio[k]),np.median(rw[k]),np.median(a[k]),np.median(area[k]/dx)))
# by a itself
for lo,hi in ((8,16),(16,32),(32,64),(64,128),(128,1e9)):
    k=m&(a>=lo)&(a<hi); print('a_line/dx %g-%g m: %d cells; median %.3f -> %.3f'%(lo,hi,k.sum(),np.median(ratio[k]),np.median(rw[k])))
