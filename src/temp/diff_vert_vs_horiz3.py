import netCDF4 as nc, numpy as np, os
base=r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
# Compare more fields that transport could affect
vars_files = [
 ("salinity_1.nc","salinity"),
 ("temperature_1.nc","temperature"),
 ("waterDensity_1.nc","waterDensity"),
 ("horizontalVelX_1.nc","horizontalVelX"),
 ("horizontalVelY_1.nc","horizontalVelY"),
]
FILL=1e20
for fn, vn in vars_files:
    a=np.asarray(nc.Dataset(os.path.join(base,"gpuoutput",fn))[vn][:])
    b=np.asarray(nc.Dataset(os.path.join(base,"gpuoutput_horizonly",fn))[vn][:])
    wet=(np.abs(a)<FILL)&(np.abs(b)<FILL)
    d=np.abs(a.astype(np.float64)-b.astype(np.float64))
    d=np.where(wet,d,0)
    print(f"{vn}: equal={np.array_equal(a,b)} max|d|={d.max():.6e} n>0={np.sum(d>0)} n>1e-12={np.sum(d>1e-12)}")

# Estimate vertical flux scale from elem w and face area ~ elem area (flat)
ds=nc.Dataset(os.path.join(base,"gpuoutput","out2d_1.nc"))
# face nodes for area
x=np.asarray(ds["SCHISM_hgrid_node_x"][:]); y=np.asarray(ds["SCHISM_hgrid_node_y"][:])
fn=np.asarray(ds["SCHISM_hgrid_face_nodes"][:])
ds.close()
areas=np.zeros(fn.shape[0])
for ie in range(fn.shape[0]):
    nd=fn[ie]; nd=nd[nd>0]-1
    if len(nd)<3: continue
    xx,yy=x[nd],y[nd]
    areas[ie]=0.5*abs(np.dot(xx,np.roll(yy,-1))-np.dot(yy,np.roll(xx,-1)))
we=np.asarray(nc.Dataset(os.path.join(base,"gpuoutput","verticalVelAtElement_1.nc"))["verticalVelAtElement"][-1])
wet=np.abs(we)<FILL
# rough |Qv|~|w|*area
qv=np.abs(we)*areas[:,None]
print(f"approx |Qv| from w*area: max={qv[wet].max():.6e} mean={qv[wet].mean():.6e} frac>1={np.mean(qv[wet]>1):.4f}")

# Check IC: is salt initially vertically uniform?
s=np.asarray(nc.Dataset(os.path.join(base,"gpuoutput","salinity_1.nc"))["salinity"][0])
spans=[]
for i in range(s.shape[0]):
    col=s[i]; m=np.abs(col)<FILL
    if m.sum()>=2: spans.append(col[m].max()-col[m].min())
spans=np.array(spans)
print(f"t0 S column spans: max={spans.max():.6e} p50={np.median(spans):.6e} p99={np.percentile(spans,99):.6e}")
s=np.asarray(nc.Dataset(os.path.join(base,"gpuoutput","salinity_1.nc"))["salinity"][-1])
spans=[]
for i in range(s.shape[0]):
    col=s[i]; m=np.abs(col)<FILL
    if m.sum()>=2: spans.append(col[m].max()-col[m].min())
spans=np.array(spans)
print(f"tend S column spans: max={spans.max():.6e} p50={np.median(spans):.6e} p99={np.percentile(spans,99):.6e}")
