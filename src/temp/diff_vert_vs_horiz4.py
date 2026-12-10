import netCDF4 as nc, numpy as np, os
base=r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
FILL=1e20
sV=np.asarray(nc.Dataset(os.path.join(base,"gpuoutput","salinity_1.nc"))["salinity"][:])
sH=np.asarray(nc.Dataset(os.path.join(base,"gpuoutput_horizonly","salinity_1.nc"))["salinity"][:])
print("mtime V", os.path.getmtime(os.path.join(base,"gpuoutput","salinity_1.nc")))
print("mtime H", os.path.getmtime(os.path.join(base,"gpuoutput_horizonly","salinity_1.nc")))
wet=(np.abs(sV)<FILL)&(np.abs(sH)<FILL)
d=np.abs(sV.astype(np.float64)-sH.astype(np.float64))
d=np.where(wet,d,0.0)
print(f"max|dS|={d.max():.6e}  n>1e-6={np.sum(d>1e-6)}  n>1e-3={np.sum(d>1e-3)}  n>0.01={np.sum(d>0.01)}")
for it in [0,11,23,35,47]:
    di=d[it]; w=wet[it]
    print(f"  it={it}: max|dS|={di[w].max():.6e} mean|dS|={di[w].mean():.6e} n>1e-3={np.sum(di[w]>1e-3)}")
# where is largest diff
idx=np.unravel_index(np.argmax(d), d.shape)
print(f"argmax at it,node,lev={idx} S_V={sV[idx]} S_H={sH[idx]}")
