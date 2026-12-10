import numpy as np
# hgrid.gr3: line0 title, line1 ne nn or nn ne, then nodes x y depth
path=r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c\hgrid.gr3"
lines=open(path).read().splitlines()
# SCHISM: first line title, second: nNodes nElems
parts=lines[1].split()
n1,n2=int(parts[0]),int(parts[1])
# usually nn ne
nn,ne=n1,n2
# detect: if following lines look like nodes (id x y d) for nn lines
def parse(nn_try):
    depths=[]
    for i in range(2,2+nn_try):
        p=lines[i].split()
        depths.append(float(p[3]))
    return np.array(depths)
d=parse(nn)
print("nn,ne",nn,ne,"depth min/max/std",d.min(),d.max(),d.std())
# side length 2d vs 3d: need node xyz - for flat bottom z=-depth, horizontal sides
# approximate max |dz| between adjacent nodes from elements
# skip full mesh; report if depth varies
print("unique depths sample",np.unique(np.round(d,6))[:20], "nunique",len(np.unique(np.round(d,4))))
