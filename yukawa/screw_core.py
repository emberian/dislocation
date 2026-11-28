"""Axial differential displacement and triangular Burgers circuits on [111] strings."""
import itertools
import numpy as np
from scipy.spatial import Delaunay
from model import B


def screw_map(frac, reference):
    lengths = reference["lengths"]
    ideal = reference["r"]
    # The line repeat is b. Average complex phases over equivalent string
    # atoms before taking any differences, including thermally kinked lines.
    yz, group = np.unique(np.round((ideal[:,1:]%lengths[1:]),7),axis=0,return_inverse=True)
    u = (frac[:,0]*lengths[0]-ideal[:,0])/B
    c = np.bincount(group,weights=np.cos(2*np.pi*u))
    s = np.bincount(group,weights=np.sin(2*np.pi*u))
    phase = np.arctan2(s,c)/(2*np.pi)
    box = lengths[1:]
    padded,ids=[],[]
    for shift in itertools.product((-1,0,1),repeat=2):
        pts=yz+shift*box
        mask=((pts>-2*B)&(pts<box+2*B)).all(axis=1)
        padded.append(pts[mask])
        ids.append(np.flatnonzero(mask))
    pts,ids=np.concatenate(padded),np.concatenate(ids)
    tri=Delaunay(pts).simplices
    coords=pts[tri]
    centers=coords.mean(axis=1)
    diffs=phase[ids[tri[:,[1,2,0]]]]-phase[ids[tri]]
    diffs-=np.rint(diffs)
    winding=np.rint(diffs.sum(axis=1)).astype(int)
    keep=((centers>=0)&(centers<box)).all(axis=1)
    cores=[]
    for index in np.flatnonzero(keep & (winding!=0)):
        center=centers[index]
        # Record the three disregistries bounding each core and the six
        # directional weights in its first few rings for later inspection.
        edges={}
        for j in range(3):
            first=tri[:,j]
            second=tri[:,(j+1)%3]
            middle=(pts[first]+pts[second])/2
            near=np.linalg.norm(middle-center,axis=1)<2.5*B
            for k in np.flatnonzero(near):
                edge=tuple(sorted((ids[first[k]],ids[second[k]])))
                edges[edge]=(middle[k]-center,diffs[k,j])
        weights=np.zeros(6)
        for delta,diff in edges.values():
            angle=np.arctan2(delta[1],delta[0])%np.pi
            sector=int(np.floor(6*angle/np.pi+.5))%6
            weights[sector]+=diff**2
        cores.append(dict(winding=int(winding[index]),center_yz_b=(center/B).tolist(),
                          boundary_disregistry_b=diffs[index].tolist(),
                          angular_weights=(weights/weights.sum()).tolist()))
    return sorted(cores,key=lambda v:(v["winding"],*v["center_yz_b"]))
