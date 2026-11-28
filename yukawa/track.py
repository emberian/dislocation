"""Burgers circuits on periodic Delaunay tetrahedra, in affine crystal coordinates.

Each triangular circuit maps oriented bonds to nearest ideal BCC translations.
The closing error is in a0/2 crystal units. Dual links meet at tetrahedra.
"""
import argparse
import itertools
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.spatial import Delaunay, cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from model import A0, B


def frame(path):
    with open(path) as f:
        f.readline()
        step = int(f.readline())
        f.readline()
        count = int(f.readline())
        tilted = "xy" in f.readline()
        box = [list(map(float,f.readline().split())) for _ in range(3)]
        header = f.readline().split()[2:]
        data = np.loadtxt(f, max_rows=count, ndmin=2)
    xy,xz,yz = [v[2] for v in box] if tilted else (0,0,0)
    low = np.array([box[0][0]-min(0,xy,xz,xy+xz),box[1][0]-min(0,yz),box[2][0]])
    high = [box[0][1]-max(0,xy,xz,xy+xz),box[1][1]-max(0,yz),box[2][1]]
    lengths = high-low
    cell = np.diag(lengths)
    cell[1,0],cell[2,0],cell[2,1] = xy,xz,yz
    data = data[np.argsort(data[:,header.index("id")])]
    frac = data[:,[header.index(k) for k in ("xs","ys","zs")]]%1
    return step, frac, cell


def translation(bonds):
    """Closest lattice vector among the two interpenetrating SC sublattices."""
    v = bonds * (2/A0)
    even = 2*np.rint(v/2)
    odd = 2*np.rint((v-1)/2)+1
    odd_closer = np.sum((v-odd)**2,axis=-1)<np.sum((v-even)**2,axis=-1)
    return np.where(odd_closer[...,None],odd,even).astype(np.int16)


def circuits(frac, lengths, axes):
    padded, atom_ids = [], []
    # Use the affine-unstrained frame for both bond mapping and tessellation.
    pos = frac*lengths
    for shift in itertools.product((-1,0,1),repeat=3):
        p = pos+np.array(shift)*lengths
        keep = ((p>-2*A0)&(p<lengths+2*A0)).all(axis=1)
        padded.append(p[keep])
        atom_ids.append(np.flatnonzero(keep))
    cloud = np.concatenate(padded)
    ids = np.concatenate(atom_ids)
    # Tiny deterministic ID-based jitter resolves equal-sphere cases in
    # periodic images identically. Physical bond vectors remain unperturbed.
    jitter = np.random.default_rng(7137).uniform(-1e-9,1e-9,(len(pos),3))
    triangulation = Delaunay(cloud+jitter[ids])
    tets = triangulation.simplices
    centers = sum(cloud[tets[:,i]] for i in range(4))/4
    inside = np.flatnonzero(((centers>=0)&(centers<lengths)).all(axis=1))
    links = []
    # Six bond mappings serve all four faces of a tetrahedron. Bound
    # scratch storage independently of the number of ions in a wide cell.
    for offset in range(0,len(inside),12000):
        block=inside[offset:offset+12000]
        vertices=cloud[tets[block]]
        bond={(i,j):translation((vertices[:,j]-vertices[:,i])@axes)
              for i,j in itertools.combinations(range(4),2)}
        for opposite in range(4):
            u,v,w=[j for j in range(4) if j!=opposite]
            bvec=bond[u,v]+bond[v,w]-bond[u,w]
            for i in np.flatnonzero(np.any(bvec!=0,axis=1)):
                a=block[i]
                b=triangulation.neighbors[a,opposite]
                if b<0:
                    raise ValueError("Incomplete periodic face")
                first,second=tuple(sorted(ids[tets[a]])),tuple(sorted(ids[tets[b]]))
                if first>=second:
                    continue
                burger=bvec[i]
                normal=np.cross(vertices[i,v]-vertices[i,u],vertices[i,w]-vertices[i,u])
                sense=1 if np.dot(normal,centers[b]-centers[a])>0 else -1
                if burger[np.flatnonzero(burger)[0]]<0:
                    burger=-burger
                    sense=-sense
                links.append((first,second,tuple(burger.tolist()),centers[a].copy(),centers[b].copy(),sense))
    return links


def components(links):
    keys = sorted({k for a,b,*_ in links for k in (a,b)})
    lookup = {v:i for i,v in enumerate(keys)}
    edge = np.array([(lookup[a],lookup[b]) for a,b,*_ in links],dtype=int).reshape(-1,2)
    graph = coo_matrix((np.ones(len(edge)),edge.T), shape=(len(keys),len(keys))).tocsr()
    n, label = connected_components(graph,directed=False)
    return [[links[j] for j in np.flatnonzero(label[edge[:,0]]==i)] for i in range(n)]


def describe(links,lengths):
    if not links:
        return []
    records=[]
    for group in components(links):
        starts = np.array([v[3] for v in group])
        ends = np.array([v[4] for v in group])
        d = ends-starts
        w = np.linalg.norm(d,axis=1)
        mid = (starts+.5*d)%lengths
        phase = 2*np.pi*mid/lengths
        mean = np.sum(w[:,None]*np.exp(1j*phase),axis=0)
        center = (np.angle(mean)/(2*np.pi)%1)*lengths
        dr = mid-center
        dr -= lengths*np.rint(dr/lengths)
        spread = np.sqrt(np.average(dr*dr,weights=w,axis=0))/B
        tangent = d/w[:,None]
        orientation = (tangent*w[:,None]).T@tangent/w.sum()
        cov = (dr*w[:,None]).T@dr/w.sum()
        vals,vecs = np.linalg.eigh(cov)
        directed=d*np.array([v[5] for v in group])[:,None]
        winding=np.sum(directed,axis=0)/lengths
        degree=defaultdict(int)
        for v in group:
            for node in v[:2]:
                degree[node]+=1
        area=None
        if all(count==2 for count in degree.values()) and np.max(abs(winding))<1e-6:
            # Unwrap along the circuit, including loops that cross a box face.
            adjacency=defaultdict(list)
            for v,delta in zip(group,directed):
                start,end=(v[0],v[1]) if v[5]>0 else (v[1],v[0])
                adjacency[start].append((end,delta))
            node=next(iter(degree))
            r=np.zeros(3)
            avec=np.zeros(3)
            valid_loop=True
            for _ in group:
                if len(adjacency[node])!=1:
                    valid_loop=False
                    break
                node,delta=adjacency[node][0]
                avec+=np.cross(r,delta)
                r+=delta
            if valid_loop:
                area=(avec/(2*B**2)).tolist()
        records.append(dict(winding=winding.tolist(),area_vector_b2=area,length_b=float(w.sum()/B),center_b=(center/B).tolist(),
            rms_b=spread.tolist(),gyration_b=np.sqrt(np.maximum(vals,0)).tolist(),
            thin_axis=vecs[:,0].tolist(),tangent_diagonal=orientation.diagonal().tolist(),
            links=len(group)))
    return sorted(records,key=lambda v:-v["length_b"])


def measure(path, reference, kind):
    step,frac,cell=frame(path)
    lengths,axes=reference["lengths"],reference["axes"]
    links = circuits(frac,lengths,axes)
    families=defaultdict(list)
    incident=defaultdict(list)
    balance=defaultdict(lambda:np.zeros(3,dtype=int))
    for link in links:
        a,b,burg,*_=link
        flux=np.asarray(burg)*link[5]
        balance[a]+=flux
        balance[b]-=flux
        families[burg].append(link)
        incident[a].append(burg)
        incident[b].append(burg)
    def label(v):
        return ",".join(map(str,v))
    families_out = {label(b):describe(edges,lengths) for b,edges in families.items()}
    endpoints={key for key,items in incident.items()
               if set(items)=={(2,0,0),(1,1,1),(1,-1,-1)} and len(items)==3}
    junctions=[]
    for chain in components(families[(2,0,0)]) if families[(2,0,0)] else []:
        nodes={x for link in chain for x in link[:2]}
        ends=nodes & endpoints
        points={node:pos for link in chain for node,pos in zip(link[:2],link[3:5])}
        span=0.
        if len(ends)==2:
            first,second=sorted(ends)
            dr=points[second]-points[first]
            dr-=lengths*np.rint(dr/lengths)
            span=float(np.linalg.norm(dr)/B)
        junctions.append(dict(nodes_with_both_parents=len(ends),end_to_end_b=span,
                              **describe(chain,lengths)[0]))
    # Assignment to ALL ideal sites, including the vacancy platelet. Estimate
    # the lattice origin from principal reciprocal-lattice phases to avoid a
    # center-of-mass drift turning into apparent site losses.
    from seed import lattice,TRANSLATIONS
    repeats=json.loads(Path("geometry.json").read_text())["repeats"]
    sites,_,_=lattice(TRANSLATIONS if kind in ("edge","screw") else np.eye(3),repeats)
    sites %= lengths
    fundamental=np.array([[1,1,0],[1,0,1],[0,1,1]])
    G=2*np.pi/A0*fundamental@axes.T
    def phases(r):
        return np.mean(np.exp(1j*(r@G.T)),axis=0)
    phase=phases(frac*lengths)/phases(sites)
    shift=np.linalg.solve(G,np.angle(phase))
    _,index=cKDTree(sites,boxsize=lengths).query((frac*lengths-shift)%lengths)
    occ=np.bincount(index,minlength=len(sites))
    extra={}
    if kind=="screw":
        from screw_core import screw_map
        extra["screw_circuits"]=screw_map(frac,reference)
    return dict(**extra,unbalanced_nodes=sum(bool(np.any(v)) for v in balance.values()),step=step, atoms=len(frac), crystal_order=np.abs(phase).tolist(),
                unoccupied=int(np.sum(occ==0)),excess=int(np.maximum(occ-1,0).sum()),
                families=families_out,junctions=junctions,open_ends=sum(len(v)==1 for v in incident.values()))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frames",nargs="+")
    args=parser.parse_args()
    ref=np.load("reference.npz")
    kind=json.loads(Path("geometry.json").read_text())["kind"]
    for path in args.frames:
        out=measure(path,ref,kind)
        Path(path+".json").write_text(json.dumps(out,indent=2)+"\n")
