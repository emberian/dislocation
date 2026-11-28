"""Generate periodic BCC crystals with crystallographic Volterra cuts."""
import itertools
import json
from pathlib import Path
import numpy as np
from model import A0, B


def unit(v):
    return np.array(v, dtype=float)/np.linalg.norm(v)


# x cross y = [1,1,-2].
TRANSLATIONS = np.array([[.5,.5,.5], [1,-1,0], [1,1,-2]])


def lattice(translations, repeats):
    lengths = np.linalg.norm(translations,axis=1)*A0*repeats
    axes = np.array([unit(t) for t in translations])
    # Enumerate just one oriented unit cell, then tile it.
    corners = np.array(list(itertools.product([0,1],repeat=3))) @ translations
    ranges = [range(int(np.floor(lo))-1,int(np.ceil(hi))+1)
              for lo,hi in zip(corners.min(axis=0),corners.max(axis=0))]
    candidates = np.array(list(itertools.product(*ranges)))
    candidates = np.vstack([candidates,candidates+.5])
    frac = candidates @ np.linalg.inv(translations)
    motif = frac[(frac>=-1e-7).all(axis=1) & (frac<1-1e-7).all(axis=1)]
    tile = np.indices(repeats).reshape(3,-1).T
    positions = ((tile[:,None,:]+motif+.071)/repeats).reshape(-1,3)*lengths
    assert len(positions) == round(2*abs(np.linalg.det(translations))*np.prod(repeats))
    return positions, lengths, axes


def dipole(r, lengths, screw):
    # Periodic array, using a y image sum and the analytic periodic-x
    # logarithm. A half-period transverse offset balances the leading image
    # force. Constant displacement gradients make the cut periodic modulo b.
    glide = 2 if screw else 0
    x, y = r[:,glide], r[:,1]
    w,h = lengths[glide],lengths[1]
    u = np.zeros_like(r)
    bx = np.zeros(len(r))
    by = np.zeros(len(r))
    nu = .32  # Seed only. Subsequent relaxation uses the pair force.
    # Two opposite dipoles remove the macroscopic plastic shear and its
    # compensating homogeneous stress. Transverse image forces cancel at
    # symmetry-related core positions in the ideal quadrupole.
    centers = [(fx*w+.13,fy*h+.21) for fy in (.25,.75) for fx in (.25,.75)]
    for ((cx1,cy),(cx2,_)),row_sign in [((centers[0],centers[1]),1),((centers[2],centers[3]),-1)]:
        # Pair opposite cores on each glide row inside one 2pi-periodic ratio
        # so the sin(theta/2) 4pi vertical branch cuts cancel identically.
        t1 = 2*np.pi*(x-cx1)/w
        t2 = 2*np.pi*(x-cx2)/w
        for image in range(-5,6):
            z = 2*np.pi*(y-cy-image*h)/w
            bx += row_sign*np.angle(np.sin((t1+1j*z)/2)/np.sin((t2+1j*z)/2))
            if not screw:
                for theta,charge in ((t1,row_sign),(t2,-row_sign)):
                    den = np.cosh(z)-np.cos(theta)
                    bx += charge*z*np.sin(theta)/(4*(1-nu)*den)
                    by += charge*(-(1-2*nu)*np.log(den)/(4*(1-nu))
                                  + z*np.sinh(z)/(4*(1-nu)*den))
    # Crossing a period along x intersects a branch cut for rows between
    # opposite cores, changing the displacement by one lattice vector.
    u[:,0] = B*bx/(2*np.pi)
    u[:,1] = B*by/(2*np.pi)
    return r+u


def disk(r, center, normal, burgers, radius):
    """Signed solid angle of a polygonal disk via oriented triangle fan."""
    n = unit(normal)
    e1 = unit(np.cross(n, [0,0,1]))
    e2 = np.cross(n,e1)
    phase = np.linspace(0,2*np.pi,49)
    vertices = radius*(np.cos(phase)[:,None]*e1+np.sin(phase)[:,None]*e2)
    point = center-r
    lens = np.linalg.norm(point,axis=1)
    omega = np.zeros(len(r))
    for v,w in zip(vertices[:-1],vertices[1:]):
        p,q = point+v,point+w
        lp,lq = np.linalg.norm(p,axis=1),np.linalg.norm(q,axis=1)
        det = point @ np.cross(v,w)
        denom = (lens*lp*lq+lens*np.sum(p*q,axis=1)
                 +lp*np.sum(q*point,axis=1)+lq*np.sum(point*p,axis=1))
        omega += 2*np.arctan2(det,denom)
    return omega[:,None]*np.asarray(burgers)/(4*np.pi)


def crossed_ribbons(pos,lengths):
    """Two through-going edge dipoles; cubic translations preserve both cuts."""
    if not np.allclose(lengths,lengths[0]):
        raise ValueError("Periodic intersecting ribbons require a cubic cell")
    center = lengths/2 + A0*np.array([.093,.137,.211])
    displacement = np.zeros_like(pos)
    for bvec,nvec,orientation in [([1,1,1],[1,-1,0],1),([1,-1,-1],[1,0,1],-1)]:
        m,n = unit(bvec),unit(nvec)
        w,h = lengths[0]/np.linalg.norm(bvec),lengths[0]/np.linalg.norm(nvec)
        x=(pos-center)@m
        y=(pos-center)@n
        x-=w*np.floor(x/w+.5)
        y-=h*np.floor(y/h+.5)
        u=np.zeros(len(x))
        v=np.zeros(len(x))
        nu=.32
        t1,t2 = 2*np.pi*x/w, 2*np.pi*(x-w/2)/w
        for image in range(-5,6):
            z=2*np.pi*(y-image*h)/w
            u+=np.angle(np.sin((t1+1j*z)/2)/np.sin((t2+1j*z)/2))
            for angle,sign in ((t1,1),(t2,-1)):
                den=np.cosh(z)-np.cos(angle)
                u+=sign*z*np.sin(angle)/(4*(1-nu)*den)
                v+=sign*(-(1-2*nu)*np.log(den)+z*np.sinh(z)/den)/(4*(1-nu))
        # The neutral pair has one-half-period disregistry along y.
        u+=np.pi*y/h
        displacement+=orientation*B/(2*np.pi)*(u[:,None]*m+v[:,None]*n)
    return pos+displacement


def make(kind, repeats=None, radius_b=8, junction="loops"):
    line = kind in ("screw","edge")
    if repeats is None:
        # Approximately square transverse section with multiple line repeats;
        # (32,32,32) keeps offset junction-loop rims clear of the boundary taper.
        repeats = {"screw":(10,30,18),"edge":(52,30,4),"junction":(32,32,32)}.get(kind,(26,26,26))
    trans = TRANSLATIONS if line else np.eye(3)
    pos,lengths,axes = lattice(trans,repeats)
    reference = pos.copy()
    radius = radius_b*B
    if line:
        pos = dipole(pos,lengths,kind=="screw")
    elif kind=="junction" and junction=="lines":
        pos=crossed_ribbons(pos,lengths)
    elif kind != "perfect":
        center = lengths/2 + A0*np.array([.093,.137,.211])
        b1 = A0*np.array([.5,.5,.5])
        b2 = A0*np.array([.5,-.5,-.5])
        n1, n2 = unit([1,-1,0]), unit([1,0,1])
        if kind=="shear":
            n1 = unit([1,0,-1])
        if kind=="prismatic":
            n1 = unit(b1)
            dr = pos-center
            h = dr@n1
            inside = (np.linalg.norm(dr-h[:,None]*n1,axis=1)<radius) & (abs(h)<B/2)
            pos,reference = pos[~inside],reference[~inside]
        seeds = [(center, n1, b1)]
        if kind=="junction":
            # Place two locally anti-parallel tangents along the plane
            # intersection, with the disks approaching from opposite sides.
            tangent = unit(np.cross(n1,n2))
            c1 = center + .88*radius*np.cross(n1,tangent)
            c2 = center - .88*radius*np.cross(n2,tangent)
            # Opposite tangents with equal b would annihilate; orient the
            # second cut oppositely to give b1+b2 along the common tangent.
            seeds = [(c1,n1,b1),(c2,n2,-b2)]
        displacement = np.zeros_like(pos)
        for c,n,b in seeds:
            displacement += disk(pos,c,n,b,radius)
        # Taper only the distant seed displacement to make the box seamless.
        extent = np.max(abs((pos-lengths/2)/lengths),axis=1)
        t = np.clip((.5-extent)/.10,0,1)
        pos += (t*t*(3-2*t))[:,None]*displacement
    np.savez("reference.npz",r=reference, lengths=lengths, axes=axes)
    with open("seed.data","w") as f:
        f.write(f"BCC {kind}\n\n{len(pos)} atoms\n1 atom types\n\n")
        for i,axis in enumerate("xyz"):
            f.write(f"0 {lengths[i]:.16g} {axis}lo {axis}hi\n")
        f.write("0 0 0 xy xz yz\n\nAtoms # charge\n\n")
        np.savetxt(f,np.c_[np.arange(1,len(pos)+1),np.ones((len(pos),2)),
                            np.mod(pos,lengths)],fmt=["%d","%d","%d","%.13g","%.13g","%.13g"])
    Path("geometry.json").write_text(json.dumps(dict(kind=kind, repeats=repeats,
        radius_b=radius_b,junction=junction,atoms=len(pos),lengths=lengths.tolist(),axes=axes.tolist()),indent=2)+"\n")
    return lengths
