#!/usr/bin/env python3
"""Generate system/blockMeshDict for the mixerAMI2D tutorial.

Small 2D mixing tank (empty direction z) with:
  - a rotating rotor cellZone (hub .. impeller tip .. AMI rim), whose outer
    ring carries an impeller blade on each 'blade side' sector boundary;
  - a static outer annulus (AMI rim .. tank wall);
  - a sliding cyclicAMI (AMI1/AMI2) at the rim, with face-splitting topology
    changes enabled (createAMIFaces yes).

Zero-thickness geometry is created with duplicated (coincident) vertex
labels, the standard blockMesh trick (see OpenFOAM's
mixerVesselAMI2D-topologyChange):
  - the impeller blades duplicate the hub-ring vertices at the blade angles
    (the impeller-tip vertices stay shared so the two blade faces are not
    merged by blockMesh);
  - the AMI rim is present twice (rotor side 'ri', stator side 'ris') so the
    two cyclicAMI patches never merge.

Run:  python3 system/makeBlockMeshDict.py > system/blockMeshDict
The generated file is committed so that the CI (and Allrun) only needs blockMesh.
"""

import math

# Geometry (m)
rh = 0.02          # hub radius
rb = 0.045         # impeller tip radius
ri = 0.06          # AMI rim radius (rotor/stator interface)
R = 0.10           # tank radius
dz = 0.01          # thickness of the 2D slab

# Mesh
ns = 8             # number of sectors around the circle (45 deg each)
na = 4             # azimuthal cells per sector block
nr1 = 2            # radial cells hub -> impeller tip
nr2 = 2            # radial cells impeller tip -> AMI rim
nr3 = 4            # radial cells AMI rim -> tank wall
nz = 1             # frontal (empty) cells

# Blade sector boundaries (0 deg and 180 deg), as block indices
bladeBoundaries = {0, ns // 2}   # angle 0 and angle 180

rings = {
    'rh': rh,
    'rb': rb,
    'ri': ri,       # rotor side of the AMI
    'ris': ri,      # stator side of the AMI (duplicated ring)
    'R': R,
}

# ---------------- vertices ----------------
# A vertex label may be duplicated (two identical coordinates, distinct
# labels) to keep two blocks from being merged.  side='w' is used by the
# block starting at angle k, side='e' by the block ending at angle k.
verts = []          # index -> (x, y, z)
vlab = {}           # (ring, k in 0..ns, z, side) -> label


def v(ring, k, side, z):
    """Return global vertex label for ring 'ring', angle index k (0..ns,
    ns == 0), side w/e (only used for blade duplication on 'rh'), z.

    Vertex labels are keyed by the canonical angle index kk = k % ns so that
    the wrap-around sector (angle ns == angle 0) reuses the same vertices:
    adjacent blocks closing the circle stay attached.  On 'rh' at blade
    boundary angles the w and e vertices are deliberately duplicated
    (coincident, distinct labels) so the two faces of the zero-thickness
    blade are never merged by blockMesh."""
    kk = k % ns
    key = (ring, kk, z, side)
    if key in vlab:
        return vlab[key]
    # Non-blade angles share the w/e label so adjacent blocks stay attached.
    if ring != 'rh' or kk not in bladeBoundaries:
        other = 'e' if side == 'w' else 'w'
        if (ring, kk, z, other) in vlab:
            return vlab[(ring, kk, z, other)]
    label = len(verts)
    r = rings[ring]
    th = math.radians(kk * 360.0 / ns)
    verts.append((r * math.cos(th), r * math.sin(th), z))
    vlab[key] = label
    # For non-duplicated angles both w and e refer to this same vertex.
    if ring != 'rh' or kk not in bladeBoundaries:
        vlab[(ring, kk, z, 'e' if side == 'w' else 'w')] = label
    return label


def corners(ringI, ringO, b, z):
    """Return (a, bv, c, d) bottom/top corner labels for the sector block
    b spanning angle b..b+1 between rings ringI (inner) and ringO (outer):
       a = inner angle b, bv = outer angle b, c = outer angle b+1,
       d = inner angle b+1."""
    a = v(ringI, b, 'w', z)
    bv = v(ringO, b, 'w', z)
    c = v(ringO, b + 1, 'e', z)
    d = v(ringI, b + 1, 'e', z)
    return (a, bv, c, d)


# ---------------- arc edge mid points ----------------
def mid(ring, k, z):
    """Middle of the arc of ring 'ring' between angles k and k+1, at z."""
    r = rings[ring]
    th0 = math.radians(k % ns * 360.0 / ns)
    th1 = math.radians((k + 1) % ns * 360.0 / ns)
    th = 0.5 * (th0 + th1)
    return (r * math.cos(th), r * math.sin(th), z)


# ---------------- blocks ----------------
# Each block: (index, [8 vertices], (nrad, nazi, nz), zone or None)
# hex vertex order (blockMesh convention):
#   0 = inner, angle b,  z0 ;  1 = outer, angle b,   z0
#   2 = outer, angle b+1,z0 ;  3 = inner, angle b+1, z0
#   4..7 = same order on z = dz
# Faces: 0 = inner arc (0 4 7 3), 1 = outer arc (1 2 6 5),
#        2 = radial angle b (0 1 5 4), 3 = radial angle b+1 (3 7 6 2),
#        4 = front z0 (0 3 2 1), 5 = back z1 (4 5 6 7)
blocks = []         # (idx, verts, nxyz, zone)
edges = []          # (idx, face, localVertexA, localVertexB, midPoint)
gid = {}            # (ringI, ringO, b) -> block index


def add_block(ringI, ringO, b, nr, zone):
    idx = len(blocks)
    gid[(ringI, ringO, b)] = idx
    (a0, b0, c0, d0) = corners(ringI, ringO, b, 0)
    (a1, b1, c1, d1) = corners(ringI, ringO, b, dz)
    blocks.append((idx, [a0, b0, c0, d0, a1, b1, c1, d1], (nr, na, nz), zone))
    # outer arc (1 2 ~ b0->c0 and b1->c1), inner arc (0 3 ~ a0->d0, a1->d1)
    mo = mid(ringO, b, 0)
    vlist = blocks[-1][1]
    edges.append((vlist[1], vlist[2], mo))          # outer arc bottom
    edges.append((vlist[5], vlist[6], (mo[0], mo[1], dz)))   # outer arc top
    mi = mid(ringI, b, 0)
    edges.append((vlist[0], vlist[3], mi))          # inner arc bottom
    edges.append((vlist[4], vlist[7], (mi[0], mi[1], dz)))   # inner arc top


# Deduplicate curved edges: the same global vertex-pair can belong to two
# adjacent blocks (e.g. L1 outer arc and L2 inner arc both at ring rb) and
# blockMesh forbids duplicate edge definitions.
edgeDict = {}   # sorted (va, vb) -> midpoint


def dedup_edges():
    for (va, vb, m) in edges:
        key = (min(va, vb), max(va, vb))
        if key in edgeDict:
            assert edgeDict[key] == m, (key, edgeDict[key], m)
        else:
            edgeDict[key] = m


dedup_edges()


for b in range(ns):
    add_block('rh', 'rb', b, nr1, 'rotor')   # L1: hub -> impeller tip
for b in range(ns):
    add_block('rb', 'ri', b, nr2, 'rotor')   # L2: tip -> AMI rim (rotor)
for b in range(ns):
    add_block('ris', 'R', b, nr3, None)      # L3: AMI rim -> tank (stator)


# ---------------- output ----------------
out = []
w = out.append


def fmt(x):
    return '%.10g' % x


w('/*--------------------------------*- C++ -*----------------------------------*\\')
w('| =========                 |                                                 |')
w('| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |')
w('|  \\\\    /   O peration     | Version:  v2606                                 |')
w('|   \\\\  /    A nd           | Website:  www.openfoam.com                      |')
w('|    \\/     M anipulation  |                                                 |')
w('\\*---------------------------------------------------------------------------*/')
w('FoamFile')
w('{')
w('    version     2.0;')
w('    format      ascii;')
w('    class       dictionary;')
w('    object      blockMeshDict;')
w('}')
w('// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //')
w('// 2D mixing tank (empty direction z). Rotating rotor cellZone from the hub')
w('// (r = %g m) to the AMI rim (r = %g m), with two radial impeller blades at' % (rh, ri))
w('// 0 and 180 deg spanning hub .. impeller tip (r = %g m, block L1). A sliding' % rb)
w('// cyclicAMI at r = %g m separates the rotor from the static annulus' % ri)
w('// (stator) that reaches the tank wall at r = %g m.' % R)
w('// The blades and the AMI are zero-thickness interfaces built from duplicated')
w('// (coincident) vertex labels, see mixerVesselAMI2D-topologyChange.')
w('')
w('scale   1;')
w('')
w('vertices')
w('(')
for (x, y, z) in verts:
    w('    (%s %s %s)' % (fmt(x), fmt(y), fmt(z)))
w(');')
w('')
w('edges')
w('(')
for (va, vb), m in sorted(edgeDict.items()):
    w('    arc %d %d (%s %s %s)' % (va, vb, fmt(m[0]), fmt(m[1]), fmt(m[2])))
w(');')
w('')
w('blocks')
w('(')
for (idx, vlist, n, zone) in blocks:
    if zone:
        w('    hex (%s) %s (%d %d %d) simpleGrading (1 1 1)'
          % (' '.join(str(vv) for vv in vlist), zone, n[0], n[1], n[2]))
    else:
        w('    hex (%s) (%d %d %d) simpleGrading (1 1 1)'
          % (' '.join(str(vv) for vv in vlist), n[0], n[1], n[2]))
w(');')
w('')
w('boundary')
w('(')
# front / back (empty)
w('    front')
w('    {')
w('        type            empty;')
w('        faces')
w('        (')
for (idx, vlist, n, zone) in blocks:
    w('            (%d 4)' % idx)
w('        );')
w('    }')
w('')
w('    back')
w('    {')
w('        type            empty;')
w('        faces')
w('        (')
for (idx, vlist, n, zone) in blocks:
    w('            (%d 5)' % idx)
w('        );')
w('    }')
w('')
# hub wall (L1 inner arc = face 0)
w('    hub')
w('    {')
w('        type            wall;')
w('        faces')
w('        (')
for b in range(ns):
    w('            (%d 0)' % gid[('rh', 'rb', b)])
w('        );')
w('    }')
w('')
# impeller blades: radial (2 = angle b) faces of the L1 blocks on each side
# of the blade boundaries, i.e. the blocks that start (face 2) or end
# (face 3) at a blade angle.
w('    impeller')
w('    {')
w('        type            wall;')
w('        faces')
w('        (')
for b in range(ns):
    if b in bladeBoundaries:
        w('            (%d 2)   // block %d, radial face at angle %d deg'
          % (gid[('rh', 'rb', b)], b, b * (360 // ns)))
    if b in bladeBoundaries:
        w('            (%d 3)   // block %d, radial face at angle %d deg'
          % (gid[('rh', 'rb', (b - 1) % ns)], (b - 1) % ns, b * (360 // ns)))
w('        );')
w('    }')
w('')
# AMI1: rotor rim (L2 outer arc = face 1)
# Note: no 'createAMIFaces' needed here.  Since v2606 the
# dynamicMotionSolverFvMeshAMI mesh sets changeTopology() internally, so the
# face-splitting topology change is triggered by simply using that motion
# solver (see OpenFOAM mixerVesselAMI2D-topologyChange README).
w('    AMI1')
w('    {')
w('        type            cyclicAMI;')
w('        neighbourPatch  AMI2;')
w('        transform       noOrdering;')
w('        moveFaceCentres yes;')
w('        faces')
w('        (')
for b in range(ns):
    w('            (%d 1)' % gid[('rb', 'ri', b)])
w('        );')
w('    }')
w('')
# AMI2: stator rim (L3 inner arc = face 0)
w('    AMI2')
w('    {')
w('        type            cyclicAMI;')
w('        neighbourPatch  AMI1;')
w('        transform       noOrdering;')
w('        moveFaceCentres yes;')
w('        faces')
w('        (')
for b in range(ns):
    w('            (%d 0)' % gid[('ris', 'R', b)])
w('        );')
w('    }')
w('')
# tank wall (L3 outer arc = face 1)
w('    stator')
w('    {')
w('        type            wall;')
w('        faces')
w('        (')
for b in range(ns):
    w('            (%d 1)' % gid[('ris', 'R', b)])
w('        );')
w('    }')
w(');')
w('')
w('mergePatchPairs')
w('(')
w(');')
w('')
w('// ************************************************************************* //')

print('\n'.join(out))
