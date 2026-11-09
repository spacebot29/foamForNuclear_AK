from __future__ import annotations

import numpy as np

import attrs
import foamForNuclear.mesh as mesh


@attrs.define(init=False, slots=False, kw_only=True)
class SphereOctantBlockMesh(mesh.BlockMesh):
    """
    BlockMesh for one octant (x, y, z >= 0) of a 3D sphere with concentric
    layers, without a pole axis ("cubed sphere").

    Attributes
    ----------
    inner_radius : float
        Inner radius of the innermost layer (0 for a solid sphere).
    layers : list of (str, float, int)
        Layer definitions: (zone_name, outer_radius, nr_radial).
    n : int
        Cells along each side of the three surface blocks.
    """
    inner_radius: float = 0.0
    layers: list
    n: int = 16

    def __init__(
        self,
        *,
        scale: float = 1.0,
        inner_radius: float = 0.0,
        layers: list,
        n: int = 16,
    ):
        super().__init__(scale=scale)
        self.inner_radius = inner_radius
        self.layers = layers
        self.n = n

    @property
    def angular_fraction(self) -> float:
        """Fraction of the full sphere covered by the mesh (1/8)."""
        return 0.125


def _unit(v) -> np.ndarray:
    v = np.asarray(v, float)
    return v/np.linalg.norm(v)


# Directions on the octant surface: axes, edge mid-points and centre O
_DIRS = {
    "A": _unit([1, 0, 0]), "B": _unit([0, 1, 0]), "C": _unit([0, 0, 1]),
    "AB": _unit([1, 1, 0]), "BC": _unit([0, 1, 1]), "CA": _unit([1, 0, 1]),
    "O": _unit([1, 1, 1]),
}

# The spherical triangle A-B-C split into three quads meeting at O
_QUADS = (("A", "AB", "O", "CA"), ("B", "BC", "O", "AB"), ("C", "CA", "O", "BC"))


def sphere_octant(
    *,
    scale: float = 1.0,
    inner_radius: float = 0.0,
    layers: list[tuple[str, float, int]],
    n: int = 16,
    grad_r: list[float] | None = None,
    core_fraction: float = 0.5,
) -> SphereOctantBlockMesh:
    """
    Build one octant (x, y, z >= 0) of a 3D sphere with concentric layers,
    without a pole axis. The octant surface (a spherical triangle) is split
    into three quads that meet at the centre direction (1, 1, 1), each meshed
    with ``n`` x ``n`` cells and extruded radially through the layers. No
    cell is collapsed on an axis; at the centre direction three cells meet
    instead of four. The three cut planes lie on x = 0, y = 0 and z = 0, so
    symmetry conditions there act on single displacement components.

    Parameters
    ----------
    scale : float
        Global scale factor for the mesh (e.g. 1e-6 to input radii in μm).
    inner_radius : float
        Inner radius of the first layer. If > 0, an ``inner`` patch is
        created. If 0, the first layer is a solid sphere with a cube-shaped
        core block (default 0).
    layers : list of (name, outer_radius, nr_radial)
        Ordered innermost → outermost, as in ``sphere_1d``.
    n : int
        Cells along each side of the three surface blocks (default 16); the
        octant has 3 n^2 cells per radial cell. Interface stresses converge
        at first order in n.
    grad_r : list of float or None
        Last/first radial cell size per layer (default 1 for all).
    core_fraction : float
        Solid sphere only: distance of the core cube corner (along (1, 1, 1))
        from the centre, as a fraction of the first layer radius (default 0.5).

    Returns
    -------
    SphereOctantBlockMesh
        BlockMesh with ``outer``, ``x0``, ``y0``, ``z0`` (the planes x = 0,
        y = 0, z = 0) and, when ``inner_radius > 0``, ``inner`` patches. Use
        ``angularFraction 0.125`` in the solver options.
    """
    if not layers:
        raise ValueError("At least one layer must be provided.")
    if inner_radius < 0.0:
        raise ValueError("inner_radius cannot be negative.")
    if n < 1:
        raise ValueError("n must be a positive integer.")
    if not 0.0 < core_fraction < 1.0:
        raise ValueError("core_fraction must be between 0 and 1.")
    grad_r = grad_r or [1.0]*len(layers)
    if len(grad_r) != len(layers):
        raise ValueError("grad_r needs one value per layer.")

    radii = [inner_radius] + [r for (_, r, _) in layers]
    for i in range(len(layers)):
        if radii[i + 1] <= radii[i]:
            raise ValueError("Layer outer radii must increase.")

    bm = SphereOctantBlockMesh(
        scale=scale,
        inner_radius=inner_radius,
        layers=layers,
        n=n,
    )
    bm.isMergeCoincidentPoints = True

    solid = inner_radius == 0.0
    # Solid sphere: core cube [0, a]^3, its corner at core_fraction*R1 along O
    a = core_fraction*radii[1]/np.sqrt(3.0)

    def point(i_r, d):
        """Vertex on sphere i_r in direction d (on the core cube for i_r = 0
        of a solid sphere)."""
        u = _DIRS[d]
        p = a*u/np.max(u) if (solid and i_r == 0) else radii[i_r]*u
        return mesh.Point(*[float(c) for c in p])

    patches = {
        name: mesh.Face(name=name, boundaryType="patch")
        for name in ("inner", "outer", "x0", "y0", "z0")
    }
    # Side faces of a block, in the order of its bottom quad edges 0-1, 1-2, 2-3, 3-0
    side_faces = ("frontFace", "rightFace", "backFace", "leftFace")

    for L, (name, _, nr) in enumerate(layers):
        bm.add_sphere(f"{name}_outer", radii[L + 1])
        if L == 0 and not solid:
            bm.add_sphere(f"{name}_inner", radii[0])

        for q in _QUADS:
            # Order the quad so that x1 x x2 points outwards (x3 radial)
            p = [_DIRS[d] for d in q]
            if np.dot(np.cross(p[1] - p[0], p[3] - p[0]), p[0]) < 0:
                q = (q[0], q[3], q[2], q[1])

            block = bm.create_block(
                name,
                [point(L, d) for d in q] + [point(L + 1, d) for d in q],
                nx=n, ny=n, nz=nr, gradz=grad_r[L],
            )

            # Great-circle arcs along the quad edges, both radii
            for k in range(4):
                d0, d1 = q[k], q[(k + 1) % 4]
                mid = _unit(_DIRS[d0] + _DIRS[d1])
                for (offset, i_r) in ((0, L), (4, L + 1)):
                    if solid and i_r == 0:
                        continue  # straight edges on the core cube
                    m = radii[i_r]*mid
                    block.add_edge_arc(
                        offset + k, offset + (k + 1) % 4,
                        x=float(m[0]), y=float(m[1]), z=float(m[2]),
                    )

            # Project the shell faces onto their spheres (by vertices, so an
            # interface face is curved for the blocks on both sides)
            bm.add_face_projection(block.topFace(), f"{name}_outer")
            if L == 0 and not solid:
                bm.add_face_projection(block.bottomFace(), f"{name}_inner")
                patches["inner"].add_sub_face(block.bottomFace())
            if L == len(layers) - 1:
                patches["outer"].add_sub_face(block.topFace())

            # Side faces lying on a coordinate plane
            for k in range(4):
                d0, d1 = _DIRS[q[k]], _DIRS[q[(k + 1) % 4]]
                for c, plane in enumerate(("x0", "y0", "z0")):
                    if abs(d0[c]) < 1e-12 and abs(d1[c]) < 1e-12:
                        patches[plane].add_sub_face(getattr(block, side_faces[k])())

    if solid:
        # Core cube: left/front/bottom on x = 0, y = 0, z = 0
        name = layers[0][0]
        core = bm.create_block(
            name,
            [
                mesh.Point(0, 0, 0), mesh.Point(a, 0, 0), mesh.Point(a, a, 0), mesh.Point(0, a, 0),
                mesh.Point(0, 0, a), mesh.Point(a, 0, a), mesh.Point(a, a, a), mesh.Point(0, a, a),
            ],
            nx=n, ny=n, nz=n,
        )
        patches["x0"].add_sub_face(core.leftFace())
        patches["y0"].add_sub_face(core.frontFace())
        patches["z0"].add_sub_face(core.bottomFace())

    for face in patches.values():
        if not face.is_empty:
            bm.add_boundary(face)

    return bm
