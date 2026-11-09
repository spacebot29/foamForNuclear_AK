from __future__ import annotations

import math

import attrs
import foamForNuclear.mesh as mesh


@attrs.define(init=False, slots=False, kw_only=True)
class Sphere2DBlockMesh(mesh.BlockMesh):
    """
    BlockMesh for a 2D axisymmetric spherical shell with concentric layers,
    meshed in the x-z plane as a wedge about the z axis.

    Attributes
    ----------
    wedge_angle : float
        Wedge opening angle in degrees.
    inner_radius : float
        Inner radius of the innermost layer.
    layers : list of (str, float, int)
        Layer definitions: (zone_name, outer_radius, nr_radial).
    full : bool
        Whole meridian from pole to pole (True) or equator to pole (False).
    """
    wedge_angle: float = 0.25
    inner_radius: float
    layers: list
    full: bool = False

    def __init__(
        self,
        *,
        wedge_angle: float = 0.25,
        scale: float = 1.0,
        inner_radius: float,
        layers: list,
        full: bool = False,
    ):
        super().__init__(scale=scale)
        self.wedge_angle = wedge_angle
        self.inner_radius = inner_radius
        self.layers = layers
        self.full = full

    @property
    def angular_fraction(self) -> float:
        """Fraction of the full sphere covered by the mesh (wedge/360)."""
        return self.wedge_angle/360.0


def sphere_2d(
    *,
    wedge_angle: float = 0.25,
    scale: float = 1.0,
    inner_radius: float,
    layers: list[tuple[str, float, int]],
    n_phi: int = 90,
    grad_phi: float = 1.0,
    phi_blocks: list[tuple[float, int, float]] | None = None,
    grad_r: list[float] | None = None,
    full: bool = False,
    split_equator: bool = False,
) -> Sphere2DBlockMesh:
    """
    Build a 2D axisymmetric spherical shell (TRISO-style) with concentric
    layers. The mesh lies in the x-z plane, the wedge is about the z axis and
    its normal is the y axis, so that the solver drops exactly the y
    displacement. Do not rotate the mesh: a wedge whose axis or normal is not
    along a coordinate axis gives wrong or unstable mechanics.

    Parameters
    ----------
    wedge_angle : float
        Wedge opening angle in degrees (default 0.25).
    scale : float
        Global scale factor for the mesh (e.g. 1e-6 to input radii in μm).
    inner_radius : float
        Inner radius of the first layer (> 0; a solid sphere has no 2D wedge
        mesh, use ``sphere_octant``).
    layers : list of (name, outer_radius, nr_radial)
        Ordered innermost → outermost, as in ``sphere_1d``.
    n_phi : int
        Cells along the meridian from the equator to the pole (default 90),
        ignored when ``phi_blocks`` is given.
    grad_phi : float
        Last/first cell size from the equator to the pole (default 1).
    phi_blocks : list of (phi_end, n, grading) or None
        Meridian blocks from the equator (latitude 0) to the pole: end
        latitude in degrees (the last must be 90), cells, last/first cell size.
        E.g. ``[(15, 40, 10), (90, 30, 1)]`` refines towards the equator.
    grad_r : list of float or None
        Last/first radial cell size per layer (default 1 for all).
    full : bool
        False (default): equator to pole, the equator (z = 0) is a symmetry
        plane. True: whole meridian from pole to pole, the blocks mirrored
        about the equator.
    split_equator : bool
        Half model only: one equator patch per layer (``<name>Equator``)
        instead of a single ``equator`` patch, e.g. to put a crack in one
        layer (default False).

    Returns
    -------
    Sphere2DBlockMesh
        BlockMesh with ``front`` and ``back`` (wedge), ``inner`` and ``outer``
        patches, and the equator patch(es) when ``full`` is False. Cells on
        the z axis are collapsed (prisms), as usual for a wedge.
    """
    if not layers:
        raise ValueError("At least one layer must be provided.")
    if inner_radius <= 0.0:
        raise ValueError("inner_radius must be > 0 (use sphere_octant for a solid sphere).")
    if not 0.0 < wedge_angle < 180.0:
        raise ValueError("wedge_angle must be between 0 and 180 degrees.")
    names = [name for (name, _, _) in layers]
    grad_r = grad_r or [1.0]*len(layers)
    if len(grad_r) != len(layers):
        raise ValueError("grad_r needs one value per layer.")
    if split_equator and full:
        raise ValueError("split_equator needs full=False (no equator patch in a full meridian).")

    phi_blocks = phi_blocks or [(90.0, n_phi, grad_phi)]
    if abs(phi_blocks[-1][0] - 90.0) > 1e-9:
        raise ValueError("The last of phi_blocks must end at 90 degrees.")

    # Meridian blocks (start, end latitude in rad, cells, expansion along phi)
    blocks_phi = []
    phi0 = 0.0
    for (phi_end, n, grad) in phi_blocks:
        if phi_end <= phi0:
            raise ValueError("phi_blocks must have increasing end latitudes.")
        blocks_phi.append((math.radians(phi0), math.radians(phi_end), n, grad))
        phi0 = phi_end
    if full:
        south = [(-p1, -p0, n, 1.0/g) for (p0, p1, n, g) in reversed(blocks_phi)]
        blocks_phi = south + blocks_phi

    bm = Sphere2DBlockMesh(
        wedge_angle=wedge_angle,
        scale=scale,
        inner_radius=inner_radius,
        layers=layers,
        full=full,
    )
    bm.isMergeCoincidentPoints = True

    b = math.radians(wedge_angle/2)

    def point(R, phi, side):
        """Point at radius R and latitude phi on wedge side +1 or -1."""
        x, z = R*math.cos(phi), R*math.sin(phi)
        if abs(abs(phi) - math.pi/2) < 1e-12:
            x = 0.0  # pole: on the axis, shared by both sides
        return mesh.Point(x*math.cos(b), side*x*math.sin(b), z)

    radii = [inner_radius] + [r for (_, r, _) in layers]
    for i in range(len(layers)):
        if radii[i + 1] <= radii[i]:
            raise ValueError("Layer outer radii must increase.")

    front = mesh.Face(name="front", boundaryType="wedge")
    back = mesh.Face(name="back", boundaryType="wedge")
    inner = mesh.Face(name="inner", boundaryType="patch")
    outer = mesh.Face(name="outer", boundaryType="patch")
    equator = {
        name: mesh.Face(name=(name + "Equator") if split_equator else "equator",
                        boundaryType="patch")
        for name in names
    }

    for L, (name, _, nr) in enumerate(layers):
        Ri, Ro = radii[L], radii[L + 1]
        for k, (p0, p1, n, grad) in enumerate(blocks_phi):
            # x1 radial, x2 along the meridian, x3 from side +1 to side -1
            block = bm.create_block(
                name,
                [
                    point(Ri, p0, 1), point(Ro, p0, 1), point(Ro, p1, 1), point(Ri, p1, 1),
                    point(Ri, p0, -1), point(Ro, p0, -1), point(Ro, p1, -1), point(Ri, p1, -1),
                ],
                nx=nr, ny=n, nz=1, gradx=grad_r[L], grady=grad,
            )

            # Meridian arcs on both sides
            pm = 0.5*(p0 + p1)
            for (i, j, R, side) in ((0, 3, Ri, 1), (1, 2, Ro, 1), (4, 7, Ri, -1), (5, 6, Ro, -1)):
                m = point(R, pm, side)
                block.add_edge_arc(i, j, x=m.x, y=m.y, z=m.z)

            back.add_sub_face(block.bottomFace())
            front.add_sub_face(block.topFace())
            if L == 0:
                inner.add_sub_face(block.leftFace())
            if L == len(layers) - 1:
                outer.add_sub_face(block.rightFace())
            if k == 0 and not full:
                equator[name].add_sub_face(block.frontFace())

    bm.add_boundary(front)
    bm.add_boundary(back)
    bm.add_boundary(inner)
    bm.add_boundary(outer)
    if not full:
        if split_equator:
            for name in names:
                bm.add_boundary(equator[name])
        else:
            for name in names[1:]:
                for sub_face in equator[name].faces:
                    equator[names[0]].add_sub_face(sub_face)
            bm.add_boundary(equator[names[0]])

    return bm
