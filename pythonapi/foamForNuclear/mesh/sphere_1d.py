from __future__ import annotations

from typing import Optional
import attrs
import foamForNuclear.mesh as mesh


@attrs.define(init=False, slots=False, kw_only=True)
class Sphere1DBlockMesh(mesh.BlockMesh):
    """
    BlockMesh for a 1D spherical TRISO-style geometry with concentric layers.

    Attributes
    ----------
    wedge_angle : float
        Wedge opening angle in degrees.
    inner_radius : float
        Inner radius of the innermost modeled layer.
    layers : list of (str, float, int)
        Layer definitions: (zone_name, outer_radius, nr_radial).
    """
    wedge_angle: float = 0.25
    inner_radius: float = 0.0
    layers: list

    def __init__(
        self,
        *,
        wedge_angle: float = 0.25,
        scale: float = 1.0,
        inner_radius: float = 0.0,
        layers: list,
    ):
        super().__init__(scale=scale)
        self.wedge_angle = wedge_angle
        self.inner_radius = inner_radius
        self.layers = layers


def sphere_1d(
    *,
    wedge_angle: float = 0.25,
    scale: float = 1.0,
    inner_radius: float = 0.0,
    layers: list[tuple[str, float, int]],
    sample_region: str | None = None,
    gaps: list[tuple[str, str, str]] | None = None,
    gap_width: float = 0.0,
    neighbour_region: str = "region0",
    updateAMI: bool = False,
) -> Sphere1DBlockMesh:
    """
    Build a 1D spherical (TRISO-style) mesh with concentric layers.

    Parameters
    ----------
    wedge_angle : float
        Wedge opening angle in degrees (default 0.25).
    scale : float
        Global scale factor for the mesh (e.g. 1e-6 to input radii in μm).
    inner_radius : float
        Inner radius of the first layer. If > 0, an ``inner`` patch is created.
        If 0, no inner patch (solid sphere starting at origin).
    layers : list of (name, outer_radius, nr_radial)
        Ordered innermost → outermost. Each tuple:

        - ``name``: cell zone / material name (e.g. ``"SiC"``, ``"IPyC"``).
        - ``outer_radius``: outer boundary of this layer (in scale units).
        - ``nr_radial``: number of radial cells in this layer.
    sample_region : str or None
        When set, the outer patch is created as ``mappedPatch`` sampling from
        ``sample_region`` in ``nearestCell`` mode.  Required for
        ``mappedFixedValue`` BCs (e.g. to read T from a macro compact mesh).
        When ``None`` (default), the outer patch is a plain ``patch``.
    gaps : list of (layer, inner_patch, outer_patch) or None
        Interfaces modelled as a gap, e.g.
        ``[("Buffer", "bufferOuter", "ipycInner")]``. The outer surface of
        ``layer`` becomes ``inner_patch`` (AMI owner) and the inner surface of
        the next layer becomes ``outer_patch``, both ``regionCoupledOFFBEAT``.
        The two surfaces are not merged, also for a zero gap.
    gap_width : float
        As-fabricated radial gap width (scale units), added between ``layer``
        and the next layer for every gap (default 0). The outer radii in
        ``layers`` are absolute, so they must already include it.
    neighbour_region : str
        Value of ``neighbourRegion`` in the gap patches (default ``region0``).
    updateAMI : bool
        Value of ``updateAMI`` in the gap patches (default ``False``).

    Returns
    -------
    Sphere1DBlockMesh
        BlockMesh with ``front``, ``back``, ``top``, ``bottom`` (wedge) patches,
        an ``inner`` patch (only when ``inner_radius > 0``), an ``outer``
        patch at the outermost surface, and one regionCoupled patch pair per gap.
    """
    if not layers:
        raise ValueError("At least one layer must be provided.")

    names = [name for (name, _, _) in layers]
    gaps = gaps or []
    for (name, _, _) in gaps:
        if name not in names[:-1]:
            raise ValueError(
                f"Gap layer '{name}' must be one of {names[:-1]} "
                "(a gap needs a layer outside it)."
            )
    if gap_width < 0.0:
        raise ValueError("gap_width cannot be negative.")
    gapLayers = [name for (name, _, _) in gaps]

    bm = Sphere1DBlockMesh(
        wedge_angle=wedge_angle,
        scale=scale,
        inner_radius=inner_radius,
        layers=layers,
    )
    bm.isMergeCoincidentPoints = True

    blocks = []
    r_in = inner_radius
    isDetached = False
    for (name, r_out, nr) in layers:
        block = bm.create_sphere_1D(
            name=name,
            innerRadius=r_in,
            outerRadius=r_out,
            opening=wedge_angle,
            nr=nr,
            isDetachedInner=isDetached,
        )
        blocks.append(block)
        isDetached = name in gapLayers
        r_in = r_out + (gap_width if isDetached else 0.0)

    # 4 wedge boundary patches (matching sphereMaker.py patch names)
    for patch_name, method in [
        ("front",  "frontFace"),
        ("back",   "backFace"),
        ("top",    "topFace"),
        ("bottom", "bottomFace"),
    ]:
        bc = mesh.Face(name=patch_name, boundaryType="wedge")
        for block in blocks:
            bc.add_sub_face(getattr(block, method)())
        bm.add_boundary(bc)

    # Inner patch (only when the inner surface is exposed)
    if inner_radius > 0.0:
        bc_inner = mesh.Face(name="inner", boundaryType="patch")
        bc_inner.add_sub_face(blocks[0].leftFace())
        bm.add_boundary(bc_inner)

    # Gap patches (regionCoupled pair, inner side is the AMI owner)
    update_ami_str = "true" if updateAMI else "false"
    for (name, inner_patch, outer_patch) in gaps:
        i = names.index(name)
        for (patch_name, nbr_name, owner, sub_face) in [
            (inner_patch, outer_patch, "true", blocks[i].rightFace()),
            (outer_patch, inner_patch, "false", blocks[i + 1].leftFace()),
        ]:
            bc_gap = mesh.Face(
                name=patch_name,
                boundaryType="regionCoupledOFFBEAT",
                extraParameters={
                    "neighbourPatch": nbr_name,
                    "neighbourRegion": neighbour_region,
                    "owner": owner,
                    "updateAMI": update_ami_str,
                },
            )
            bc_gap.add_sub_face(sub_face)
            bm.add_boundary(bc_gap)

    # Outer patch (outermost surface)
    if sample_region is not None:
        bc_outer = mesh.Face(
            name="outer",
            boundaryType="mappedPatch",
            inGroups=["mappedPatch"],
            extraParameters={
                "sampleMode":   "nearestCell",
                "sampleRegion": sample_region,
                "offsetMode":   "uniform",
                "offset":       "(0 0 0)",
            },
        )
    else:
        bc_outer = mesh.Face(name="outer", boundaryType="patch")
    bc_outer.add_sub_face(blocks[-1].rightFace())
    bm.add_boundary(bc_outer)

    return bm
