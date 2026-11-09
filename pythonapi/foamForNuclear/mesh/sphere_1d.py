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
    gaps: list[tuple[str, str]] | None = None,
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
    gaps : list of (inner_layer, outer_layer) or None
        Interfaces modelled as a gap of zero width, given as a pair of
        neighbouring layers, e.g. ``[("Buffer", "IPyC")]``. The two surfaces are
        not merged: they become a ``regionCoupledOFFBEAT`` patch pair named
        after the layers (lower case): ``<inner_layer>Outer`` (AMI owner) and
        ``<outer_layer>Inner``, here ``bufferOuter`` and ``ipycInner``. The
        patch names are printed when the mesh is built.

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
    for (inner, outer) in gaps:
        if inner not in names[:-1] or names[names.index(inner) + 1] != outer:
            raise ValueError(
                f"Gap ('{inner}', '{outer}') must be a pair of neighbouring "
                f"layers, innermost first; layers are {names}."
            )
    gapLayers = [inner for (inner, _) in gaps]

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
        r_in = r_out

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
    for (inner, outer) in gaps:
        inner_patch = f"{inner.lower()}Outer"
        outer_patch = f"{outer.lower()}Inner"
        print(f"sphere_1d gap {inner}/{outer}: patches {inner_patch} "
              f"(owner), {outer_patch}")
        i = names.index(inner)
        for (patch_name, nbr_name, owner, sub_face) in [
            (inner_patch, outer_patch, "true", blocks[i].rightFace()),
            (outer_patch, inner_patch, "false", blocks[i + 1].leftFace()),
        ]:
            bc_gap = mesh.Face(
                name=patch_name,
                boundaryType="regionCoupledOFFBEAT",
                extraParameters={
                    "neighbourPatch": nbr_name,
                    "neighbourRegion": "region0",
                    "owner": owner,
                    "updateAMI": "false",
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
