#==============================================================================*
# Imports

from __future__ import annotations
import foamForNuclear.mesh as mesh

def rod_1d(
    *,
    scale: float = 1.0,
    wedge_angle: float = 0.5,
    fuel_length: float,
    fuel_ri: float,
    fuel_ro: float,
    clad_ri: float,
    clad_ro: float,
    plenum_length: float = 0.0,
    fuel_name: str = "fuel",
    clad_name: str = "cladding",
    offset: float = 0.0,
    fuel_nr: int,
    clad_nr: int,
    slices: int,
    neighbour_region: str = "region0",
) -> mesh.BlockMesh:
    """
    Build a 1D wedge rod mesh with fuel + cladding and an optional top plenum extrusion.

    Parameters
    ----------
    scale : float
        Global mesh scale factor.
    wedge_angle : float
        Wedge angle (radians or your code’s expected unit).
    fuel_length : float
        Axial length of the fuel block.
    fuel_ri, fuel_ro : float
        Fuel inner/outer radii.
    clad_ri, clad_ro : float
        Cladding inner/outer radii.
    plenum_length : float
        Extra axial length to extrude at the top of the cladding (0 ⇒ no plenum).
    fuel_name : str
        Region/name used when creating the fuel wedge.
    clad_name : str
        Region/name used when extruding the cladding top.
    offset : float
        Axial offset for the wedge origin (passed through to createWedge).
    fuel_nr, clad_nr : int
        Radial cell counts for fuel/clad wedges.
    slices : int
        Axial cell count for each wedge (z-direction).
    neighbour_region : str
        Value written in the region-coupled BCs for the neighbourRegion key.

    Returns
    -------
    mesh.BlockMesh
        The assembled mesh object with boundaries added.
    """
    # Validations
    if not (fuel_ri >= 0 and clad_ri >= 0 and fuel_ro > fuel_ri and clad_ro > clad_ri):
        raise ValueError("Radii must satisfy: ri >= 0 and ro > ri for both fuel and cladding.")
    if fuel_length <= 0:
        raise ValueError("fuel_length must be > 0.")
    if plenum_length < 0:
        raise ValueError("plenum_length cannot be negative.")
    if fuel_nr <= 0 or clad_nr <= 0 or slices <= 0:
        raise ValueError("fuel_nr, clad_nr, and slices must be positive integers.")

    # mesh + primary blocks
    fuel_mesh = mesh.BlockMesh(scale=scale)

    fuel_block = fuel_mesh.createWedge(
        fuel_name,
        fuel_ri,
        fuel_ro,
        offset,
        fuel_length,
        wedgeAngle=wedge_angle,
        nr=fuel_nr,
        nz=slices,
    )

    clad_block = fuel_mesh.createWedge(
        clad_name,
        clad_ri,
        clad_ro,
        offset,
        fuel_length,
        wedgeAngle=wedge_angle,
        nr=clad_nr,
        nz=slices,
    )

    # optional plenum on top of cladding
    if plenum_length > 0:
        clad_block_top = fuel_mesh.extrudeTop([clad_block], clad_name, dz=plenum_length, nz=1)
    else:
        clad_block_top = None

    # boundaries: wedges (front/back)
    bc_fuel_front = mesh.Face(name="fuelFront", boundaryType="wedge")
    bc_fuel_front.addSubFace(fuel_block.frontFace())

    bc_fuel_back = mesh.Face(name="fuelBack", boundaryType="wedge")
    bc_fuel_back.addSubFace(fuel_block.backFace())

    bc_clad_front = mesh.Face(name="cladFront", boundaryType="wedge")
    bc_clad_front.addSubFace(clad_block.frontFace())
    if clad_block_top is not None:
        bc_clad_front.addSubFace(clad_block_top.frontFace())

    bc_clad_back = mesh.Face(name="cladBack", boundaryType="wedge")
    bc_clad_back.addSubFace(clad_block.backFace())
    if clad_block_top is not None:
        bc_clad_back.addSubFace(clad_block_top.backFace())

    # region-coupled interface (fuel outer <--> clad inner)
    bc_fuel_outer = mesh.Face(
        name="fuelOuter",
        boundaryType="regionCoupledOFFBEAT",
        extraParameters={
            "neighbourPatch": "cladInner",
            "neighbourRegion": neighbour_region,
            "owner": "true",
            "updateAMI": "false",
        },
    )
    bc_fuel_outer.addSubFace(fuel_block.rightFace())

    bc_clad_inner = mesh.Face(
        name="cladInner",
        boundaryType="regionCoupledOFFBEAT",
        extraParameters={
            "neighbourPatch": "fuelOuter",
            "neighbourRegion": neighbour_region,
            "owner": "false",
            "updateAMI": "false",
        },
    )
    bc_clad_inner.addSubFace(clad_block.leftFace())
    if clad_block_top is not None:
        bc_clad_inner.addSubFace(clad_block_top.leftFace())

    # ---- external cladding outer wall ----
    bc_clad_outer = mesh.Face(name="cladOuter")
    bc_clad_outer.addSubFace(clad_block.rightFace())
    if clad_block_top is not None:
        bc_clad_outer.addSubFace(clad_block_top.rightFace())

    # ---- empty caps (top/bottom) ----
    cap_faces = [
        ("fuelBottom", fuel_block.bottomFace()),
        ("fuelTop", fuel_block.topFace()),
        ("cladBottom", clad_block.bottomFace()),
        ("cladTop", clad_block_top.topFace() if clad_block_top is not None else clad_block.topFace()),
    ]
    for bc_name, subface in cap_faces:
        bc_empty = mesh.Face(name=bc_name, boundaryType="empty")
        bc_empty.addSubFace(subface)
        fuel_mesh.addBoundary(bc_empty)

    # ---- register the rest ----
    for face in (
        bc_fuel_outer,
        bc_clad_inner,
        bc_clad_outer,
        bc_fuel_front,
        bc_fuel_back,
        bc_clad_front,
        bc_clad_back,
    ):
        fuel_mesh.addBoundary(face)

    return fuel_mesh
