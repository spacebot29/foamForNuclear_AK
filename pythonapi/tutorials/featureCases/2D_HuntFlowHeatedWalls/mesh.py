"""
Meshes of the 2D Hunt flow with heated walls: the duct of 2D_HuntFlow (fluid
region), whose Hartmann walls are the interfaces with two wall regions on the
same wall mesh: two walls of thickness tw, one cell across, with faces
matching those of the fluid, in the cell zones `heatedWall` (top) and
`cooledWall` (bottom). The vertices, blocks and patches are those of the
blockMeshDict files of tutorials/featureCases/2D_HuntFlowHeatedWalls, so the
meshes are the same.
"""
from foamForNuclear import mesh

A = 0.0125          # half-width of the duct [m]
TW = 0.00025        # wall thickness [m] (tw/a = 0.02)
DZ = 0.01           # length along the flow (one cell) [m]
N = 40              # cells per half-width, along x and y
NW = 1              # cells across the wall
GRADING = 0.001     # last/first cell size from the centre to the walls
GRADING_INV = 1000  # 1/GRADING, for the wall blocks that run toward the centre

FLUID = "fluidRegion"
WALL_TM = "wallTM"  # thermal wall region (OFFBEAT)
WALL_E = "wallE"    # electrical wall region (electricalConduction)


def build_fluid_mesh(region: str = FLUID, wallRegion: str = WALL_TM) -> mesh.BlockMesh:
    """
    The duct of 2D_HuntFlow, with the patches `inlet`, `outlet` (cyclic),
    `vertical_walls` (the side walls, x = +-a) and the Hartmann walls,
    `<region>_to_heatedWall` (y = a) and `<region>_to_cooledWall` (y = -a):
    mappedWall patches coupled to the thermal wall region `wallRegion`.
    """
    fluid_mesh = mesh.BlockMesh(region=region)

    xy = [
        (0, 0), (A, 0), (A, A), (0, A), (-A, A),
        (-A, 0), (-A, -A), (0, -A), (A, -A),
    ]
    p = [mesh.Point(x, y, 0.0) for x, y in xy] + [mesh.Point(x, y, DZ) for x, y in xy]

    for corners in [
        (0, 1, 2, 3, 9, 10, 11, 12),
        (0, 3, 4, 5, 9, 12, 13, 14),
        (0, 5, 6, 7, 9, 14, 15, 16),
        (0, 7, 8, 1, 9, 16, 17, 10),
    ]:
        fluid_mesh.create_block(
            "", [p[i] for i in corners], N, N, 1,
            gradx=GRADING, grady=GRADING, gradz=1)

    def face(name, boundaryType, quads, extraParameters=None):
        f = mesh.Face(name, boundaryType=boundaryType, extraParameters=extraParameters)
        for quad in quads:
            f.add_sub_face([p[i] for i in quad])
        fluid_mesh.add_boundary(f)

    face("inlet", "cyclic",
         [(0, 1, 2, 3), (0, 3, 4, 5), (0, 5, 6, 7), (0, 7, 8, 1)],
         {"neighbourPatch": "outlet"})
    face("outlet", "cyclic",
         [(9, 10, 11, 12), (9, 12, 13, 14), (9, 14, 15, 16), (9, 16, 17, 10)],
         {"neighbourPatch": "inlet"})
    # Side walls, x = +-a (parallel to B0)
    face("vertical_walls", "wall",
         [(1, 2, 11, 10), (8, 1, 10, 17), (5, 4, 13, 14), (6, 5, 14, 15)])
    # Hartmann walls (normal to B0): interfaces with the wall regions, mapped
    # to the thermal wall region (the potential samples the electrical one)
    for wall, quads in [
        ("heatedWall", [(2, 3, 12, 11), (3, 4, 13, 12)]),   # y = a
        ("cooledWall", [(8, 7, 16, 17), (7, 6, 15, 16)]),   # y = -a
    ]:
        face(f"{region}_to_{wall}", "mappedWall", quads,
             {"sampleMode": "nearestPatchFace",
              "sampleRegion": wallRegion,
              "samplePatch": f"{wall}_to_{region}"})

    return fluid_mesh


def build_wall_mesh(region: str, fluidRegion: str = FLUID) -> mesh.BlockMesh:
    """
    The two Hartmann walls, for |x| < a: the heated wall on top (y = a ... a +
    tw, cell zone `heatedWall`) and the cooled wall at the bottom (y = -a - tw
    ... -a, cell zone `cooledWall`); one cell across and 2-D (empty front and
    back). Patches: `heatedWall_to_<fluidRegion>` and
    `cooledWall_to_<fluidRegion>` (the interfaces, mappedWall patches),
    `heatedWall_outer` (y = a + tw), `cooledWall_outer` (y = -a - tw), `ends`
    (x = +-a) and `frontAndBack`. The thermal and the electrical wall regions
    have this mesh.
    """
    wall_mesh = mesh.BlockMesh(region=region)

    yo = A + TW
    xyz = [
        # heated wall (top)
        (-A, A, 0.0), (0, A, 0.0), (A, A, 0.0),
        (-A, yo, 0.0), (0, yo, 0.0), (A, yo, 0.0),
        (-A, A, DZ), (0, A, DZ), (A, A, DZ),
        (-A, yo, DZ), (0, yo, DZ), (A, yo, DZ),
        # cooled wall (bottom)
        (-A, -yo, 0.0), (0, -yo, 0.0), (A, -yo, 0.0),
        (-A, -A, 0.0), (0, -A, 0.0), (A, -A, 0.0),
        (-A, -yo, DZ), (0, -yo, DZ), (A, -yo, DZ),
        (-A, -A, DZ), (0, -A, DZ), (A, -A, DZ),
    ]
    p = [mesh.Point(x, y, z) for x, y, z in xyz]

    # Faces matching those of the fluid: the same number of cells and
    # grading along x; NW cells across the wall
    for zone, corners, gradx in [
        ("heatedWall", (0, 1, 4, 3, 6, 7, 10, 9), GRADING_INV),
        ("heatedWall", (1, 2, 5, 4, 7, 8, 11, 10), GRADING),
        ("cooledWall", (12, 13, 16, 15, 18, 19, 22, 21), GRADING_INV),
        ("cooledWall", (13, 14, 17, 16, 19, 20, 23, 22), GRADING),
    ]:
        wall_mesh.create_block(
            zone, [p[i] for i in corners], N, NW, 1,
            gradx=gradx, grady=1, gradz=1)

    def face(name, boundaryType, quads, extraParameters=None):
        f = mesh.Face(name, boundaryType=boundaryType, extraParameters=extraParameters)
        for quad in quads:
            f.add_sub_face([p[i] for i in quad])
        wall_mesh.add_boundary(f)

    # Interfaces with the fluid, y = a and y = -a
    for wall, quads in [
        ("heatedWall", [(0, 1, 7, 6), (1, 2, 8, 7)]),
        ("cooledWall", [(15, 21, 22, 16), (16, 22, 23, 17)]),
    ]:
        face(f"{wall}_to_{fluidRegion}", "mappedWall", quads,
             {"sampleMode": "nearestPatchFace",
              "sampleRegion": fluidRegion,
              "samplePatch": f"{fluidRegion}_to_{wall}"})
    # Outer surfaces: y = a + tw (heated wall), y = -a - tw (cooled wall)
    face("heatedWall_outer", "wall", [(3, 9, 10, 4), (4, 10, 11, 5)])
    face("cooledWall_outer", "wall", [(12, 13, 19, 18), (13, 14, 20, 19)])
    # Ends of the walls at the side walls of the duct, x = +-a
    face("ends", "wall",
         [(0, 6, 9, 3), (2, 5, 11, 8), (12, 18, 21, 15), (14, 17, 23, 20)])
    face("frontAndBack", "empty",
         [(0, 3, 4, 1), (1, 4, 5, 2), (12, 15, 16, 13), (13, 16, 17, 14),
          (6, 7, 10, 9), (7, 8, 11, 10), (18, 19, 22, 21), (19, 20, 23, 22)])

    return wall_mesh


def build_mesh():
    """The three meshes: (fluid, thermal wall, electrical wall)."""
    return build_fluid_mesh(), build_wall_mesh(WALL_TM), build_wall_mesh(WALL_E)
