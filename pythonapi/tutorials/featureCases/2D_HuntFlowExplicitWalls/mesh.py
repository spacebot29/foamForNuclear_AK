"""
Meshes of the 2D Hunt flow with explicit Hartmann walls: the duct of
2D_HuntFlow (fluid region), whose Hartmann walls are the interface with a
wall region: two walls of thickness tw, one cell across, with faces matching
those of the fluid. The vertices, blocks and patches are those of the
blockMeshDict files of tutorials/featureCases/2D_HuntFlowExplicitWalls, so the
meshes are the same.
"""
from foamForNuclear import mesh

A = 0.0125          # half-width of the duct [m]
TW = 0.00025        # wall thickness [m] (tw/a = 0.02)
DZ = 0.01           # length along the flow (one cell) [m]
N = 40              # cells per half-width, along x and y
GRADING = 0.001     # last/first cell size from the centre to the walls
GRADING_INV = 1000  # 1/GRADING, for the wall blocks that run toward the centre


def build_fluid_mesh(region: str = "fluidRegion", wallRegion: str = "wallRegion") -> mesh.BlockMesh:
    """
    The duct of 2D_HuntFlow, with the patches `inlet`, `outlet` (cyclic),
    `vertical_walls` (the side walls, x = +-a) and
    `<region>_to_<wallRegion>`, the Hartmann walls (y = +-a), a mappedWall
    coupled to the wall region.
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
    # Hartmann walls, y = +-a (normal to B0): interface with the wall region
    face(f"{region}_to_{wallRegion}", "mappedWall",
         [(2, 3, 12, 11), (3, 4, 13, 12), (8, 7, 16, 17), (7, 6, 15, 16)],
         {"sampleMode": "nearestPatchFace",
          "sampleRegion": wallRegion,
          "samplePatch": f"{wallRegion}_to_{region}"})

    return fluid_mesh


def build_wall_mesh(region: str = "wallRegion", fluidRegion: str = "fluidRegion") -> mesh.BlockMesh:
    """
    The two Hartmann walls, on top (y = a ... a + tw) and at the bottom
    (y = -a - tw ... -a), for |x| < a; one cell across and 2-D (empty front
    and back). Patches: `<region>_to_<fluidRegion>` (the interface, a
    mappedWall), `outer` (y = +-(a + tw)), `ends` (x = +-a) and
    `frontAndBack`.
    """
    wall_mesh = mesh.BlockMesh(region=region)

    yo = A + TW
    xyz = [
        # top wall
        (-A, A, 0.0), (0, A, 0.0), (A, A, 0.0),
        (-A, yo, 0.0), (0, yo, 0.0), (A, yo, 0.0),
        (-A, A, DZ), (0, A, DZ), (A, A, DZ),
        (-A, yo, DZ), (0, yo, DZ), (A, yo, DZ),
        # bottom wall
        (-A, -yo, 0.0), (0, -yo, 0.0), (A, -yo, 0.0),
        (-A, -A, 0.0), (0, -A, 0.0), (A, -A, 0.0),
        (-A, -yo, DZ), (0, -yo, DZ), (A, -yo, DZ),
        (-A, -A, DZ), (0, -A, DZ), (A, -A, DZ),
    ]
    p = [mesh.Point(x, y, z) for x, y, z in xyz]

    # Faces matching those of the fluid: the same number of cells and
    # grading along x; one cell across the wall
    for corners, gradx in [
        ((0, 1, 4, 3, 6, 7, 10, 9), GRADING_INV),
        ((1, 2, 5, 4, 7, 8, 11, 10), GRADING),
        ((12, 13, 16, 15, 18, 19, 22, 21), GRADING_INV),
        ((13, 14, 17, 16, 19, 20, 23, 22), GRADING),
    ]:
        wall_mesh.create_block(
            "", [p[i] for i in corners], N, 1, 1,
            gradx=gradx, grady=1, gradz=1)

    def face(name, boundaryType, quads, extraParameters=None):
        f = mesh.Face(name, boundaryType=boundaryType, extraParameters=extraParameters)
        for quad in quads:
            f.add_sub_face([p[i] for i in quad])
        wall_mesh.add_boundary(f)

    # Interface with the fluid, y = +-a
    face(f"{region}_to_{fluidRegion}", "mappedWall",
         [(0, 1, 7, 6), (1, 2, 8, 7), (15, 21, 22, 16), (16, 22, 23, 17)],
         {"sampleMode": "nearestPatchFace",
          "sampleRegion": fluidRegion,
          "samplePatch": f"{fluidRegion}_to_{region}"})
    # Outer surfaces, y = +-(a + tw)
    face("outer", "wall",
         [(3, 9, 10, 4), (4, 10, 11, 5), (12, 13, 19, 18), (13, 14, 20, 19)])
    # Ends of the walls at the side walls of the duct, x = +-a
    face("ends", "wall",
         [(0, 6, 9, 3), (2, 5, 11, 8), (12, 18, 21, 15), (14, 17, 23, 20)])
    face("frontAndBack", "empty",
         [(0, 3, 4, 1), (1, 4, 5, 2), (12, 15, 16, 13), (13, 16, 17, 14),
          (6, 7, 10, 9), (7, 8, 11, 10), (18, 19, 22, 21), (19, 20, 23, 22)])

    return wall_mesh


def build_mesh():
    """Both meshes: (fluid, wall)."""
    return build_fluid_mesh(), build_wall_mesh()
