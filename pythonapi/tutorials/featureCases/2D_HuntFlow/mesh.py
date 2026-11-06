"""
Mesh of the 2D Hunt flow: a square duct of half-width a, one cell along the
flow (z), periodic. Four blocks, one per quadrant of the cross section, graded
toward the walls. The vertices, blocks and patches are those of
tutorials/featureCases/2D_HuntFlow/system/fluidRegion/blockMeshDict, so the
mesh is the same.
"""
from foamForNuclear import mesh

A = 0.0125          # half-width of the duct [m]
DZ = 0.01           # length along the flow (one cell) [m]
N = 40              # cells per half-width, along x and y
GRADING = 0.001     # last/first cell size from the centre to the walls: about
                    # 4 cells in the Hartmann layer (a/Ha = 12.5 um) and 20 in
                    # the side layer (a/sqrt(Ha) = 0.4 mm)


def build_mesh(region: str = "fluidRegion") -> mesh.BlockMesh:
    """
    Return the BlockMesh of the duct, with the patches:

    - `inlet`, `outlet`: cyclic (periodic along z);
    - `vertical_walls`: the side walls, x = +-a (parallel to B0);
    - `horizontal_walls`: the Hartmann walls, y = +-a (normal to B0).
    """
    fluid_mesh = mesh.BlockMesh(region=region)

    # Vertices: 0-8 at z = 0, 9-17 at z = DZ (numbering of the blockMeshDict)
    xy = [
        (0, 0), (A, 0), (A, A), (0, A), (-A, A),
        (-A, 0), (-A, -A), (0, -A), (A, -A),
    ]
    p = [mesh.Point(x, y, 0.0) for x, y in xy] + [mesh.Point(x, y, DZ) for x, y in xy]

    # One block per quadrant; each block's first axis runs from the centre
    # outward, so the grading toward the walls is the same in all four.
    # Without a name, a block makes no cellZone.
    for corners, (n1, n2) in [
        ((0, 1, 2, 3, 9, 10, 11, 12), (N, N)),
        ((0, 3, 4, 5, 9, 12, 13, 14), (N, N)),
        ((0, 5, 6, 7, 9, 14, 15, 16), (N, N)),
        ((0, 7, 8, 1, 9, 16, 17, 10), (N, N)),
    ]:
        fluid_mesh.create_block(
            "", [p[i] for i in corners], n1, n2, 1,
            gradx=GRADING, grady=GRADING, gradz=1)

    def face(name, boundaryType, quads, extraParameters=None):
        f = mesh.Face(name, boundaryType=boundaryType, extraParameters=extraParameters)
        for quad in quads:
            f.add_sub_face([p[i] for i in quad])
        fluid_mesh.add_boundary(f)
        return f

    # Periodic along the flow (fully developed flow)
    face("inlet", "cyclic",
         [(0, 1, 2, 3), (0, 3, 4, 5), (0, 5, 6, 7), (0, 7, 8, 1)],
         {"neighbourPatch": "outlet"})
    face("outlet", "cyclic",
         [(9, 10, 11, 12), (9, 12, 13, 14), (9, 14, 15, 16), (9, 16, 17, 10)],
         {"neighbourPatch": "inlet"})
    # Side walls, x = +-a (parallel to B0)
    face("vertical_walls", "wall",
         [(1, 2, 11, 10), (8, 1, 10, 17), (5, 4, 13, 14), (6, 5, 14, 15)])
    # Hartmann walls, y = +-a (normal to B0)
    face("horizontal_walls", "wall",
         [(2, 3, 12, 11), (3, 4, 13, 12), (8, 7, 16, 17), (7, 6, 15, 16)])

    return fluid_mesh
