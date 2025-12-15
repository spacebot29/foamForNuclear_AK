import foamForNuclear.mesh as mesh

def build_mesh():
    thMesh = mesh.BlockMesh(region="fluidRegion")

    lowBlock = thMesh.createCube("low", 0, 0, 0, 0.1, 0.01, 0.5, nz=10)
    midBlock = thMesh.extrudeTop([lowBlock], "mid", dz=1, nz=20)
    topBlock = thMesh.extrudeTop([midBlock], "top", dz=0.5, nz=10)

    outlet = mesh.Face("outlet", boundaryType="wall")
    outlet.addSubFace(topBlock.topFace())

    inlet = mesh.Face("inlet", boundaryType="wall")
    inlet.addSubFace(lowBlock.bottomFace())

    walls = mesh.Face("walls", boundaryType="empty")
    for block in [lowBlock, midBlock, topBlock]:
        walls.addSubFace(block.leftFace())
        walls.addSubFace(block.rightFace())
        walls.addSubFace(block.frontFace())
        walls.addSubFace(block.backFace())

    thMesh.addBoundary(outlet)
    thMesh.addBoundary(inlet)
    thMesh.addBoundary(walls)

    return thMesh