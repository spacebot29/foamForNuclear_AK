import json
import numpy as np
import tqdm

from foamForNuclear.checkvalue import check_positive, check_type, check_value

from .mesh import Mesh, _LATTICE_TYPES
from foamForNuclear.openfoamFile import OpenFOAMFile
from foamForNuclear.common import *
import math

_CYCLIC_PATCH_TRANSFORM_TYPES = {
    "unknown", "rotational", "translational", "coincidentFullMatch", "noOrdering"
}
_EDGE_TYPES = {"arc", "polyLine"}
_FACE_NAME_TYPES = {'top', 'bottom', 'left', 'right', 'front', 'back'}

_SAMPLE_MODE_TYPES = {
    "nearestCell", "nearestOnlyCell", "nearestPatchFace", "nearestPatchFaceAMI",
    "nearestFace", "nearestPatchPoint"
}
_OFFSET_MODE_TYPES = {"uniform", "nonuniform", "normal"}


class Point(Vector):
    def __init__(self, x: float, y: float, z: float, isIndexed: bool=True):
        super().__init__(x=x, y=y, z=z)
        self.id: int = None
        self.isIndexed = isIndexed

    def __repr__(self):
        return((f"name {self.name} " if (self.isIndexed and self.id >= 0) else "") + f"( {self.x} {self.y} {self.z} )")

    @property
    def name(self) -> str:
        return(f"v{self.id}")

    @property
    def isIndexed(self):
        return self._isIndexed

    @isIndexed.setter
    def isIndexed(self, isIndexed) -> None:
        check_type("isIndexed", isIndexed, bool)
        self._isIndexed = isIndexed


def isEqualSubFace(face1: list[Point], face2: list[Point]) -> bool:
    n = len(face1)
    count = 0
    for p1 in face1:
        for p2 in face2:
            if (p1 == p2):
                count += 1
                break
    return(n == count)


class Edge:
    def __init__(
            self,
            edgeType: str,
            point1: Point,
            point2: Point,
        ):
        self.edgeType: str = edgeType
        self.point1: Point = point1
        self.point2: Point = point2


    @property
    def edgeType(self):
        return self._edgeType

    @edgeType.setter
    def edgeType(self, edgeType) -> None:
        check_type("edgeType", edgeType, str)
        check_value("edgeType", edgeType, _EDGE_TYPES)
        self._edgeType = edgeType

    @property
    def point1(self):
        return self._pointId1

    @point1.setter
    def point1(self, point1: Point) -> None:
        check_type("point1", point1, Point)
        self._pointId1 = point1

    @property
    def point2(self):
        return self._pointId2

    @point2.setter
    def point2(self, point2: Point) -> None:
        check_type("point2", point2, Point)
        self._pointId2 = point2



class EdgeArc(Edge):
    def __init__(self, point1: Point, point2: Point, midPoint: Vector, isOrigin: bool=False):
        super().__init__("arc", point1, point2)

        self.midPoint: Vector = midPoint
        self.isOrigin: bool = isOrigin

    def __repr__(self):
        return(f"{self.edgeType} {self.point1.name} {self.point2.name} {'origin' if self.isOrigin else ''} {self.midPoint}")

    @property
    def midPoint(self):
        return self._midPoint

    @midPoint.setter
    def midPoint(self, midPoint) -> None:
        check_type("midPoint", midPoint, Vector)
        self._midPoint = midPoint

    @property
    def isOrigin(self):
        return self._isOrigin

    @isOrigin.setter
    def isOrigin(self, isOrigin) -> None:
        check_type("isOrigin", isOrigin, bool)
        self._isOrigin = isOrigin


class EdgePolyLine(Edge):
    def __init__(self, point1: Point, point2: Point, points: list[Vector]):
        super().__init__("polyLine", point1, point2)

        self.points = points

    def __repr__(self):
        text = f"{self.edgeType} {self.point1.name} {self.point2.name}\n"
        text += tab+"(\n"
        for point in self.points:
            text += f"{2*tab}{point}\n"
        text += tab+")"
        return(text)


class Face:
    def __init__(
            self,
            name: str,
            boundaryType: str="patch",
            isPrint: bool=True,
            extraParameters: dict={},
            inGroups: list=[]
        ):
        self.name: str = name
        self.inGroups = inGroups
        self.boundaryType: str = boundaryType
        self.faces: list[list[Point]] = []
        self.isPrint = isPrint
        self.extraParameters = extraParameters
        self.toBeMerged = False

    def __repr__(self):
        txt = f"{tab}{self.name}\n"
        txt += tab+"{\n"
        txt +=f"{2*tab}type {self.boundaryType};\n"

        if (len(self.inGroups) > 0):
            txt +=f"{2*tab}inGroups ({' '.join(self.inGroups)});\n"

        for key, item in self.extraParameters.items():
            txt +=f"{2*tab}{key:15} {item};\n"

        txt += f"{2*tab}faces\n"
        txt += f"{2*tab}(\n"
        for face in self.faces:
            txt += f"{3*tab}( {' '.join([e.name for e in face])} )\n"
        txt += f"{2*tab});\n"
        txt += tab + "}"
        return(txt)

    @property
    def is_empty(self):
        return(len(self.faces) == 0)

    def add_sub_face(self, face: list[Point]) -> None:
        self.faces.append(face)

    def get_common_sub_faces(self, targetFace):
        common = []
        for facei in self.faces:
            for facej in targetFace.faces:
                if (self.isEqualSubFace(facei, facej)):
                    common.append((facei, facej))
        return(common)


class FaceCyclic(Face):
    """
    Parameters
    ----------
    transform : str
        Options: "unknown", "rotational", "translational", "coincidentFullMatch",
        "noOrdering"
    separationVector : Vector
        Only used when transform == "translational"
    """

    def __init__(
            self,
            name: str,
            neighbourPatch: str,
            transform: str,
            rotationAxis: Vector=None,
            rotationCentre: Vector=None,
            separationVector: Vector=None,
            isPrint: bool=True,
            inGroups: list=[]
        ):
        super().__init__(name, "discontinuousCyclicAMI", isPrint, {}, inGroups)

        self.neighbourPatch = neighbourPatch
        self.transform = transform
        self.rotationAxis = rotationAxis
        self.rotationCentre = rotationCentre
        self.separationVector = separationVector
        self.extraParameters['matchTolerance'] = 0.1

    @property
    def neighbourPatch(self):
        return self._neighbourPatch

    @neighbourPatch.setter
    def neighbourPatch(self, neighbourPatch) -> None:
        check_type("neighbourPatch", neighbourPatch, str)
        self._neighbourPatch = neighbourPatch
        self.extraParameters['neighbourPatch'] = neighbourPatch

    @property
    def transform(self):
        return self._transform

    @transform.setter
    def transform(self, transform) -> None:
        check_type("transform", transform, str)
        check_value("transform", transform, _CYCLIC_PATCH_TRANSFORM_TYPES)
        self._transform = transform
        self.extraParameters['transform'] = transform

    @property
    def rotationAxis(self):
        return self._rotationAxis

    @rotationAxis.setter
    def rotationAxis(self, rotationAxis) -> None:
        check_type("rotationAxis", rotationAxis, Vector, none_ok=True)
        self._rotationAxis = rotationAxis
        # Only add if rotational
        if self.transform == "rotational" and rotationAxis is not None:
            self.extraParameters['rotationAxis'] = f"{rotationAxis}"
        elif 'rotationAxis' in self.extraParameters:
            del self.extraParameters['rotationAxis']

    @property
    def rotationCentre(self):
        return self._rotationCentre

    @rotationCentre.setter
    def rotationCentre(self, rotationCentre) -> None:
        check_type("rotationCentre", rotationCentre, Vector, none_ok=True)
        self._rotationCentre = rotationCentre
        # Only add if rotational
        if self.transform == "rotational" and rotationCentre is not None:
            self.extraParameters['rotationCentre'] = f"{rotationCentre}"
        elif 'rotationCentre' in self.extraParameters:
            del self.extraParameters['rotationCentre']

    @property
    def separationVector(self):
        return self._separationVector

    @separationVector.setter
    def separationVector(self, separationVector) -> None:
        # ✅ Only meaningful for translational
        check_type("separationVector", separationVector, Vector, none_ok=True)
        self._separationVector = separationVector
        if self.transform == "translational" and separationVector is not None:
            self.extraParameters['separationVector'] = f"{separationVector}"
        elif 'separationVector' in self.extraParameters:
            del self.extraParameters['separationVector']

class FaceMappedPatch(Face):
    """
    Determines a mapping between patch face centres and mesh cell or face
    centres and processors they're on.

    Parameters
    ----------
    name : str
        Name of the patch.
    sampleRegion : str
        Name of the region to sample
    sampleMode : str
        - `nearestCell`: sample cell containing point
        - `nearestOnlyCell`: nearest sample cell (even if not containing point)
        - `nearestPatchFace`: nearest face on selected patch
        - `nearestPatchFaceAMI`: nearest face on selected patch (patches need
            not conform; uses AMI interpolation)
        - `nearestFace`: nearest boundary face on any patch
        - `nearestPatchPoint`: nearest patch point (for coupled points this
            might be any of the points so you have to guarantee the point data
            is synchronised beforehand)
    samplePatch  : str
        If sampleMode is `nearestPatchFace`: patch to find faces of
    offsetMode : str
        Default `uniform`.
        How to supply offset (w.r.t. my patch face centres):
        - `uniform`: single offset vector
        - `nonuniform`: per-face offset vector
        - `normal`: using supplied distance and face normal
    offset : Vector
        According to `offsetMode` (see above) supply one of offset, offsets or
        distance (default `Vector(0, 0, 0)`)
    coupleGroup : str
        If sampleMode is `nearestPatchFace`: specify patchgroup to find
        `samplePatch` and `sampleRegion` (if not provided)
    """
    def __init__(
            self,
            name: str,
            sampleRegion: str,
            sampleMode: str,
            samplePatch: str,
            offsetMode: str='uniform',
            offset: Vector=Vector(0, 0, 0),
            coupleGroup: str=None,
            isPrint: bool=True,
            inGroups: list=[]
        ):
        super().__init__(name, "mappedPatch", isPrint, {}, inGroups)

        self.sampleRegion = sampleRegion
        self.sampleMode = sampleMode
        self.samplePatch = samplePatch
        self.coupleGroup = coupleGroup
        self.offsetMode = offsetMode
        self.offset = offset

    @property
    def sampleRegion(self):
        return self._sampleRegion

    @sampleRegion.setter
    def sampleRegion(self, sampleRegion) -> None:
        check_type("sampleRegion", sampleRegion, str)
        self._sampleRegion = sampleRegion
        if (sampleRegion is not None):
            self.extraParameters['sampleRegion'] = sampleRegion

    @property
    def sampleMode(self):
        return self._sampleMode

    @sampleMode.setter
    def sampleMode(self, sampleMode) -> None:
        check_type("sampleMode", sampleMode, str)
        self._sampleMode = sampleMode
        if (sampleMode is not None):
            check_value("sampleMode", sampleMode, _SAMPLE_MODE_TYPES)
            self.extraParameters['sampleMode'] = sampleMode

    @property
    def samplePatch(self):
        return self._samplePatch

    @samplePatch.setter
    def samplePatch(self, samplePatch) -> None:
        check_type("samplePatch", samplePatch, str)
        self._samplePatch = samplePatch
        if (samplePatch is not None):
            self.extraParameters['samplePatch'] = samplePatch

    @property
    def coupleGroup(self):
        return self._coupleGroup

    @coupleGroup.setter
    def coupleGroup(self, coupleGroup) -> None:
        check_type("coupleGroup", coupleGroup, str, none_ok=True)
        self._coupleGroup = coupleGroup
        if (coupleGroup is not None):
            self.extraParameters['coupleGroup'] = coupleGroup

    @property
    def offsetMode(self):
        return self._offsetMode

    @offsetMode.setter
    def offsetMode(self, offsetMode) -> None:
        check_type("offsetMode", offsetMode, str, none_ok=True)
        self._offsetMode = offsetMode
        if (offsetMode is not None):
            check_value("offsetMode", offsetMode, _OFFSET_MODE_TYPES)
            self.extraParameters['offsetMode'] = offsetMode

    @property
    def offset(self):
        return self._offset

    @offset.setter
    def offset(self, offset) -> None:
        check_type("offset", offset, Vector, none_ok=True)
        self._offset = offset
        if (offset is not None):
            self.extraParameters['offset'] = f"{offset}"


def _point_on_circle_from_center(p1: Point, p2: Point, c: Point) -> Point:
    """
    Given two points p1,p2 on a circle and the circle center c, return a third
    point on the same circle suitable for OpenFOAM Foundation 'arc' syntax
    (which expects a point-on-arc, not a center).

    We pick the point corresponding to the mid-angle on the circle between p1 and p2.
    """
    # vectors from center
    v1 = (p1.x - c.x, p1.y - c.y, p1.z - c.z)
    v2 = (p2.x - c.x, p2.y - c.y, p2.z - c.z)

    r1 = math.sqrt(v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2])
    r2 = math.sqrt(v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2])
    if r1 <= 0.0 or r2 <= 0.0:
        raise ValueError("Cannot build arc: one point coincides with the provided center.")
    # ensure same radius (tolerant)
    if abs(r1 - r2) > 1e-10 * max(r1, r2):
        raise ValueError("Cannot build arc: points are not equidistant from the provided center.")

    # unit vectors
    u1 = (v1[0] / r1, v1[1] / r1, v1[2] / r1)
    u2 = (v2[0] / r2, v2[1] / r2, v2[2] / r2)

    # mid-direction: normalize(u1 + u2)
    um = (u1[0] + u2[0], u1[1] + u2[1], u1[2] + u2[2])
    nm = math.sqrt(um[0] * um[0] + um[1] * um[1] + um[2] * um[2])

    # If u1 ~ -u2, the arc is ~180 degrees and u1+u2 ~ 0. Choose a stable direction.
    if nm < 1e-14:
        # pick something perpendicular to u1 in the plane spanned by u1,u2.
        # Here u2 ~ -u1, so plane is ill-defined; any perpendicular works.
        # Use a fallback based on a coordinate axis not parallel to u1.
        ax = (1.0, 0.0, 0.0) if abs(u1[0]) < 0.9 else (0.0, 1.0, 0.0)
        # cross(u1, ax)
        cx = (
            u1[1] * ax[2] - u1[2] * ax[1],
            u1[2] * ax[0] - u1[0] * ax[2],
            u1[0] * ax[1] - u1[1] * ax[0],
        )
        nc = math.sqrt(cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2])
        if nc < 1e-14:
            raise ValueError("Cannot build arc: degenerate 180-degree case.")
        um = (cx[0] / nc, cx[1] / nc, cx[2] / nc)
    else:
        um = (um[0] / nm, um[1] / nm, um[2] / nm)

    # third point on circle
    return Point(c.x + r1 * um[0], c.y + r1 * um[1], c.z + r1 * um[2], isIndexed=False)


class Block:
    """
    A Block is defined by 8 points forming a hexahedron.

    Parameters
    ----------
    name : str
        Name of the Block
    points : list[Point]
        List of Point objects
    nx : int
        Number of discretization along the X-direction (default `1`).
    ny : int=1
        Number of discretization along the Y-direction (default `1`).
    nz : int=1
        Number of discretization along the Z-direction (default `1`).
    isPrint : bool
        Flag to allow printing the object in the final blockMeshDict
        (default `True`).

    Attributes
    ----------
    edges : list[Edge]
        List of Edge objects.
    faceProjection : list
        List of face projection. Updated using `add_face_projection`
    edgeProjection : list
        List of edge projection. Updated using `add_edge_projection`
    """
    def __init__(
            self,
            name: str,
            points: list[Point],
            nx: int=1,
            ny: int=1,
            nz: int=1,
            gradx: float=1,
            grady: float=1,
            gradz: float=1,
            isPrint: bool=True
        ):
        self.name: str = name
        self.points: list[Point] = points
        self.edges: list[Edge] = []
        self.faceProjection: list = []
        self.edgeProjection: list = []
        self.nx: int = nx
        self.ny: int = ny
        self.nz: int = nz
        self.gradx: float = gradx
        self.grady: float = grady
        self.gradz: float = gradz
        self.isPrint = isPrint

    def __repr__(self):
        return(f"hex ({' '.join([p.name for p in self.points])}) {self.name} ({self.nx} {self.ny} {self.nz}) simpleGrading ({self.gradx} {self.grady} {self.gradz})")

    def add_edge_arc(
        self,
        pointIdx1: int,
        pointIdx2: int,
        x: float = None,
        y: float = None,
        z: float = None,
        isMidPointIndexed: bool = False,
        isOrigin: bool = False,
    ):
        """
        Deform an edge to be an arc.

        ESI: supports 'origin' form (arc specified by center).
        Foundation: does NOT support origin form; expects a point on the arc.

        If of_flavour() == 'foundation' and isOrigin=True, we convert the given
        origin (center) into a third point on the arc (mid-angle point), and
        write a standard arc with isOrigin=False.

        Parameters
        ----------
        x : float
            X-position, if `x` is `None`, use X-coordinates of `pointIdx1`.
        y : float
            Y-position, if `y` is `None`, use Y-coordinates of `pointIdx1`.
        z : float
            Z-position, if `z` is `None`, use Z-coordinates of `pointIdx1`.
        isOrigin : bool
            If true, use `x`, `y`, and `z` as the coordinates of the arc center
            of rotation. If false, use `x`, `y`, and `z` as the coordinates of
            the third point where the arc needs to pass (default `False`).
        """
        check_type("pointIdx1", pointIdx1, int)
        check_type("pointIdx2", pointIdx2, int)

        if x is None:
            x = self.points[pointIdx1].x
        if y is None:
            y = self.points[pointIdx1].y
        if z is None:
            z = self.points[pointIdx1].z

        p1 = self.points[pointIdx1]
        p2 = self.points[pointIdx2]

        if isOrigin and of_flavour() == "foundation":
            # Convert center -> point on arc (third point)
            c = Point(x, y, z, isIndexed=False)
            pm = _point_on_circle_from_center(p1, p2, c)

            self.edges.append(
                EdgeArc(
                    point1=p1,
                    point2=p2,
                    midPoint=Point(pm.x, pm.y, pm.z, isIndexed=isMidPointIndexed),
                    isOrigin=False,  # Foundation expects a point on the arc
                )
            )
            return

        # ESI or standard usage: keep behaviour as before
        self.edges.append(
            EdgeArc(
                point1=p1,
                point2=p2,
                midPoint=Point(x, y, z, isIndexed=isMidPointIndexed),
                isOrigin=isOrigin,
            )
        )

    def add_edge_polyline(
            self,
            pointIdx1: int,
            pointIdx2: int,
            points: list[Vector]
        ):
        """
        Deform an edge to follow a polyline
        """
        check_type("pointIdx1", pointIdx1, int)
        check_type("pointIdx2", pointIdx2, int)

        self.edges.append(EdgePolyLine(
            point1=self.points[pointIdx1],
            point2=self.points[pointIdx2],
            points=points
        ))

    def add_face_projection(self, faceName: str, geometryName: str) -> None:
        """
        Deform a face using a projection geometry.
        """
        check_type("faceName", faceName, str)
        check_value("faceName", faceName, _FACE_NAME_TYPES)
        check_type("geometryName", geometryName, str)

        faceNameToId = {
            "left": 0, "right": 1, "front": 2, "back": 3, "bottom": 4, "top": 5
        }
        self.faceProjection.append({
            "faceId": faceNameToId[faceName], "geometryName": geometryName
        })

    def add_edge_projection(
            self,
            verticeIdx1: int,
            verticeIdx2: int,
            geometryNames: list[str]
        ) -> None:
        """
        Deform an edge using a projection geometry.
        """
        check_type("verticeIdx1", verticeIdx1, int)
        check_type("verticeIdx2", verticeIdx2, int)
        check_type("geometryNames", geometryNames, list)

        self.edgeProjection.append({
            'verticeIdx1': self.points[verticeIdx1],
            'verticeIdx2': self.points[verticeIdx2],
            'geometryNames': ' '.join(geometryNames)
        })

    def translate(self, dx: float=0, dy: float=0, dz: float=0) -> None:
        check_type("dx", dx, (float, int))
        check_type("dy", dy, (float, int))
        check_type("dz", dz, (float, int))

        for point in self.points:
            point.translate(dx, dy, dz)

    def rotateZ(self, theta: float=0) -> None:
        """
        Rotation of all the points coordinates along the Z-axis.

        Parameters
        ----------
        theta : float
            Rotation angle in rad (default `0`).
        """
        check_type("theta", theta, (float, int))

        for point in self.points:
            point.rotateZ(theta)

    def frontFace(self) -> list[Point]:
        """
        Points [0, 1, 5, 4]
        """
        return([self.points[0], self.points[1], self.points[5], self.points[4]])

    def backFace(self) -> list[Point]:
        """
        Points [3, 7, 6, 2]
        """
        # return([self.points[3], self.points[2], self.points[6], self.points[7]])
        return([self.points[3], self.points[7], self.points[6], self.points[2]])

    def topFace(self) -> list[Point]:
        """
        Points [4, 5, 6, 7]
        """
        return([self.points[4], self.points[5], self.points[6], self.points[7]])

    def bottomFace(self) -> list[Point]:
        """
        Points [0, 3, 2, 1]
        """
        return([self.points[0], self.points[3], self.points[2], self.points[1]])

    def leftFace(self) -> list[Point]:
        """
        Points [0, 4, 7, 3]
        """
        return([self.points[0], self.points[4], self.points[7], self.points[3]])

    def rightFace(self) -> list[Point]:
        """
        Points [1, 2, 6, 5]
        """
        return([self.points[1], self.points[2], self.points[6], self.points[5]])

    def get_face(self, faceName: str) -> list[Point]:
        """
        Return the face as a list of Point. Equivalent to :

            block.get_face('top') == block.topFace()
        """
        check_type("faceName", faceName, str)
        check_value("faceName", faceName, _FACE_NAME_TYPES)

        if (faceName == "top"):
            return(self.topFace())
        elif (faceName == "bottom"):
            return(self.bottomFace())
        elif (faceName == "left"):
            return(self.leftFace())
        elif (faceName == "right"):
            return(self.rightFace())
        elif (faceName == "front"):
            return(self.frontFace())
        elif (faceName == "back"):
            return(self.backFace())
        raise ValueError(f"{faceName} does not exists")

    def get_opposite_facename(self, faceName: str) -> str:
        """
        Return the face name at the opposite of the block.
        - top -> bottom
        - bottom -> top
        - left -> right
        - right -> left
        - front -> back
        - back -> front

        Equivalent to :

            block.get_opposite_face('top') == block.bottomFace()
        """
        check_type("faceName", faceName, str)
        check_value("faceName", faceName, _FACE_NAME_TYPES)

        if (faceName == "bottom"):
            return("top")
        elif (faceName == "top"):
            return("bottom")
        elif (faceName == "right"):
            return("left")
        elif (faceName == "left"):
            return("right")
        elif (faceName == "back"):
            return("front")
        elif (faceName == "front"):
            return("back")
        raise ValueError(f"{faceName} does not exists")

    def get_opposite_face(self, faceName: str) -> list[Point]:
        """
        Return the face at the opposite of the block as a list of Point.
        - top -> bottom
        - bottom -> top
        - left -> right
        - right -> left
        - front -> back
        - back -> front

        Equivalent to :

            block.get_opposite_face('top') == block.bottomFace()
        """
        check_type("faceName", faceName, str)
        check_value("faceName", faceName, _FACE_NAME_TYPES)

        if (faceName == "bottom"):
            return(self.topFace())
        elif (faceName == "top"):
            return(self.bottomFace())
        elif (faceName == "right"):
            return(self.leftFace())
        elif (faceName == "left"):
            return(self.rightFace())
        elif (faceName == "back"):
            return(self.frontFace())
        elif (faceName == "front"):
            return(self.backFace())
        raise ValueError(f"{faceName} does not exists")

    def get_face_barycenter(self, face: list[Point]) -> Vector:
        """
        Compute the barycenter position of the face
        """
        nPoints = len(face)
        return(Vector(
            sum([p.x for p in face]) / nPoints,
            sum([p.y for p in face]) / nPoints,
            sum([p.z for p in face]) / nPoints
        ))

    def get_face_normal(self, faceName: str) -> Vector:
        check_type("faceName", faceName, str)
        check_value("faceName", faceName, _FACE_NAME_TYPES)

        face = self.get_face(faceName)
        p1, p2, p3 = face[0], face[1], face[2]
        vec1 = Vector(p1.x-p2.x, p1.y-p2.y, p1.z-p2.z)
        vec2 = Vector(p2.x-p3.x, p2.y-p3.y, p2.z-p3.z)

        return(vec1.cross(vec2))



class BlockMesh(OpenFOAMFile, Mesh):
    """
    Meshing object using the `blockMesh <https://www.openfoam.com/documentation/user-guide/4-mesh-generation-and-conversion/4.3-mesh-generation-with-the-blockmesh-utility>`_
    utility of OpenFOAM.

    Parameters
    ----------
    region : str
        Name of the region (default `""`).
    scale : float
        Scaling factor of the mesh (default 1).

    Attributes
    ----------
    scale : float
        Scaling factor of the mesh.
    isReducedCells : bool
        Assign a single cells per directions for all blocks. Can be used for
        quick visualization (default `False`).
    isMergeCoincidentPoints : bool
        Minimize the number of `Point` by removing duplicate points. The
        removing operation is only performed during blockMeshDict writting.
        Default `False`.
    isSafeCoincidenceMode : bool
        If set to `False`, use a faster but risky hashable approach to found all
        coincident points.
        Default `True`.
    blocks : list[Block]
        List of blocks.
    faces : list[Face]
        List of faces.
    mergePatchPairs : list[tuple[Face]]
        List of merged patch pairs faces. Used to stitch `Block`.
    baffleFaces : list[tuple[Face]]
        List of baffle patch pairs faces. Used to create baffle faces.
    spheres : list[dict]
        List of spheres geometries usually used for point/edge/face projections.
    cylinders : list[dict]
        List of cylinders geometries usually used for point/edge/face
        projections.
    cones : list[dict]
        List of cones geometries usually used for point/edge/face projections.
    pipeWallBC : Face
        Pipe wall boundary condition face named `pipeWall`.
    """
    def __init__(
            self,
            region: str="",
            scale: float=1
        ):
        OpenFOAMFile.__init__(self, name="blockMeshDict", folder="system", region=region)
        Mesh.__init__(self, region=region)

        self.scale = scale
        self.isReducedCells: bool = False
        self.isMergeCoincidentPoints: bool = False
        self.isSafeCoincidenceMode: bool = True

        self.blocks: list[Block] = []
        self.faces: list[Face] = []
        self.mergePatchPairs: list[tuple[Face]] = []
        self.baffleFaces: list[tuple[Face]] = []

        # List of basic geometry for face projection
        self.spheres: list[dict] = []
        self.cylinders: list[dict] = []
        self.cones: list[dict] = []

        self.pipeWallBC = Face("pipeWall", boundaryType="wall")
        self.add_boundary(self.pipeWallBC)

        # Records each 1D-TH pipe connection for automated BC generation.
        # Each entry: {outlet_patch, inlet_patch, from_pipe, from_face, to_pipe, to_face, loss_coeff}
        self._1dth_connections: list[dict] = []


    @property
    def scale(self):
        return self._scale

    @scale.setter
    def scale(self, scale) -> None:
        check_type("scale", scale, (float, int))
        self._scale = scale

    @property
    def isReducedCells(self):
        return self._isReducedCells

    @isReducedCells.setter
    def isReducedCells(self, isReducedCells) -> None:
        check_type("isReducedCells", isReducedCells, bool)
        self._isReducedCells = isReducedCells

    @property
    def isMergeCoincidentPoints(self):
        return self._isMergeCoincidentPoints

    @isMergeCoincidentPoints.setter
    def isMergeCoincidentPoints(self, isMergeCoincidentPoints) -> None:
        check_type("isMergeCoincidentPoints", isMergeCoincidentPoints, bool)
        self._isMergeCoincidentPoints = isMergeCoincidentPoints


    @property
    def cellZones(self) -> list[str]:
        """
        Return the list of cellZone names.
        """
        zones = []
        for block in self.blocks:
            if (block.name not in zones):
                zones.append(block.name)
        return(zones)


    def add_sphere(
            self,
            name: str,
            radius: float,
            origin: tuple=(0, 0, 0)
        ) -> None:
        """
        Create a sphere geometry shape that can be used for point, edge and
        face projection.
        """
        self.spheres.append({
            'name': name,
            'origin': origin,
            'radius': radius
        })


    def add_cylinder(
            self,
            name: str,
            radius: float,
            point1: tuple=(0, 0, 0),
            point2: tuple=(0, 0, 0)
        ) -> None:
        """
        Create a cylinder geometry shape that can be used for point, edge and
        face projection.
        """
        self.cylinders.append({
            'name': name,
            'point1': point1,
            'point2': point2,
            'radius': radius
        })


    def add_cone(
            self,
            name: str,
            radius1: float,
            radius2: float,
            point1: tuple=(0, 0, 0), point2: tuple=(0, 0, 0)
        ) -> None:
        """
        Create a cone geometry shape that can be used for point, edge and
        face projection.
        """
        self.cones.append({
            'name': name,
            'point1': point1,
            'point2': point2,
            'radius1': radius1,
            'radius2': radius2
        })


    def create_block(
            self,
            name: str,
            points: list[Point],
            nx: int, ny: int, nz: int,
            gradx: float=1, grady: float=1, gradz: float=1
        ) -> Block:
        """
        Create a block using 8 explicit Point.

        Return
        ------
            (newBlock)
        """
        check_type("name", name, str)
        check_type("points", points, list)
        check_type("nx", nx, int)
        check_type("ny", ny, int)
        check_type("nz", nz, int)
        check_type("gradx", gradx, (float, int))
        check_type("grady", grady, (float, int))
        check_type("gradz", gradz, (float, int))
        newBlock = Block(name, points, nx, ny, nz, gradx=gradx, grady=grady, gradz=gradz)
        self.blocks.append(newBlock)
        return(newBlock)


    def create_wedge(
            self,
            name: str,
            innerRadius: float, outerRadius: float,
            lowZ: float, highZ: float,
            wedgeAngle: float,
            nr: int, nz: int,
            gradr: float=1, gradz: float=1
        ) -> Block:
        """
        Create a wedge along the Z-axis using 1 block.

        Parameters
        ----------
        wedgeAngle : float
            Total wedge aperture angle in degree.

        Return
        ------
            (newBlock)
        """
        if (innerRadius > outerRadius):
            msg = "innerRadius must be smaller than outerRadius"
            raise ValueError(msg)

        deg = np.pi/180
        irX = innerRadius * np.cos(wedgeAngle/2 * deg)
        irY = innerRadius * np.sin(wedgeAngle/2 * deg)
        orX = outerRadius * np.cos(wedgeAngle/2 * deg)
        orY = outerRadius * np.sin(wedgeAngle/2 * deg)

        newBlock = self.create_block(name, [
            Point(irX, -irY, lowZ),
            Point(orX, -orY, lowZ),
            Point(orX, orY, lowZ),
            Point(irX, irY, lowZ),
            Point(irX, -irY, highZ),
            Point(orX, -orY, highZ),
            Point(orX, orY, highZ),
            Point(irX, irY, highZ),
        ], nr, 1, nz, gradx=gradr, gradz=gradz)

        return(newBlock)


    def create_wedge_chamfered(
            self,
            name: str,
            innerRadius: float,
            outerRadius: float,
            lowZ: float,
            highZ: float,
            chamferHeight: float,
            wedgeAngle: float,
            nr: int, nz: int,
            gradr: float=1, gradz: float=1
        ) -> Block:
        """
        Create a chamgered wedge along the Z-axis.

        Parameters
        ----------
        wedgeAngle : float
            Total wedge aperture angle in degree

        Return
        ------
            (newBlock)
        """
        deg = np.pi/180
        irX = innerRadius * np.cos(wedgeAngle/2 * deg)
        irY = innerRadius * np.sin(wedgeAngle/2 * deg)
        orX = outerRadius * np.cos(wedgeAngle/2 * deg)
        orY = outerRadius * np.sin(wedgeAngle/2 * deg)
        irZ_bottom = lowZ
        irZ_top    = highZ
        orZ_bottom = lowZ + chamferHeight
        orZ_top    = highZ - chamferHeight

        newBlock = self.create_block(name, [
            Point(irX, -irY, irZ_bottom),
            Point(orX, -orY, orZ_bottom),
            Point(orX, orY, orZ_bottom),
            Point(irX, irY, irZ_bottom),
            Point(irX, -irY, irZ_top),
            Point(orX, -orY, orZ_top),
            Point(orX, orY, orZ_top),
            Point(irX, irY, irZ_top),
        ], nr, 1, nz, gradx=gradr, gradz=gradz)

        return(newBlock)


    def create_wedge_dished(
        self,
        name: str,
        innerRadius: float,
        outerRadius: float,
        lowZ: float,
        highZ: float,
        dishRadiusCurvature: float,   # R (radius of curvature)
        dishOuterRadius: float,       # a (radius where dish meets flat land)
        wedgeAngle: float,
        nr: int,
        nz: int,
        gradr: float = 1,
        gradz: float = 1,
    ):
        """
        Create a "dished" wedge along the Z-axis.

        The pellet end dish is modeled as a spherical cap of radius of curvature R,
        which meets the flat land at r = a (dishOuterRadius).

        In r-z cross section, the spherical surface (with land plane at z=0) is:
            z(r) = sqrt(R^2 - a^2) - sqrt(R^2 - r^2)

        For an annular pellet (innerRadius > 0), the inner-most vertex lies at r=innerRadius,
        therefore its axial recess relative to the land is z(innerRadius).

        We implement the dish by shifting the *inner* vertices in z by dz_inner and leaving
        the outer vertices on the land plane. This produces a planar slanted face; you should
        add arcs later to represent the curvature.

        Geometry convention (typical dished pellet):
        - bottom dish: inner vertices shifted upward  by dz_inner
        - top dish:    inner vertices shifted downward by dz_inner

        Parameters
        ----------
        dishRadiusCurvature : float
            Radius of curvature of the dish (R).
        dishOuterRadius : float
            Outer radius of the dished region (a). Must satisfy:
                innerRadius <= dishOuterRadius <= outerRadius
        wedgeAngle : float
            Total wedge aperture angle in degrees.
        """

        # ---- checks ----
        if highZ <= lowZ:
            raise ValueError("Expected highZ > lowZ.")
        height = highZ - lowZ

        if innerRadius < 0.0:
            raise ValueError("Expected innerRadius >= 0.")
        if outerRadius <= innerRadius:
            raise ValueError("Expected outerRadius > innerRadius.")

        if dishOuterRadius < innerRadius or dishOuterRadius > outerRadius:
            raise ValueError(
                "dishOuterRadius must satisfy innerRadius <= dishOuterRadius <= outerRadius."
            )

        R = float(dishRadiusCurvature)
        a = float(dishOuterRadius)

        if R <= 0.0:
            raise ValueError("dishRadiusCurvature (R) must be > 0.")
        if R <= a:
            raise ValueError("dishRadiusCurvature (R) must be > dishOuterRadius (a).")

        if nr <= 0 or nz <= 0:
            raise ValueError("nr and nz must be positive integers.")
        if gradr <= 0 or gradz <= 0:
            raise ValueError("gradr and gradz must be > 0.")

        # ---- spherical-cap math ----
        # land plane at z=0 at r=a, so sphere center is at zc = sqrt(R^2 - a^2)
        zc = np.sqrt(R * R - a * a)

        # recess at r=innerRadius relative to land plane:
        # z(ri) = zc - sqrt(R^2 - ri^2)  (this is <= 0)
        ri = float(innerRadius)
        if R <= ri:
            raise ValueError("dishRadiusCurvature (R) must be > innerRadius.")

        z_ri = zc - np.sqrt(R * R - ri * ri)  # negative or zero
        dz_inner = -float(z_ri)               # positive recess magnitude

        if dz_inner >= 0.5 * height:
            raise ValueError(
                "Dish too deep for pellet height: inner vertices would cross. "
                "Need dz_inner < (highZ-lowZ)/2."
            )

        # ---- wedge coordinates ----
        deg = np.pi / 180.0
        irX = innerRadius * np.cos(wedgeAngle / 2.0 * deg)
        irY = innerRadius * np.sin(wedgeAngle / 2.0 * deg)
        orX = outerRadius * np.cos(wedgeAngle / 2.0 * deg)
        orY = outerRadius * np.sin(wedgeAngle / 2.0 * deg)

        # bottom: inner is recessed upward, outer stays on land
        irZ_bottom = lowZ + dz_inner
        orZ_bottom = lowZ

        # top: inner is recessed downward, outer stays on land
        irZ_top = highZ - dz_inner
        orZ_top = highZ

        newBlock = self.create_block(
            name,
            [
                # bottom ring
                Point(irX, -irY, irZ_bottom),
                Point(orX, -orY, orZ_bottom),
                Point(orX,  orY, orZ_bottom),
                Point(irX,  irY, irZ_bottom),
                # top ring
                Point(irX, -irY, irZ_top),
                Point(orX, -orY, orZ_top),
                Point(orX,  orY, orZ_top),
                Point(irX,  irY, irZ_top),
            ],
            nr,
            1,
            nz,
            gradx=gradr,
            gradz=gradz,
        )

        # ---- add dish arcs using circle center (isOrigin=True) ----
        # Circle center in 3D is on the axis (x=0,y=0), with axial coordinate:
        # bottom: lowZ + zc ; top: highZ - zc
        zC_bottom = lowZ - zc
        zC_top    = highZ + zc

        # bottom face arcs (front/back edges in wedge)
        newBlock.add_edge_arc(0, 1, x=0.0, y=0.0, z=zC_bottom, isOrigin=True)
        newBlock.add_edge_arc(3, 2, x=0.0, y=0.0, z=zC_bottom, isOrigin=True)

        # top face arcs
        newBlock.add_edge_arc(4, 5, x=0.0, y=0.0, z=zC_top, isOrigin=True)
        newBlock.add_edge_arc(7, 6, x=0.0, y=0.0, z=zC_top, isOrigin=True)

        return newBlock


    def create_wedge_conical(
            self,
            name: str,
            innerRadiusBottom: float,
            outerRadiusBottom: float,
            innerRadiusTop: float,
            outerRadiusTop: float,
            lowZ: float,
            highZ: float,
            wedgeAngle: float,
            nr: int, nz: int,
            gradr: float=1, gradz: float=1
        ) -> Block:
        """
        Create a conical wedge along the Z-axis using 1 block.

        Parameters
        ----------
        wedgeAngle : float
            Total wedge aperture angle in degree

        Return
        ------
            (newBlock)
        """
        deg = np.pi/180
        irBotX = innerRadiusBottom * np.cos(wedgeAngle/2 * deg)
        irBotY = innerRadiusBottom * np.sin(wedgeAngle/2 * deg)
        orBotX = outerRadiusBottom * np.cos(wedgeAngle/2 * deg)
        orBotY = outerRadiusBottom * np.sin(wedgeAngle/2 * deg)
        irTopX = innerRadiusTop * np.cos(wedgeAngle/2 * deg)
        irTopY = innerRadiusTop * np.sin(wedgeAngle/2 * deg)
        orTopX = outerRadiusTop * np.cos(wedgeAngle/2 * deg)
        orTopY = outerRadiusTop * np.sin(wedgeAngle/2 * deg)

        newBlock = self.create_block(name, [
            Point(irBotX, -irBotY, lowZ),
            Point(orBotX, -orBotY, lowZ),
            Point(orBotX, orBotY, lowZ),
            Point(irBotX, irBotY, lowZ),
            Point(irTopX, -irTopY, highZ),
            Point(orTopX, -orTopY, highZ),
            Point(orTopX, orTopY, highZ),
            Point(irTopX, irTopY, highZ),
        ], nr, 1, nz, gradx=gradr, gradz=gradz)

        return(newBlock)


    def create_cube(
            self, name: str,
            lowX: float, lowY: float, lowZ: float,
            highX: float, highY: float, highZ: float,
            nx: int=1, ny: int=1, nz: int=1,
            gradx: float=1, grady: float=1, gradz: float=1,
            isAddAllBC: bool=False
        ) -> Block:
        """
        Create a cube sub-mesh using 1 block.

        Return
        ------
            (newBlock)
        """
        newBlock = self.create_block(name, [
            Point(lowX, lowY, lowZ),
            Point(highX, lowY, lowZ),
            Point(highX, highY, lowZ),
            Point(lowX, highY, lowZ),
            Point(lowX, lowY, highZ),
            Point(highX, lowY, highZ),
            Point(highX, highY, highZ),
            Point(lowX, highY, highZ),
        ], nx, ny, nz, gradx=gradx, grady=grady, gradz=gradz)

        if (isAddAllBC):
            idxFace = len(self.faces)

            topFace = Face(f"{name}Top_{idxFace}")
            topFace.add_sub_face(newBlock.topFace())
            botFace = Face(f"{name}Bottom_{idxFace}")
            botFace.add_sub_face(newBlock.bottomFace())

            wallFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFront.add_sub_face(newBlock.frontFace())
            wallLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallLeft.add_sub_face(newBlock.leftFace())
            wallRight = Face(f"{name}WallRight_{idxFace}", boundaryType='wall')
            wallRight.add_sub_face(newBlock.rightFace())
            wallBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallBack.add_sub_face(newBlock.backFace())

            self.add_boundary(topFace)
            self.add_boundary(botFace)
            self.add_boundary(wallFront)
            self.add_boundary(wallLeft)
            self.add_boundary(wallRight)
            self.add_boundary(wallBack)

        return(newBlock)


    def create_sphere(
            self,
            name: str,
            radius: float,
            x: float=0,
            y: float=0,
            z: float=0,
            nCenter: int=1,
            nBorder: int=1,
            gradCenter: float=1,
            gradBorder: float=1,
            isAddAllBC: bool=False
        ):
        """
        Create a sphere sub mesh using 7 blocks.

        Return
        ------
            (ballCenter, ballTop, ballRight, ballBack, ballLeft, ballFront, ballBottom)
        """
        sqrt3 = np.sqrt(3)

        self.add_sphere(name, radius, (x, y, z))

        ballCenter = self.create_cube(
            name,
            x-radius/3, y-radius/3, z-radius/3,
            x+radius/3, y+radius/3, z+radius/3,
            nCenter, nCenter, nCenter,
            gradx=gradCenter, grady=gradCenter, gradz=gradCenter
        )

        ballRight = self.add_right(ballCenter, name, [
            Point(x+radius/sqrt3, y-radius/sqrt3, z-radius/sqrt3),
            Point(x+radius/sqrt3, y+radius/sqrt3, z-radius/sqrt3),
            Point(x+radius/sqrt3, y-radius/sqrt3, z+radius/sqrt3),
            Point(x+radius/sqrt3, y+radius/sqrt3, z+radius/sqrt3),
        ], nx=nBorder, gradx=gradBorder)

        ballRight.add_edge_arc(1, 5, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(5, 6, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(6, 2, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(1, 2, x=x, y=y, z=z, isOrigin=True)

        ballRight.add_face_projection("right", name)

        ballLeft = self.add_left(ballCenter, name, [
            Point(x-radius/sqrt3, y-radius/sqrt3, z-radius/sqrt3),
            Point(x-radius/sqrt3, y+radius/sqrt3, z-radius/sqrt3),
            Point(x-radius/sqrt3, y-radius/sqrt3, z+radius/sqrt3),
            Point(x-radius/sqrt3, y+radius/sqrt3, z+radius/sqrt3),
        ], ballRight.nx, gradx=1/gradBorder)

        ballLeft.add_edge_arc(0, 4, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(4, 7, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(7, 3, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(0, 3, x=x, y=y, z=z, isOrigin=True)

        ballLeft.add_face_projection("left", name)

        ballFront = self.add_front(ballCenter, name, [
            ballLeft.points[0],
            ballRight.points[1],
            ballLeft.points[4],
            ballRight.points[5],
        ], ballRight.nx, grady=1/gradBorder)

        ballFront.add_edge_arc(4, 5, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(0, 1, x=x, y=y, z=z, isOrigin=True)

        ballFront.add_face_projection("front", name)

        ballBack = self.add_back(ballCenter, name, [
            ballRight.points[2],
            ballLeft.points[3],
            ballRight.points[6],
            ballLeft.points[7],
        ], ballRight.nx, grady=gradBorder)

        ballBack.add_edge_arc(6, 7, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(3, 2, x=x, y=y, z=z, isOrigin=True)

        ballBack.add_face_projection("back", name)

        ballTop = self.add_top(ballCenter, name, [
            ballLeft.points[4],
            ballRight.points[5],
            ballRight.points[6],
            ballLeft.points[7],
        ], ballRight.nx, gradz=gradBorder)

        ballTop.add_face_projection("top", name)

        ballBottom = self.add_bottom(ballCenter, name, [
            ballLeft.points[0],
            ballRight.points[1],
            ballRight.points[2],
            ballLeft.points[3],
        ], ballRight.nx, gradz=1/gradBorder)

        ballBottom.add_face_projection("bottom", name)


        if (isAddAllBC):
            idxFace = len(self.faces)

            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(ballFront.frontFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(ballBack.backFace())
            wallFaceRight = Face(f"{name}WallRight_{idxFace}", boundaryType='wall')
            wallFaceRight.add_sub_face(ballRight.rightFace())
            wallFaceLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(ballLeft.leftFace())
            wallFaceTop = Face(f"{name}WallTop_{idxFace}", boundaryType='wall')
            wallFaceTop.add_sub_face(ballTop.topFace())
            wallFaceBottom = Face(f"{name}WallBottom_{idxFace}", boundaryType='wall')
            wallFaceBottom.add_sub_face(ballBottom.bottomFace())

            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceRight)
            self.add_boundary(wallFaceLeft)
            self.add_boundary(wallFaceTop)
            self.add_boundary(wallFaceBottom)

        return(ballCenter, ballTop, ballRight, ballBack, ballLeft, ballFront, ballBottom)


    def create_half_sphere(
            self,
            name: str,
            radius: float,
            x: float=0,
            y: float=0,
            z: float=0,
            nCenter: int=1,
            nBorder: int=1,
            gradCenter: float=1,
            gradBorder: float=1,
            isAddAllBC: bool=False
        ):
        """
        Return
        ------
            (ballCenter, ballRight, ballBack, ballLeft, ballFront, ballBottom)
        """
        sqrt2 = np.sqrt(2)
        sqrt3 = np.sqrt(3)

        self.add_sphere(name, radius, (x, y, z))

        ballCenter = self.create_cube(
            name,
            x-radius/3, y-radius/3, z-radius/3,
            x+radius/3, y+radius/3, z,
            nCenter, nCenter, nCenter,
            gradx=gradCenter, grady=gradCenter, gradz=gradCenter
        )

        ballRight = self.add_right(ballCenter, name, [
            Point(x+radius/sqrt3, y-radius/sqrt3, z-radius/sqrt3),
            Point(x+radius/sqrt3, y+radius/sqrt3, z-radius/sqrt3),
            Point(x+radius/sqrt2, y-radius/sqrt2, z),
            Point(x+radius/sqrt2, y+radius/sqrt2, z),
        ], nx=nBorder, gradx=gradBorder)

        ballRight.add_edge_arc(1, 5, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(5, 6, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(6, 2, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(1, 2, x=x, y=y, z=z, isOrigin=True)

        ballRight.add_face_projection("right", name)

        ballLeft = self.add_left(ballCenter, name, [
            Point(x-radius/sqrt3, y-radius/sqrt3, z-radius/sqrt3),
            Point(x-radius/sqrt3, y+radius/sqrt3, z-radius/sqrt3),
            Point(x-radius/sqrt2, y-radius/sqrt2, z),
            Point(x-radius/sqrt2, y+radius/sqrt2, z),
        ], ballRight.nx, gradx=1/gradBorder)

        ballLeft.add_edge_arc(0, 4, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(4, 7, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(7, 3, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(0, 3, x=x, y=y, z=z, isOrigin=True)

        ballLeft.add_face_projection("left", name)

        ballFront = self.add_front(ballCenter, name, [
            ballLeft.points[0],
            ballRight.points[1],
            ballLeft.points[4],
            ballRight.points[5],
        ], ballRight.nx, grady=1/gradBorder)

        ballFront.add_edge_arc(4, 5, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(0, 1, x=x, y=y, z=z, isOrigin=True)

        ballFront.add_face_projection("front", name)

        ballBack = self.add_back(ballCenter, name, [
            ballRight.points[2],
            ballLeft.points[3],
            ballRight.points[6],
            ballLeft.points[7],
        ], ballRight.nx, grady=gradBorder)

        ballBack.add_edge_arc(6, 7, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(3, 2, x=x, y=y, z=z, isOrigin=True)

        ballBack.add_face_projection("back", name)

        ballBottom = self.add_bottom(ballCenter, name, [
            ballLeft.points[0],
            ballRight.points[1],
            ballRight.points[2],
            ballLeft.points[3],
        ], ballRight.nx, gradz=1/gradBorder)

        ballBottom.add_face_projection("bottom", name)


        if (isAddAllBC):
            idxFace = len(self.faces)

            wallFaceTop = Face(f"{name}WallTop_{idxFace}", boundaryType='wall')
            wallFaceTop.add_sub_face(ballCenter.topFace())
            wallFaceTop.add_sub_face(ballBack.topFace())
            wallFaceTop.add_sub_face(ballFront.topFace())
            wallFaceTop.add_sub_face(ballRight.topFace())
            wallFaceTop.add_sub_face(ballLeft.topFace())
            wallFaceBottom = Face(f"{name}WallBottom_{idxFace}", boundaryType='wall')
            wallFaceBottom.add_sub_face(ballBottom.bottomFace())
            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(ballFront.frontFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(ballBack.backFace())
            wallFaceRight = Face(f"{name}WallRight_{idxFace}", boundaryType='wall')
            wallFaceRight.add_sub_face(ballRight.rightFace())
            wallFaceLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(ballLeft.leftFace())

            self.add_boundary(wallFaceTop)
            self.add_boundary(wallFaceBottom)
            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceRight)
            self.add_boundary(wallFaceLeft)

        return(ballCenter, ballRight, ballBack, ballLeft, ballFront, ballBottom)


    def create_hollow_half_sphere(
            self,
            name: str,
            innerRadius: float,
            outerRadius: float,
            x: float=0,
            y: float=0,
            z: float=0,
            nr: int=1,
            nt: int=1,
            isAddAllBC: bool=False
        ):
        """
        Return
        ------
            (ballRight, ballBack, ballLeft, ballFront, ballBottom)
        """
        sqrt2 = np.sqrt(2)
        sqrt3 = np.sqrt(3)

        self.add_sphere(name+"_inner", innerRadius, (x, y, z))
        self.add_sphere(name+"_outer", outerRadius, (x, y, z))

        ballFront = self.create_block(name, [
            Point(x-outerRadius/sqrt3, y-outerRadius/sqrt3, z-outerRadius/sqrt3),
            Point(x+outerRadius/sqrt3, y-outerRadius/sqrt3, z-outerRadius/sqrt3),
            Point(x+innerRadius/sqrt3, y-innerRadius/sqrt3, z-innerRadius/sqrt3),
            Point(x-innerRadius/sqrt3, y-innerRadius/sqrt3, z-innerRadius/sqrt3),
            Point(x-outerRadius/sqrt2, y-outerRadius/sqrt2, z),
            Point(x+outerRadius/sqrt2, y-outerRadius/sqrt2, z),
            Point(x+innerRadius/sqrt2, y-innerRadius/sqrt2, z),
            Point(x-innerRadius/sqrt2, y-innerRadius/sqrt2, z),
        ], nx=nt, ny=nr, nz=nt)

        ballFront.add_edge_arc(0, 1, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(2, 3, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(4, 5, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(6, 7, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(0, 4, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(1, 5, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(2, 6, x=x, y=y, z=z, isOrigin=True)
        ballFront.add_edge_arc(3, 7, x=x, y=y, z=z, isOrigin=True)

        ballFront.add_face_projection("back", name+"_inner")
        ballFront.add_face_projection("front", name+"_outer")


        ballBack = self.create_block(name, [
            Point(x-innerRadius/sqrt3, y+innerRadius/sqrt3, z-innerRadius/sqrt3),
            Point(x+innerRadius/sqrt3, y+innerRadius/sqrt3, z-innerRadius/sqrt3),
            Point(x+outerRadius/sqrt3, y+outerRadius/sqrt3, z-outerRadius/sqrt3),
            Point(x-outerRadius/sqrt3, y+outerRadius/sqrt3, z-outerRadius/sqrt3),
            Point(x-innerRadius/sqrt2, y+innerRadius/sqrt2, z),
            Point(x+innerRadius/sqrt2, y+innerRadius/sqrt2, z),
            Point(x+outerRadius/sqrt2, y+outerRadius/sqrt2, z),
            Point(x-outerRadius/sqrt2, y+outerRadius/sqrt2, z),
        ], nx=nt, ny=nr, nz=nt)

        ballBack.add_edge_arc(0, 1, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(2, 3, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(4, 5, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(6, 7, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(0, 4, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(1, 5, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(2, 6, x=x, y=y, z=z, isOrigin=True)
        ballBack.add_edge_arc(3, 7, x=x, y=y, z=z, isOrigin=True)

        ballBack.add_face_projection("front", name+"_inner")
        ballBack.add_face_projection("back", name+"_outer")


        ballRight = self.create_block(name, [
            ballFront.points[2],
            ballFront.points[1],
            ballBack.points[2],
            ballBack.points[1],
            ballFront.points[6],
            ballFront.points[5],
            ballBack.points[6],
            ballBack.points[5],
        ], nx=nr, ny=nt, nz=nt)

        ballRight.add_edge_arc(0, 3, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(1, 2, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(4, 7, x=x, y=y, z=z, isOrigin=True)
        ballRight.add_edge_arc(5, 6, x=x, y=y, z=z, isOrigin=True)

        ballRight.add_face_projection("left", name+"_inner")
        ballRight.add_face_projection("right", name+"_outer")

        ballLeft = self.create_block(name, [
            ballFront.points[0],
            ballFront.points[3],
            ballBack.points[0],
            ballBack.points[3],
            ballFront.points[4],
            ballFront.points[7],
            ballBack.points[4],
            ballBack.points[7],
        ], nx=nr, ny=nt, nz=nt)

        ballLeft.add_edge_arc(0, 3, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(1, 2, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(4, 7, x=x, y=y, z=z, isOrigin=True)
        ballLeft.add_edge_arc(5, 6, x=x, y=y, z=z, isOrigin=True)

        ballLeft.add_face_projection("right", name+"_inner")
        ballLeft.add_face_projection("left", name+"_outer")

        ballBottom = self.create_block(name, [
            ballFront.points[0],
            ballFront.points[1],
            ballBack.points[2],
            ballBack.points[3],
            ballFront.points[3],
            ballFront.points[2],
            ballBack.points[1],
            ballBack.points[0],
        ], nx=nt, ny=nt, nz=nr)

        ballBottom.add_face_projection("top", name+"_inner")
        ballBottom.add_face_projection("bottom", name+"_outer")


        if (isAddAllBC):
            idxFace = len(self.faces)

            wallFaceTop = Face(f"{name}WallTop_{idxFace}", boundaryType='wall')
            wallFaceTop.add_sub_face(ballBack.topFace())
            wallFaceTop.add_sub_face(ballFront.topFace())
            wallFaceTop.add_sub_face(ballRight.topFace())
            wallFaceTop.add_sub_face(ballLeft.topFace())
            outerWallBack = Face(f"{name}OuterWallBack_{idxFace}", boundaryType='wall')
            outerWallBack.add_sub_face(ballBack.backFace())
            outerWallFront = Face(f"{name}OuterWallFront_{idxFace}", boundaryType='wall')
            outerWallFront.add_sub_face(ballFront.frontFace())
            outerWallLeft = Face(f"{name}OuterWallLeft_{idxFace}", boundaryType='wall')
            outerWallLeft.add_sub_face(ballLeft.leftFace())
            outerWallRight = Face(f"{name}OuterWallRight_{idxFace}", boundaryType='wall')
            outerWallRight.add_sub_face(ballRight.rightFace())
            outerWallBottom = Face(f"{name}OuterWallBottom_{idxFace}", boundaryType='wall')
            outerWallBottom.add_sub_face(ballBottom.bottomFace())
            innerWallBack = Face(f"{name}InnerWallBack_{idxFace}", boundaryType='wall')
            innerWallBack.add_sub_face(ballFront.backFace())
            innerWallFront = Face(f"{name}InnerWallFront_{idxFace}", boundaryType='wall')
            innerWallFront.add_sub_face(ballBack.frontFace())
            innerWallLeft = Face(f"{name}InnerWallLeft_{idxFace}", boundaryType='wall')
            innerWallLeft.add_sub_face(ballRight.leftFace())
            innerWallRight = Face(f"{name}InnerWallRight_{idxFace}", boundaryType='wall')
            innerWallRight.add_sub_face(ballLeft.rightFace())
            innerWallBottom = Face(f"{name}InnerWallBottom_{idxFace}", boundaryType='wall')
            innerWallBottom.add_sub_face(ballBottom.topFace())

            self.add_boundary(wallFaceTop)
            self.add_boundary(outerWallBack)
            self.add_boundary(outerWallFront)
            self.add_boundary(outerWallLeft)
            self.add_boundary(outerWallRight)
            self.add_boundary(outerWallBottom)
            self.add_boundary(innerWallBack)
            self.add_boundary(innerWallFront)
            self.add_boundary(innerWallLeft)
            self.add_boundary(innerWallRight)
            self.add_boundary(innerWallBottom)

        return(ballRight, ballBack, ballLeft, ballFront, ballBottom)


    def create_sphere_1D(
            self,
            name: str,
            innerRadius: float,
            outerRadius: float,
            opening: float,
            x: float=0,
            y: float=0,
            z: float=0,
            nr: int=1,
            gradr: float=1,
            isAddAllBC: bool=False,
            isAddWedgeBC: bool=False,
            isAddInnerBC: bool=False,
            isAddOuterBC: bool=False,
        ):
        """
        Create a 1D sphere along the X-axis using 1 block.

        Parameters
        ----------
        name : str
            Name of the block.
        innerRadius : float
            Inner radius of the sphere.
        outerRadius : float
            Outer radius of the sphere.
        opening : float
            Opening angle of the sphere in deg.
        x : float
            X-position (default `0`).
        y : float=0
            Y-position (default `0`).
        z : float=0
            Z-position (default `0`).
        nr : int
            Number of radial cells (default `1`).
        gradr : float
            Cells radial grading (default `1`).
        isAddWedgeBC : bool
            If True, create new wedge boundary conditions (default `False`).
        isAddInnerBC : bool
            If True, create new inner radius boundary condition (default `False`).
        isAddOuterBC : bool
            If True, create new outer radius boundary condition (default `False`).

        Return
        ------
            block
        """
        if (innerRadius > outerRadius):
            msg = "innerRadius must be smaller than outerRadius"
            raise ValueError(msg)

        # isHollowSphere = innerRadius > 0

        deg = np.pi/180

        tant = np.tan(opening/2 * deg)

        riX = innerRadius / np.sqrt(1 + 2*tant**2)
        roX = outerRadius / np.sqrt(1 + 2*tant**2)
        riYZ = riX * tant
        roYZ = roX * tant

        block = self.create_block(
            name=name,
            points=[
                Point(x + riX, y - riYZ, z - riYZ),
                Point(x + roX, y - roYZ, z - roYZ),
                Point(x + roX, y + roYZ, z - roYZ),
                Point(x + riX, y + riYZ, z - riYZ),
                Point(x + riX, y - riYZ, z + riYZ),
                Point(x + roX, y - roYZ, z + roYZ),
                Point(x + roX, y + roYZ, z + roYZ),
                Point(x + riX, y + riYZ, z + riYZ),
            ],
            nx=nr, ny=1, nz=1,
            gradx=gradr, grady=1, gradz=1
        )

        idxFace = len(self.faces)

        if (isAddAllBC or isAddWedgeBC):
            wedgeFaceFront = Face(f"{name}WedgeFront_{idxFace}", boundaryType='wedge')
            wedgeFaceFront.add_sub_face(block.frontFace())
            wedgeFaceBack = Face(f"{name}WedgeBack_{idxFace}", boundaryType='wedge')
            wedgeFaceBack.add_sub_face(block.backFace())
            wedgeFaceTop = Face(f"{name}WedgeTop_{idxFace}", boundaryType='wedge')
            wedgeFaceTop.add_sub_face(block.topFace())
            wedgeFaceBottom = Face(f"{name}WedgeBottom_{idxFace}", boundaryType='wedge')
            wedgeFaceBottom.add_sub_face(block.bottomFace())

            self.add_boundary(wedgeFaceFront)
            self.add_boundary(wedgeFaceBack)
            self.add_boundary(wedgeFaceTop)
            self.add_boundary(wedgeFaceBottom)

        if (isAddAllBC or isAddInnerBC):
            wallFaceInner = Face(f"{name}WallInner_{idxFace}", boundaryType='patch')
            wallFaceInner.add_sub_face(block.leftFace())
            self.add_boundary(wallFaceInner)

        if (isAddAllBC or isAddOuterBC):
            wallFaceOuter = Face(f"{name}WallOuter_{idxFace}", boundaryType='patch')
            wallFaceOuter.add_sub_face(block.rightFace())
            self.add_boundary(wallFaceOuter)

        return(block)


    def create_ring_along_z(
            self,
            name: str,
            innerRadius: float, outerRadius: float, lowZ: float, highZ: float,
            nr: int, nt: int, nz: int,
            x: float=0, y: float=0,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddInnerBC: bool=False,
            isAddOuterBC: bool=False,
        ):
        """
        Create a ring sub-mesh using 4 blocks.

        Return
        ------
            (frontBlock, rightBlock, backBlock, leftBlock)
        """
        if (innerRadius > outerRadius):
            msg = "innerRadius must be smaller than outerRadius"
            raise ValueError(msg)

        isHollow = innerRadius > 0

        sqrt2 = np.sqrt(2)

        frontBlock = self.create_block(name, [
            Point(x-outerRadius/sqrt2, y-outerRadius/sqrt2, lowZ),
            Point(x+outerRadius/sqrt2, y-outerRadius/sqrt2, lowZ),
            Point(x+innerRadius/sqrt2, y-innerRadius/sqrt2, lowZ),
            Point(x-innerRadius/sqrt2, y-innerRadius/sqrt2, lowZ),
            Point(x-outerRadius/sqrt2, y-outerRadius/sqrt2, highZ),
            Point(x+outerRadius/sqrt2, y-outerRadius/sqrt2, highZ),
            Point(x+innerRadius/sqrt2, y-innerRadius/sqrt2, highZ),
            Point(x-innerRadius/sqrt2, y-innerRadius/sqrt2, highZ)
        ], nt, nr, nz)

        rightBlock = self.create_block(name, [
            frontBlock.points[2],
            frontBlock.points[1],
            Point(x+outerRadius/sqrt2, y+outerRadius/sqrt2, lowZ),
            Point(x+innerRadius/sqrt2, y+innerRadius/sqrt2, lowZ),
            frontBlock.points[6],
            frontBlock.points[5],
            Point(x+outerRadius/sqrt2, y+outerRadius/sqrt2, highZ),
            Point(x+innerRadius/sqrt2, y+innerRadius/sqrt2, highZ)
        ], nr, nt, nz)

        leftBlock = self.create_block(name, [
            frontBlock.points[0],
            frontBlock.points[3],
            Point(x-innerRadius/sqrt2, y+innerRadius/sqrt2, lowZ),
            Point(x-outerRadius/sqrt2, y+outerRadius/sqrt2, lowZ),
            frontBlock.points[4],
            frontBlock.points[7],
            Point(x-innerRadius/sqrt2, y+innerRadius/sqrt2, highZ),
            Point(x-outerRadius/sqrt2, y+outerRadius/sqrt2, highZ)
        ], nr, nt, nz)

        backBlock = self.create_block(name, [
            leftBlock.points[2],
            rightBlock.points[3],
            rightBlock.points[2],
            leftBlock.points[3],
            leftBlock.points[6],
            rightBlock.points[7],
            rightBlock.points[6],
            leftBlock.points[7],
        ], nt, nr, nz)

        if (isHollow):
            frontBlock.add_edge_arc(2, 3, x=x, y=y, isOrigin=True)
            frontBlock.add_edge_arc(6, 7, x=x, y=y, isOrigin=True)
            rightBlock.add_edge_arc(0, 3, x=x, y=y, isOrigin=True)
            rightBlock.add_edge_arc(4, 7, x=x, y=y, isOrigin=True)
            leftBlock.add_edge_arc(1, 2, x=x, y=y, isOrigin=True)
            leftBlock.add_edge_arc(5, 6, x=x, y=y, isOrigin=True)
            backBlock.add_edge_arc(0, 1, x=x, y=y, isOrigin=True)
            backBlock.add_edge_arc(4, 5, x=x, y=y, isOrigin=True)

        frontBlock.add_edge_arc(0, 1, x=x, y=y, isOrigin=True)
        frontBlock.add_edge_arc(4, 5, x=x, y=y, isOrigin=True)
        rightBlock.add_edge_arc(1, 2, x=x, y=y, isOrigin=True)
        rightBlock.add_edge_arc(5, 6, x=x, y=y, isOrigin=True)
        leftBlock.add_edge_arc(3, 0, x=x, y=y, isOrigin=True)
        leftBlock.add_edge_arc(7, 4, x=x, y=y, isOrigin=True)
        backBlock.add_edge_arc(2, 3, x=x, y=y, isOrigin=True)
        backBlock.add_edge_arc(6, 7, x=x, y=y, isOrigin=True)

        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")
            for block in [frontBlock, rightBlock, backBlock, leftBlock]:
                topFace.add_sub_face(block.topFace())

            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")
            for block in [frontBlock, rightBlock, backBlock, leftBlock]:
                botFace.add_sub_face(block.bottomFace())

            self.add_boundary(botFace)

        if ((isAddAllBC or isAddInnerBC) and isHollow):
            innerWallFaceFront = Face(f"{name}InnerWallFront_{idxFace}", boundaryType='wall')
            innerWallFaceFront.add_sub_face(frontBlock.backFace())
            innerWallFaceLeft = Face(f"{name}InnerWallLeft_{idxFace}", boundaryType='wall')
            innerWallFaceLeft.add_sub_face(leftBlock.rightFace())
            innerWallFaceRight = Face(f"{name}InnerWallRight_{idxFace}", boundaryType='wall')
            innerWallFaceRight.add_sub_face(rightBlock.leftFace())
            innerWallFaceBack = Face(f"{name}InnerWallBack_{idxFace}", boundaryType='wall')
            innerWallFaceBack.add_sub_face(backBlock.frontFace())

            self.add_boundary(innerWallFaceFront)
            self.add_boundary(innerWallFaceLeft)
            self.add_boundary(innerWallFaceRight)
            self.add_boundary(innerWallFaceBack)

        if (isAddAllBC or isAddOuterBC):
            outerWallFaceFront = Face(f"{name}OuterWallFront_{idxFace}", boundaryType='wall')
            outerWallFaceFront.add_sub_face(frontBlock.frontFace())
            outerWallFaceLeft = Face(f"{name}OuterWallLeft_{idxFace}", boundaryType='wall')
            outerWallFaceLeft.add_sub_face(leftBlock.leftFace())
            outerWallFaceRight = Face(f"{name}OuterWallRight_{idxFace}", boundaryType='wall')
            outerWallFaceRight.add_sub_face(rightBlock.rightFace())
            outerWallFaceBack = Face(f"{name}OuterWallBack_{idxFace}", boundaryType='wall')
            outerWallFaceBack.add_sub_face(backBlock.backFace())

            self.add_boundary(outerWallFaceFront)
            self.add_boundary(outerWallFaceLeft)
            self.add_boundary(outerWallFaceRight)
            self.add_boundary(outerWallFaceBack)

        return(frontBlock, rightBlock, backBlock, leftBlock)


    def create_ring_sector_along_z(
            self,
            name: str,
            innerRadius: float,
            outerRadius: float,
            angleStart: float,
            angleArc: float,
            lowZ: float,
            highZ: float,
            x: float=0, y: float=0,
            nr: int=1,
            nt: int=1,
            nz: int=1,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddInnerBC: bool=False,
            isAddOuterBC: bool=False,
            isAddLeftBC: bool=False,
            isAddRightBC: bool=False,
        ) -> Block:
        """
        Create a ring sector along the Z axis using 1 block.

        Face orientation:
        - `front`: large arc face
        - `back`: short arc face

        Parameters
        ----------
        name : str
            Name of the block
        innerRadius : float
            Inner radius
        outerRadius : float
            Outer radius
        angleStart : float
            Starting angle in degree
        angleArc : float
            Spanning angle of the arc drawn by the ring in degree
        lowZ : float
            Minimum Z-position
        highZ : float
            Maximum Z-position
        x : float
            Offset position in along the X-axis (default `0`)
        y : float
            Offset position in along the Y-axis (default `0`)
        nr : int
            Number of radial discretization (default `1`)
        nt : int
            Number of azimutal discretization (default `1`)
        nz : int
            Number of axial discretization (default `1`)

        Return
        ------
            (newBlock)
        """
        if (innerRadius > outerRadius):
            msg = "innerRadius must be smaller than outerRadius"
            raise ValueError(msg)

        isHollow = innerRadius > 0

        # Convert from deg to rad
        deg = np.pi/180
        angleStart = angleStart * deg
        angleArc = angleArc * deg

        cost, sint = np.cos(angleStart), np.sin(angleStart)
        costt, sintt = np.cos(angleStart+angleArc), np.sin(angleStart+angleArc)

        newBlock = self.create_block(name, [
            Point(x+innerRadius*cost,  y+innerRadius*sint,  lowZ),
            Point(x+outerRadius*cost,  y+outerRadius*sint,  lowZ),
            Point(x+outerRadius*costt, y+outerRadius*sintt, lowZ),
            Point(x+innerRadius*costt, y+innerRadius*sintt, lowZ),
            Point(x+innerRadius*cost,  y+innerRadius*sint,  highZ),
            Point(x+outerRadius*cost,  y+outerRadius*sint,  highZ),
            Point(x+outerRadius*costt, y+outerRadius*sintt, highZ),
            Point(x+innerRadius*costt, y+innerRadius*sintt, highZ),
        ], nx=nr, ny=nt, nz=nz)

        if (isHollow):
            newBlock.add_edge_arc(0, 3, x, y, lowZ, isOrigin=True)
            newBlock.add_edge_arc(4, 7, x, y, highZ, isOrigin=True)

        newBlock.add_edge_arc(1, 2, x, y, lowZ, isOrigin=True)
        newBlock.add_edge_arc(5, 6, x, y, highZ, isOrigin=True)

        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            newFace = Face(f"{name}Top_{idxFace}")
            newFace.add_sub_face(newBlock.topFace())
            self.add_boundary(newFace)

        if (isAddAllBC or isAddBottomBC):
            newFace = Face(f"{name}Bottom_{idxFace}")
            newFace.add_sub_face(newBlock.bottomFace())
            self.add_boundary(newFace)

        if ((isAddAllBC or isAddInnerBC) and isHollow):
            newFace = Face(f"{name}InnerWall_{idxFace}", boundaryType='wall')
            newFace.add_sub_face(newBlock.leftFace())
            self.add_boundary(newFace)

        if (isAddAllBC or isAddOuterBC):
            newFace = Face(f"{name}OuterWall_{idxFace}", boundaryType='wall')
            newFace.add_sub_face(newBlock.rightFace())
            self.add_boundary(newFace)

        if (isAddAllBC or isAddLeftBC):
            newFace = Face(f"{name}LeftWall_{idxFace}", boundaryType='wall')
            newFace.add_sub_face(newBlock.frontFace())
            self.add_boundary(newFace)

        if (isAddAllBC or isAddRightBC):
            newFace = Face(f"{name}RightWall_{idxFace}", boundaryType='wall')
            newFace.add_sub_face(newBlock.backFace())
            self.add_boundary(newFace)

        return(newBlock)


    def create_quarter_cylinder_along_z(
            self,
            name: str,
            radius: float,
            lowZ: float,
            highZ: float,
            nx: int, ny: int, nz: int,
            x: float=0, y: float=0,
            angleStart: float=0,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddCylinderBC: bool=False,
            isAddFrontBC: bool=False,
            isAddLeftBC: bool=False,
        ):
        """
        Create a cylinder along the Z-axis using 3 blocks. The edge faces are
        oriented normal to -X and -Y if angleStart = 0. The central block has a
        length half the radius.

        Parameters
        ----------
        angleStart : float
            Starting angle in degree

        Return
        ------
            (centerBlock, rightBlock, backBlock)
        """
        sqrt2 = np.sqrt(2)
        # Convert from deg to rad
        deg = np.pi/180
        angleStart = angleStart * deg

        cost, sint = np.cos(angleStart), np.sin(angleStart)
        cost2, sint2 = np.cos(angleStart+np.pi/4), np.sin(angleStart+np.pi/4)

        rcost, rsint = radius * cost, radius * sint
        rcost2, rsint2 = radius * cost2, radius * sint2
        rsqrtcost2, rsqrtsint2 = radius/sqrt2 * cost2, radius/sqrt2 * sint2
        r2cost, r2sint = radius/2 * cost, radius/2 * sint

        centerBlock = self.create_block(name, [
            Point(x,            y,              lowZ),
            Point(x+r2cost,     y+r2sint,       lowZ),
            Point(x+rsqrtcost2, y+rsqrtsint2,   lowZ),
            Point(x-r2sint,     y+r2cost,       lowZ),
            Point(x,            y,              highZ),
            Point(x+r2cost,     y+r2sint,       highZ),
            Point(x+rsqrtcost2, y+rsqrtsint2,   highZ),
            Point(x-r2sint,     y+r2cost,       highZ)
        ], nx, ny, nz)

        rightBlock = self.add_right(centerBlock, name, [
            Point(x+rcost,  y+rsint,    lowZ),
            Point(x+rcost2, y+rsint2,   lowZ),
            Point(x+rcost,  y+rsint,    highZ),
            Point(x+rcost2, y+rsint2,   highZ),
        ], nx=nx)

        backBlock = self.add_back(centerBlock, name, [
            rightBlock.points[2],
            Point(x-rsint, y+rcost, lowZ),
            rightBlock.points[6],
            Point(x-rsint, y+rcost, highZ),
        ], ny=rightBlock.nx)

        rightBlock.add_edge_arc(1, 2, x=x, y=y, isOrigin=True)
        rightBlock.add_edge_arc(5, 6, x=x, y=y, isOrigin=True)
        backBlock.add_edge_arc(2, 3, x=x, y=y, isOrigin=True)
        backBlock.add_edge_arc(6, 7, x=x, y=y, isOrigin=True)


        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")
            for block in [centerBlock, rightBlock, backBlock]:
                topFace.add_sub_face(block.topFace())
            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")
            for block in [centerBlock, rightBlock, backBlock]:
                botFace.add_sub_face(block.bottomFace())
            self.add_boundary(botFace)

        if (isAddAllBC or isAddFrontBC):
            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(centerBlock.frontFace())
            wallFaceFront.add_sub_face(rightBlock.frontFace())
            self.add_boundary(wallFaceFront)

        if (isAddAllBC or isAddLeftBC):
            wallFaceLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(centerBlock.leftFace())
            wallFaceLeft.add_sub_face(backBlock.leftFace())
            self.add_boundary(wallFaceLeft)

        if (isAddAllBC or isAddCylinderBC):
            wallFaceCylinder = Face(f"{name}WallCylinder_{idxFace}", boundaryType='wall')
            wallFaceCylinder.add_sub_face(rightBlock.rightFace())
            wallFaceCylinder.add_sub_face(backBlock.backFace())
            self.add_boundary(wallFaceCylinder)

        return(centerBlock, rightBlock, backBlock)


    def create_cylinder_along_z(
            self,
            name: str,
            radius: float,
            lowZ: float,
            highZ: float,
            nx: int, ny: int, nz: int,
            x: float=0, y: float=0,
            isAddAllBC: bool=False
        ):
        """
        Create a cylinder along the Z-axis using 5 blocks.

        Return
        ------
            (centerBlock, frontBlock, rightBlock, backBlock, leftBlock)
        """
        sqrt2 = np.sqrt(2)

        centerBlock = self.create_block(name, [
            Point(x-radius/3, y-radius/3, lowZ),
            Point(x+radius/3, y-radius/3, lowZ),
            Point(x+radius/3, y+radius/3, lowZ),
            Point(x-radius/3, y+radius/3, lowZ),
            Point(x-radius/3, y-radius/3, highZ),
            Point(x+radius/3, y-radius/3, highZ),
            Point(x+radius/3, y+radius/3, highZ),
            Point(x-radius/3, y+radius/3, highZ)
        ], nx, ny, nz)

        frontBlock = self.add_front(centerBlock, name, [
            Point(x-radius/sqrt2, y-radius/sqrt2, lowZ),
            Point(x+radius/sqrt2, y-radius/sqrt2, lowZ),
            Point(x-radius/sqrt2, y-radius/sqrt2, highZ),
            Point(x+radius/sqrt2, y-radius/sqrt2, highZ),
        ], ny=ny)

        rightBlock = self.add_right(centerBlock, name, [
            frontBlock.points[1],
            Point(x+radius/sqrt2, y+radius/sqrt2, lowZ),
            frontBlock.points[5],
            Point(x+radius/sqrt2, y+radius/sqrt2, highZ),
        ], nx=frontBlock.ny)

        backBlock = self.add_back(centerBlock, name, [
            rightBlock.points[2],
            Point(x-radius/sqrt2, y+radius/sqrt2, lowZ),
            rightBlock.points[6],
            Point(x-radius/sqrt2, y+radius/sqrt2, highZ),
        ], ny=frontBlock.ny)

        leftBlock = self.add_left(centerBlock, name, [
            frontBlock.points[0],
            backBlock.points[3],
            frontBlock.points[4],
            backBlock.points[7],
        ], nx=frontBlock.ny)

        frontBlock.add_edge_arc(0, 1, x=x, y=y, isOrigin=True)
        frontBlock.add_edge_arc(4, 5, x=x, y=y, isOrigin=True)
        rightBlock.add_edge_arc(1, 2, x=x, y=y, isOrigin=True)
        rightBlock.add_edge_arc(5, 6, x=x, y=y, isOrigin=True)
        backBlock.add_edge_arc(2, 3, x=x, y=y, isOrigin=True)
        backBlock.add_edge_arc(6, 7, x=x, y=y, isOrigin=True)
        leftBlock.add_edge_arc(3, 0, x=x, y=y, isOrigin=True)
        leftBlock.add_edge_arc(7, 4, x=x, y=y, isOrigin=True)


        if (isAddAllBC):
            idxFace = len(self.faces)

            topFace = Face(f"{name}Top_{idxFace}")
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [centerBlock, frontBlock, rightBlock, backBlock, leftBlock]:
                topFace.add_sub_face(block.topFace())
                botFace.add_sub_face(block.bottomFace())

            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(frontBlock.frontFace())
            wallFaceLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(leftBlock.leftFace())
            wallFaceRight = Face(f"{name}WallRight_{idxFace}", boundaryType='wall')
            wallFaceRight.add_sub_face(rightBlock.rightFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(backBlock.backFace())

            self.add_boundary(topFace)
            self.add_boundary(botFace)
            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceLeft)
            self.add_boundary(wallFaceRight)
            self.add_boundary(wallFaceBack)

        return(centerBlock, frontBlock, rightBlock, backBlock, leftBlock)


    def create_cube_with_hole_along_z(
            self,
            name: str,
            lowX: float, lowY: float, lowZ: float,
            highX: float, highY: float, highZ: float,
            radius: float,
            nx: int=1, ny: int=1, nz: int=1, nt: int=1,
            isHoleCylinder: bool=True,
            squareEdgeToHoleCenter=None,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddLateralBC: bool=False,
            isAddHoleBC: bool=False,
        ):
        """
        Parameters
        ----------
        squareEdgeToHoleCenter : float
            Distance from the corner cube edge to the hole center along one axis.
            (default `radius/sqrt(2)`)

        Return
        ------
            frontBlock, backRightBlock, frontRightBlock, backBlock,
            backLeftBlock, frontLeftBlock, leftBlock, rightBlock
        """
        sqrt2 = np.sqrt(2)
        centerX = (highX+lowX)/2
        centerY = (highY+lowY)/2

        sqrEdge = squareEdgeToHoleCenter
        if (sqrEdge is None):
            sqrEdge = radius/sqrt2

        frontLeftBlock = self.create_block(name, [
            Point(lowX,            lowY,            lowZ),
            Point(centerX-sqrEdge, lowY,            lowZ),
            Point(centerX-sqrEdge, centerY-sqrEdge, lowZ),
            Point(lowX,            centerY-sqrEdge, lowZ),
            Point(lowX,            lowY,            highZ),
            Point(centerX-sqrEdge, lowY,            highZ),
            Point(centerX-sqrEdge, centerY-sqrEdge, highZ),
            Point(lowX,            centerY-sqrEdge, highZ),
        ], nx, ny, nz)

        frontBlock = self.extrude_right([frontLeftBlock], name, dx=2*sqrEdge, nx=nt)

        frontRightBlock = self.extrude_right([frontBlock], name, dx=highX-centerX-sqrEdge, nx=nx)

        (leftBlock, rightBlock) = self.extrude_back(
            [frontLeftBlock, frontRightBlock], name, dy=2*sqrEdge, ny=nt
        )

        (backLeftBlock, backRightBlock) = self.extrude_back(
            [leftBlock, rightBlock], name, dy=highY-centerY-sqrEdge, ny=ny
        )

        backBlock = self.add_right(backLeftBlock, name, [
            backRightBlock.points[0],
            backRightBlock.points[3],
            backRightBlock.points[4],
            backRightBlock.points[7],
        ], nx=nt)

        frontLeftBlock.points[2].x = centerX-radius/sqrt2
        frontLeftBlock.points[2].y = centerY-radius/sqrt2
        frontLeftBlock.points[6].x = centerX-radius/sqrt2
        frontLeftBlock.points[6].y = centerY-radius/sqrt2
        frontRightBlock.points[3].x = centerX+radius/sqrt2
        frontRightBlock.points[3].y = centerY-radius/sqrt2
        frontRightBlock.points[7].x = centerX+radius/sqrt2
        frontRightBlock.points[7].y = centerY-radius/sqrt2
        backRightBlock.points[0].x = centerX+radius/sqrt2
        backRightBlock.points[0].y = centerY+radius/sqrt2
        backRightBlock.points[4].x = centerX+radius/sqrt2
        backRightBlock.points[4].y = centerY+radius/sqrt2
        backLeftBlock.points[1].x = centerX-radius/sqrt2
        backLeftBlock.points[1].y = centerY+radius/sqrt2
        backLeftBlock.points[5].x = centerX-radius/sqrt2
        backLeftBlock.points[5].y = centerY+radius/sqrt2

        if (isHoleCylinder):
            frontBlock.add_edge_arc(2, 3, x=centerX, y=centerY, isOrigin=True)
            frontBlock.add_edge_arc(6, 7, x=centerX, y=centerY, isOrigin=True)
            leftBlock.add_edge_arc(1, 2, x=centerX, y=centerY, isOrigin=True)
            leftBlock.add_edge_arc(5, 6, x=centerX, y=centerY, isOrigin=True)
            rightBlock.add_edge_arc(0, 3, x=centerX, y=centerY, isOrigin=True)
            rightBlock.add_edge_arc(4, 7, x=centerX, y=centerY, isOrigin=True)
            backBlock.add_edge_arc(0, 1, x=centerX, y=centerY, isOrigin=True)
            backBlock.add_edge_arc(4, 5, x=centerX, y=centerY, isOrigin=True)

        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")
            for block in [
                frontBlock, backRightBlock, frontRightBlock, backBlock,
                backLeftBlock, frontLeftBlock, leftBlock, rightBlock
            ]:
                topFace.add_sub_face(block.topFace())

            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [
                frontBlock, backRightBlock, frontRightBlock, backBlock,
                backLeftBlock, frontLeftBlock, leftBlock, rightBlock
            ]:
                botFace.add_sub_face(block.bottomFace())

            self.add_boundary(botFace)

        if (isAddAllBC or isAddLateralBC):
            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(frontBlock.frontFace())
            wallFaceFront.add_sub_face(frontLeftBlock.frontFace())
            wallFaceFront.add_sub_face(frontRightBlock.frontFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(backBlock.backFace())
            wallFaceBack.add_sub_face(backRightBlock.backFace())
            wallFaceBack.add_sub_face(backLeftBlock.backFace())
            wallFaceLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(frontLeftBlock.leftFace())
            wallFaceLeft.add_sub_face(leftBlock.leftFace())
            wallFaceLeft.add_sub_face(backLeftBlock.leftFace())
            wallFaceRight = Face(f"{name}WallRight_{idxFace}", boundaryType='wall')
            wallFaceRight.add_sub_face(frontRightBlock.rightFace())
            wallFaceRight.add_sub_face(rightBlock.rightFace())
            wallFaceRight.add_sub_face(backRightBlock.rightFace())

            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceLeft)
            self.add_boundary(wallFaceRight)

        if (isAddAllBC or isAddHoleBC):
            wallFaceHoleFront = Face(f"{name}WallHoleFront_{idxFace}", boundaryType='wall')
            wallFaceHoleFront.add_sub_face(frontBlock.backFace())
            wallFaceHoleBack = Face(f"{name}WallHoleBack_{idxFace}", boundaryType='wall')
            wallFaceHoleBack.add_sub_face(backBlock.frontFace())
            wallFaceHoleLeft = Face(f"{name}WallHoleLeft_{idxFace}", boundaryType='wall')
            wallFaceHoleLeft.add_sub_face(rightBlock.leftFace())
            wallFaceHoleRight = Face(f"{name}WallHoleRight_{idxFace}", boundaryType='wall')
            wallFaceHoleRight.add_sub_face(leftBlock.rightFace())

            self.add_boundary(wallFaceHoleFront)
            self.add_boundary(wallFaceHoleBack)
            self.add_boundary(wallFaceHoleLeft)
            self.add_boundary(wallFaceHoleRight)

        return(
            frontBlock, backRightBlock, frontRightBlock, backBlock,
            backLeftBlock, frontLeftBlock, leftBlock, rightBlock
        )


    def create_cube_with_corner_hole_along_z(
            self,
            name: str,
            lowX: float, lowY: float, lowZ: float,
            highX: float, highY: float, highZ: float,
            radius: float,
            nx: int=1, ny: int=1, nz: int=1, nt: int=1,
            isHoleCylinder: bool=True,
            squareEdgeToHoleCenter=None,
            edgeFaceOrientation: float=0,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddLateralBC: bool=False,
            isAddHoleBC: bool=False,
        ):
        """
        Create a cube block with a hole at back right corner.

        Parameters
        ----------
        squareEdgeToHoleCenter : float
            Distance from the corner cube edge to the hole center along one axis.
            (default `radius/sqrt(2)`)
        edgeFaceOrientation : float
            Edge face orientation in deg

        Return
        ------
            rightBlock, mainBlock, backBlock
        """
        sqrt2 = np.sqrt(2)

        sqrEdge = squareEdgeToHoleCenter
        if (sqrEdge is None):
            sqrEdge = radius/sqrt2

        mainBlock = self.create_block(name, [
            Point(lowX,          lowY,          lowZ),
            Point(highX-sqrEdge, lowY,          lowZ),
            Point(highX-sqrEdge, highY-sqrEdge, lowZ),
            Point(lowX,          highY-sqrEdge, lowZ),
            Point(lowX,          lowY,          highZ),
            Point(highX-sqrEdge, lowY,          highZ),
            Point(highX-sqrEdge, highY-sqrEdge, highZ),
            Point(lowX,          highY-sqrEdge, highZ),
        ], nx, ny, nz)

        rightBlock = self.extrude_right(mainBlock, name, dx=sqrEdge, nx=nt)

        backBlock = self.extrude_back(mainBlock, name, dy=sqrEdge, ny=nt)

        rightBlock.points[2].y = highY - radius
        rightBlock.points[6].y = highY - radius
        backBlock.points[2].x = highX - radius
        backBlock.points[6].x = highX - radius

        x = (lowX+highX)/2
        y = (lowY+highY)/2

        for point in mainBlock.points + rightBlock.get_face('right') + backBlock.get_face('back'):
            point.translate(dx=-x, dy=-y)
            point.rotateZ(theta=edgeFaceOrientation * np.pi/180)
            point.translate(dx=x, dy=y)

        if (isHoleCylinder):
            corner = Vector(highX, highY, 0)
            corner.translate(dx=-x, dy=-y)
            corner.rotateZ(theta=edgeFaceOrientation * np.pi/180)
            corner.translate(dx=x, dy=y)

            rightBlock.add_edge_arc(2, 3, x=corner.x, y=corner.y, isOrigin=True)
            rightBlock.add_edge_arc(6, 7, x=corner.x, y=corner.y, isOrigin=True)
            backBlock.add_edge_arc(1, 2, x=corner.x, y=corner.y, isOrigin=True)
            backBlock.add_edge_arc(5, 6, x=corner.x, y=corner.y, isOrigin=True)

        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")
            for block in [rightBlock, mainBlock, backBlock]:
                topFace.add_sub_face(block.topFace())

            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [rightBlock, mainBlock, backBlock]:
                botFace.add_sub_face(block.bottomFace())

            self.add_boundary(botFace)

        if (isAddAllBC or isAddLateralBC):
            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(rightBlock.frontFace())
            wallFaceFront.add_sub_face(mainBlock.frontFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(backBlock.backFace())
            wallFaceLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(mainBlock.leftFace())
            wallFaceLeft.add_sub_face(backBlock.leftFace())
            wallFaceRight = Face(f"{name}WallRight_{idxFace}", boundaryType='wall')
            wallFaceRight.add_sub_face(rightBlock.rightFace())

            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceLeft)
            self.add_boundary(wallFaceRight)

        if (isAddAllBC or isAddHoleBC):
            wallFaceHoleFront = Face(f"{name}WallHoleFront_{idxFace}", boundaryType='wall')
            wallFaceHoleFront.add_sub_face(rightBlock.backFace())
            wallFaceHoleRight = Face(f"{name}WallHoleRight_{idxFace}", boundaryType='wall')
            wallFaceHoleRight.add_sub_face(backBlock.rightFace())

            self.add_boundary(wallFaceHoleFront)
            self.add_boundary(wallFaceHoleRight)

        return(rightBlock, mainBlock, backBlock)


    def create_hexagon_prism_along_z(
            self,
            name: str,
            zmin: float, zmax: float,
            pitch: float,
            x: float=0, y: float=0,
            nr: int=1,
            nt: int=1,
            nz: int=1,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddLateralBC: bool=False
        ) -> Block:
        """
        Block mesh instruction to create an hexagonal prism along the Z-axis.
        It is composed of 6 triagular prisms forming the 6 edges of the hexagon.

        Parameters
        ----------
        name : str
            Name of the hexagon prism
        zmin : float
            Bottom face Z position
        zmax : float
            Top face Z position
        picth : float
            Flat to flat distance
        x : float
            X-position of the prism center (default 0)
        y : float
            Y-position of the prism center (default 0)
        nr : int
            Number of cell layer in the radial direction (default 1)
        nt : int
            Number of cell per triangle in the azimutal direction (default 1)
        nz : int
            Number of cell along the Z direction (default 1)
        isAddAllBC : bool
            Flag to add automatically boundary faces on the prism (default False).
            If use lattice placement, it is recommended to set to 'true' if the
            internal faces need to be merged.

        Return
        ------
            (frontBlock, frontLeftBlock, frontRightBlock, backBlock, backRightBlock, backLeftBlock)
        """

        side = pitch/np.sqrt(3)

        frontBlock = self.create_block(name, [
            Point(x-side/2, y-pitch/2, zmin),
            Point(x+side/2, y-pitch/2, zmin),
            Point(x, y, zmin),
            Point(x, y, zmin),
            Point(x-side/2, y-pitch/2, zmax),
            Point(x+side/2, y-pitch/2, zmax),
            Point(x, y, zmax),
            Point(x, y, zmax)
        ], nt, nr, nz)

        frontRightBlock = self.add_right(frontBlock, name, [
            Point(x+side, y, zmin),
            Point(x, y, zmin),
            Point(x+side, y, zmax),
            Point(x, y, zmax),
        ], nx=nt)

        frontLeftBlock = self.add_left(frontBlock, name, [
            Point(x-side, y, zmin),
            Point(x, y, zmin),
            Point(x-side, y, zmax),
            Point(x, y, zmax),
        ], nx=nt)

        backBlock = self.add_back(frontBlock, name, [
            Point(x+side/2, y+pitch/2, zmin),
            Point(x-side/2, y+pitch/2, zmin),
            Point(x+side/2, y+pitch/2, zmax),
            Point(x-side/2, y+pitch/2, zmax),
        ], ny=nr)

        backLeftBlock = self.add_left(backBlock, name, [
            frontLeftBlock.points[3],
            frontLeftBlock.points[0],
            frontLeftBlock.points[7],
            frontLeftBlock.points[4],
        ], nx=nt)

        backRightBlock = self.add_right(backBlock, name, [
            frontRightBlock.points[2],
            frontRightBlock.points[1],
            frontRightBlock.points[6],
            frontRightBlock.points[5],
        ], nx=nt)

        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")

            for block in [frontBlock, backRightBlock, frontRightBlock, backBlock, backLeftBlock, frontLeftBlock]:
                topFace.add_sub_face(block.topFace())

            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [frontBlock, backRightBlock, frontRightBlock, backBlock, backLeftBlock, frontLeftBlock]:
                botFace.add_sub_face(block.bottomFace())

            self.add_boundary(botFace)

        if (isAddAllBC or isAddLateralBC):
            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(frontBlock.frontFace())
            wallFaceFrontLeft = Face(f"{name}WallFrontLeft_{idxFace}", boundaryType='wall')
            wallFaceFrontLeft.add_sub_face(frontLeftBlock.frontFace())
            wallFaceFrontRight = Face(f"{name}WallFrontRight_{idxFace}", boundaryType='wall')
            wallFaceFrontRight.add_sub_face(frontRightBlock.frontFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(backBlock.backFace())
            wallFaceBackLeft = Face(f"{name}WallBackLeft_{idxFace}", boundaryType='wall')
            wallFaceBackLeft.add_sub_face(backLeftBlock.backFace())
            wallFaceBackRight = Face(f"{name}WallBackRight_{idxFace}", boundaryType='wall')
            wallFaceBackRight.add_sub_face(backRightBlock.backFace())

            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceFrontLeft)
            self.add_boundary(wallFaceFrontRight)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceBackLeft)
            self.add_boundary(wallFaceBackRight)

        return(frontBlock, frontLeftBlock, frontRightBlock, backBlock, backRightBlock, backLeftBlock)


    def create_hexagon_prism_with_hole_along_z(
            self,
            name: str,
            zmin: float, zmax: float,
            pitch: float,
            radius: float,
            x: float=0, y: float=0,
            nr: int=1,
            nt: int=1,
            nz: int=1,
            isHoleCylinder: bool=True,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddLateralBC: bool=False,
            isAddHoleBC: bool=False
        ):
        """
        Block mesh instruction to create an hexagonal prism along the Z-axis.
        It is composed of 6 triagular prisms forming the 6 edges of the hexagon.

        Parameters
        ----------
        name : str
            Name of the hexagon prism
        zmin : float
            Bottom face Z position
        zmax : float
            Top face Z position
        picth : float
            Flat to flat distance
        radius : float
            Radius of the hole
        x : float
            X-position of the prism center (default 0)
        y : float
            Y-position of the prism center (default 0)
        nr : int
            Number of cell layer in the radial direction (default 1)
        nt : int
            Number of cell per triangle in the azimutal direction (default 1)
        nz : int
            Number of cell along the Z direction (default 1)
        isHoleCylinder : bool
            Create a cylindrical hole if True. If False, create an hexagonal
            hole. (default `True`)
        isAddAllBC : bool
            Flag to add automatically boundary faces on the prism (default False).
            If use lattice placement, it is recommended to set to 'true' if the
            internal faces need to be merged.

        Return
        ------
            (frontBlock, frontLeftBlock, frontRightBlock, backBlock, backRightBlock, backLeftBlock)
        """

        side = pitch/np.sqrt(3)
        halfSqrt3 = np.sqrt(3)/2

        frontBlock = self.create_block(name, [
            Point(x-side/2, y-pitch/2, zmin),
            Point(x+side/2, y-pitch/2, zmin),
            Point(x+radius/2, y-radius*halfSqrt3, zmin),
            Point(x-radius/2, y-radius*halfSqrt3, zmin),
            Point(x-side/2, y-pitch/2, zmax),
            Point(x+side/2, y-pitch/2, zmax),
            Point(x+radius/2, y-radius*halfSqrt3, zmax),
            Point(x-radius/2, y-radius*halfSqrt3, zmax)
        ], nt, nr, nz)

        frontRightBlock = self.add_right(frontBlock, name, [
            Point(x+side, y, zmin),
            Point(x+radius, y, zmin),
            Point(x+side, y, zmax),
            Point(x+radius, y, zmax),
        ], nx=nt)

        frontLeftBlock = self.add_left(frontBlock, name, [
            Point(x-side, y, zmin),
            Point(x-radius, y, zmin),
            Point(x-side, y, zmax),
            Point(x-radius, y, zmax),
        ], nx=nt)

        backBlock = self.create_block(name, [
            Point(x-radius/2, y+radius*halfSqrt3, zmin),
            Point(x+radius/2, y+radius*halfSqrt3, zmin),
            Point(x+side/2, y+pitch/2, zmin),
            Point(x-side/2, y+pitch/2, zmin),
            Point(x-radius/2, y+radius*halfSqrt3, zmax),
            Point(x+radius/2, y+radius*halfSqrt3, zmax),
            Point(x+side/2, y+pitch/2, zmax),
            Point(x-side/2, y+pitch/2, zmax),
        ], nt, nr, nz)

        backLeftBlock = self.add_left(backBlock, name, [
            frontLeftBlock.points[3],
            frontLeftBlock.points[0],
            frontLeftBlock.points[7],
            frontLeftBlock.points[4],
        ], nx=nt)

        backRightBlock = self.add_right(backBlock, name, [
            frontRightBlock.points[2],
            frontRightBlock.points[1],
            frontRightBlock.points[6],
            frontRightBlock.points[5],
        ], nx=nt)

        if (isHoleCylinder):
            frontBlock.add_edge_arc(2, 3, x=x, y=y, isOrigin=True)
            frontBlock.add_edge_arc(6, 7, x=x, y=y, isOrigin=True)
            backBlock.add_edge_arc(0, 1, x=x, y=y, isOrigin=True)
            backBlock.add_edge_arc(4, 5, x=x, y=y, isOrigin=True)
            frontRightBlock.add_edge_arc(2, 3, x=x, y=y, isOrigin=True)
            frontRightBlock.add_edge_arc(6, 7, x=x, y=y, isOrigin=True)
            frontLeftBlock.add_edge_arc(2, 3, x=x, y=y, isOrigin=True)
            frontLeftBlock.add_edge_arc(6, 7, x=x, y=y, isOrigin=True)
            backLeftBlock.add_edge_arc(0, 1, x=x, y=y, isOrigin=True)
            backLeftBlock.add_edge_arc(4, 5, x=x, y=y, isOrigin=True)
            backRightBlock.add_edge_arc(0, 1, x=x, y=y, isOrigin=True)
            backRightBlock.add_edge_arc(4, 5, x=x, y=y, isOrigin=True)


        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")

            for block in [frontBlock, backRightBlock, frontRightBlock, backBlock, backLeftBlock, frontLeftBlock]:
                topFace.add_sub_face(block.topFace())

            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [frontBlock, backRightBlock, frontRightBlock, backBlock, backLeftBlock, frontLeftBlock]:
                botFace.add_sub_face(block.bottomFace())

            self.add_boundary(botFace)

        if (isAddAllBC or isAddLateralBC):
            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(frontBlock.frontFace())
            wallFaceFrontLeft = Face(f"{name}WallFrontLeft_{idxFace}", boundaryType='wall')
            wallFaceFrontLeft.add_sub_face(frontLeftBlock.frontFace())
            wallFaceFrontRight = Face(f"{name}WallFrontRight_{idxFace}", boundaryType='wall')
            wallFaceFrontRight.add_sub_face(frontRightBlock.frontFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(backBlock.backFace())
            wallFaceBackLeft = Face(f"{name}WallBackLeft_{idxFace}", boundaryType='wall')
            wallFaceBackLeft.add_sub_face(backLeftBlock.backFace())
            wallFaceBackRight = Face(f"{name}WallBackRight_{idxFace}", boundaryType='wall')
            wallFaceBackRight.add_sub_face(backRightBlock.backFace())

            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceFrontLeft)
            self.add_boundary(wallFaceFrontRight)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceBackLeft)
            self.add_boundary(wallFaceBackRight)

        if (isAddAllBC or isAddHoleBC):
            wallFaceHole = Face(f"{name}WallHole_{idxFace}", boundaryType='wall')
            wallFaceHole.add_sub_face(frontBlock.backFace())
            wallFaceHole.add_sub_face(frontRightBlock.backFace())
            wallFaceHole.add_sub_face(frontLeftBlock.backFace())
            wallFaceHole.add_sub_face(backBlock.frontFace())
            wallFaceHole.add_sub_face(backRightBlock.frontFace())
            wallFaceHole.add_sub_face(backLeftBlock.frontFace())

            self.add_boundary(wallFaceHole)

        return(frontBlock, frontLeftBlock, frontRightBlock, backBlock, backRightBlock, backLeftBlock)


    def create_edge_hexagon_prism_along_z(
            self,
            name: str,
            zmin: float, zmax: float,
            pitch: float,
            distanceCenterToEdge: float,
            edgeFaceOrientation: float=0,
            x: float=0, y: float=0,
            nr: int=1,
            nt: int=1,
            nz: int=1,
            isAddAllBC: bool=False
        ):
        """
        Block mesh instruction to create an hexagonal prism along the Z-axis.
        It is cutted on one side to fit at the edge of a fuel assembly with a
        wrapper.

        Parameters
        ----------
        name : str
            Name of the hexagon prism
        zmin : float
            Bottom face Z position
        zmax : float
            Top face Z position
        picth : float
            Flat to flat distance
        distanceCenterToEdge : float
            Distance from the hexagon center to the edge (e.g wrapper wall)
        edgeFaceOrientation : float
            Edge face orientation in rad
        x : float
            X-position of the prism center (default 0)
        y : float
            Y-position of the prism center (default 0)
        nr : int
            Number of cell layer in the radial direction (default 1)
        nt : int
            Number of cell per triangle in the azimutal direction (default 1)
        nz : int
            Number of cell along the Z direction (default 1)
        isAddAllBC : bool
            Flag to add automatically boundary faces on the prism (default False).
            If use lattice placement, it is recommended to set to 'true' if the
            internal faces need to be merged.

        Return
        ------
            (frontBlock, backBlock)
        """

        side = pitch/np.sqrt(3)
        halfSqrt3 = np.sqrt(3)/2

        cost = np.cos(edgeFaceOrientation)
        sint = np.sin(edgeFaceOrientation)

        frontBlock = self.create_block(name, [
            Point(x-side/2, y-pitch/2, zmin),
            Point(x+distanceCenterToEdge, y-pitch/2, zmin),
            Point(x+distanceCenterToEdge, y, zmin),
            Point(x-side, y, zmin),
            Point(x-side/2, y-pitch/2, zmax),
            Point(x+distanceCenterToEdge, y-pitch/2, zmax),
            Point(x+distanceCenterToEdge, y, zmax),
            Point(x-side, y, zmax),
        ], nr, nt, nz)

        frontBlock.translate(dx=-x, dy=-y)
        frontBlock.rotateZ(theta=edgeFaceOrientation)
        frontBlock.translate(dx=x, dy=y)

        x2 = x + distanceCenterToEdge*cost - pitch/2*sint
        y2 = y + pitch/2*cost + distanceCenterToEdge*sint
        x3 = x - side/2*cost - pitch/2*sint
        y3 = y + pitch/2*cost - side/2*sint
        backBlock = self.add_back(frontBlock, name, [
            Point(x2, y2, zmin),
            Point(x3, y3, zmin),
            Point(x2, y2, zmax),
            Point(x3, y3, zmax),
        ], ny=nt)


        if (isAddAllBC):
            idxFace = len(self.faces)

            topFace = Face(f"{name}Top_{idxFace}")
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [frontBlock, backBlock]:
                topFace.add_sub_face(block.topFace())
                botFace.add_sub_face(block.bottomFace())

            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(frontBlock.frontFace())
            wallFaceFrontLeft = Face(f"{name}WallFrontLeft_{idxFace}", boundaryType='wall')
            wallFaceFrontLeft.add_sub_face(frontBlock.leftFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(backBlock.backFace())
            wallFaceBackLeft = Face(f"{name}WallBackLeft_{idxFace}", boundaryType='wall')
            wallFaceBackLeft.add_sub_face(backBlock.leftFace())
            wallFaceEdge = Face(f"{name}WallEdge_{idxFace}", boundaryType='wall')
            wallFaceEdge.add_sub_face(backBlock.rightFace())
            wallFaceEdge.add_sub_face(frontBlock.rightFace())

            self.add_boundary(topFace)
            self.add_boundary(botFace)
            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceFrontLeft)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceBackLeft)
            self.add_boundary(wallFaceEdge)

        return(frontBlock, backBlock)


    def create_corner_hexagon_prism_along_z(
            self,
            name: str,
            zmin: float, zmax: float,
            pitch: float,
            distanceCenterToEdge: float,
            edgeFaceOrientation: float=0,
            x: float=0, y: float=0,
            nr: int=1,
            nt: int=1,
            nz: int=1,
            isAddAllBC: bool=False
        ):
        """
        Block mesh instruction to create an hexagonal prism along the Z-axis.
        It is cutted on two sides to fit at the corner of a fuel assembly with a
        wrapper.

        Parameters
        ----------
        name : str
            Name of the hexagon prism
        zmin : float
            Bottom face Z position
        zmax : float
            Top face Z position
        picth : float
            Flat to flat distance
        distanceCenterToEdge : float
            Distance from the hexagon center to the edge (e.g wrapper wall)
        edgeFaceOrientation : float
            Edge face orientation in rad
        x : float
            X-position of the prism center (default 0)
        y : float
            Y-position of the prism center (default 0)
        nr : int
            Number of cell layer in the radial direction (default 1)
        nt : int
            Number of cell per triangle in the azimutal direction (default 1)
        nz : int
            Number of cell along the Z direction (default 1)
        isAddAllBC : bool
            Flag to add automatically boundary faces on the prism (default False).
            If use lattice placement, it is recommended to set to 'true' if the
            internal faces need to be merged.

        Return
        ------
            (frontBlock, backBlock, wedgeBlock)
        """

        side = pitch/np.sqrt(3)
        halfSqrt3 = np.sqrt(3)/2

        cost = np.cos(edgeFaceOrientation)
        sint = np.sin(edgeFaceOrientation)

        xc = x -side/2
        yc = y -side * (1 - 1/np.sqrt(2))

        frontBlock = self.create_block(name, [
            Point(x-side/2, y-pitch/2, zmin),
            Point(x+distanceCenterToEdge, y-pitch/2, zmin),
            Point(x+distanceCenterToEdge, y + 2*distanceCenterToEdge * (1 - 1/np.sqrt(2)), zmin),
            Point(xc, yc, zmin),
            Point(x-side/2, y-pitch/2, zmax),
            Point(x+distanceCenterToEdge, y-pitch/2, zmax),
            Point(x+distanceCenterToEdge, y + 2*distanceCenterToEdge * (1 - 1/np.sqrt(2)), zmax),
            Point(xc, yc, zmax),
        ], nr, nt, nz)

        frontBlock.translate(dx=-x, dy=-y)
        frontBlock.rotateZ(theta=edgeFaceOrientation)
        frontBlock.translate(dx=x, dy=y)

        wedgeBlock = self.add_left(frontBlock, name, [
            Point(x - side*cost, y -side*sint, zmin),
            Point(frontBlock.points[3].x, frontBlock.points[3].y, zmin),
            Point(x - side*cost, y -side*sint, zmax),
            Point(frontBlock.points[3].x, frontBlock.points[3].y, zmax),
        ], nx=nt)

        dx = - side + (side/2 + distanceCenterToEdge)/2
        dy = (side/2 + distanceCenterToEdge) * halfSqrt3
        x2 = x + dx*cost - dy*sint
        y2 = y + dx*sint + dy*cost
        backBlock = self.add_left(wedgeBlock, name, [
            Point(x2, y2, zmin),
            frontBlock.points[2],
            Point(x2, y2, zmax),
            frontBlock.points[6],
        ], nx=nr)


        if (isAddAllBC):
            idxFace = len(self.faces)

            topFace = Face(f"{name}Top_{idxFace}")
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [frontBlock, backBlock, wedgeBlock]:
                topFace.add_sub_face(block.topFace())
                botFace.add_sub_face(block.bottomFace())

            wallFaceFront = Face(f"{name}WallFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(frontBlock.frontFace())
            wallFaceRight = Face(f"{name}WallRight_{idxFace}", boundaryType='wall')
            wallFaceRight.add_sub_face(frontBlock.rightFace())
            wallFaceBack = Face(f"{name}WallBack_{idxFace}", boundaryType='wall')
            wallFaceBack.add_sub_face(backBlock.leftFace())
            wallFaceLeft = Face(f"{name}WallLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(backBlock.frontFace())
            wallFaceEdge = Face(f"{name}WallEdge_{idxFace}", boundaryType='wall')
            wallFaceEdge.add_sub_face(wedgeBlock.frontFace())

            internalFace1 = Face(f"{name}Internal1_{idxFace}", boundaryType='int')
            internalFace1.add_sub_face(frontBlock.backFace())
            internalFace2 = Face(f"{name}Internal2_{idxFace}", boundaryType='int')
            internalFace2.add_sub_face(backBlock.backFace())

            self.mergePatchPairs.append((internalFace1, internalFace2))

            self.add_boundary(topFace)
            self.add_boundary(botFace)
            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceRight)
            self.add_boundary(wallFaceBack)
            self.add_boundary(wallFaceLeft)
            self.add_boundary(wallFaceEdge)
            self.add_boundary(internalFace1)
            self.add_boundary(internalFace2)

        return(frontBlock, backBlock, wedgeBlock)


    def create_triangular_channel(
            self,
            name: str,
            lowZ: float, highZ: float,
            pitch: float,
            radius: float,
            thetaZ: float=0,
            x: float=0, y: float=0,
            nx: int=1,
            ny: int=1,
            nz: int=1,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
        ):
        """
        Parameters
        ----------
        thetaZ : float
            Rotate block along the Z-axis in rad (default 0)

        Return
        ------
            frontRightBlock, frontLeftBlock, leftBlock, rightBlock,
            backLeftBlock, backRightBlock
        """
        sqrt3 = np.sqrt(3)

        h = pitch/(sqrt3*2)
        d = sqrt3*pitch/2

        # Block 1
        frontRightBlock = self.create_block(name, [
            Point(x, y - h, lowZ),
            Point(x + pitch/2 - radius, y - h, lowZ),
            Point(x + pitch/2 - radius*sqrt3/2, y - h + radius/2, lowZ),
            Point(x, y, lowZ),
            Point(x, y - h, highZ),
            Point(x + pitch/2 - radius, y - h, highZ),
            Point(x + pitch/2 - radius*sqrt3/2, y - h + radius/2, highZ),
            Point(x, y, highZ),
        ], nx=nx, ny=ny, nz=nz)

        # Block 2
        frontLeftBlock = self.add_left(frontRightBlock, name, [
            Point(x - pitch/2 + radius, y - h, lowZ),
            Point(x - pitch/2 + radius*sqrt3/2, y - h + radius/2, lowZ),
            Point(x - pitch/2 + radius, y - h, highZ),
            Point(x - pitch/2 + radius*sqrt3/2, y - h + radius/2, highZ),
        ], nx=nx)

        # Block 3
        leftBlock = self.add_back(frontLeftBlock, name, [
            Point(x - pitch/2 + pitch/2/2, y - h + pitch/2 * sqrt3/2, lowZ),
            Point(x - pitch/2 + radius/2, y - h + radius*sqrt3/2, lowZ),
            Point(x - pitch/2 + pitch/2/2, y - h + pitch/2 * sqrt3/2, highZ),
            Point(x - pitch/2 + radius/2, y - h + radius*sqrt3/2, highZ),
        ], ny=ny)

        # Block 4
        rightBlock = self.add_back(frontRightBlock, name, [
            Point(x + pitch/2 - radius/2, y - h + radius*sqrt3/2, lowZ),
            Point(x + pitch/2 - pitch/2/2, y - h + pitch/2 * sqrt3/2, lowZ),
            Point(x + pitch/2 - radius/2, y - h + radius*sqrt3/2, highZ),
            Point(x + pitch/2 - pitch/2/2, y - h + pitch/2 * sqrt3/2, highZ),
        ], ny=ny)

        # Block 5
        backLeftBlock = self.add_right(leftBlock, name, [
            Point(x, y + d-h-radius, lowZ),
            Point(x - radius/2, y + d-h-radius*sqrt3/2, lowZ),
            Point(x, y + d-h-radius, highZ),
            Point(x - radius/2, y + d-h-radius*sqrt3/2, highZ),
        ], nx=nx)

        # Block 6
        backRightBlock = self.add_left(rightBlock, name, [
            Point(x , y + d-h-radius, lowZ),
            Point(x + radius/2, y + d-h-radius*sqrt3/2, lowZ),
            Point(x , y + d-h-radius, highZ),
            Point(x + radius/2, y + d-h-radius*sqrt3/2, highZ),
        ], nx=nx)

        frontRightBlock.add_edge_arc(1, 2, x=x + pitch/2, y=y - h, isOrigin=True)
        frontRightBlock.add_edge_arc(5, 6, x=x + pitch/2, y=y - h, isOrigin=True)
        frontLeftBlock.add_edge_arc(0, 3, x=x - pitch/2, y=y - h, isOrigin=True)
        frontLeftBlock.add_edge_arc(4, 7, x=x - pitch/2, y=y - h, isOrigin=True)
        leftBlock.add_edge_arc(0, 3, x=x - pitch/2, y=y - h, isOrigin=True)
        leftBlock.add_edge_arc(4, 7, x=x - pitch/2, y=y - h, isOrigin=True)
        rightBlock.add_edge_arc(1, 2, x=x + pitch/2, y=y - h, isOrigin=True)
        rightBlock.add_edge_arc(5, 6, x=x + pitch/2, y=y - h, isOrigin=True)
        backLeftBlock.add_edge_arc(1, 2, x=x, y=y+d-h, isOrigin=True)
        backLeftBlock.add_edge_arc(5, 6, x=x, y=y+d-h, isOrigin=True)
        backRightBlock.add_edge_arc(0, 3, x=x, y=y+d-h, isOrigin=True)
        backRightBlock.add_edge_arc(4, 7, x=x, y=y+d-h, isOrigin=True)

        # Rotate all points
        points = self.get_unique_points([
            frontRightBlock, frontLeftBlock, leftBlock, rightBlock,
            backLeftBlock, backRightBlock
        ], withEdge=True)
        for point in points:
            point.translate(dx=-x, dy=-y)
            point.rotateZ(theta=thetaZ)
            point.translate(dx=x, dy=y)


        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")

            for block in [
                frontRightBlock, frontLeftBlock, leftBlock, rightBlock,
                backLeftBlock, backRightBlock
            ]:
                topFace.add_sub_face(block.topFace())

            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")

            for block in [
                frontRightBlock, frontLeftBlock, leftBlock, rightBlock,
                backLeftBlock, backRightBlock
            ]:
                botFace.add_sub_face(block.bottomFace())

            self.add_boundary(botFace)

        if (isAddAllBC):
            wallFaceFront = Face(f"{name}WallFluidFront_{idxFace}", boundaryType='wall')
            wallFaceFront.add_sub_face(frontLeftBlock.frontFace())
            wallFaceFront.add_sub_face(frontRightBlock.frontFace())
            wallFaceRight = Face(f"{name}WallFluidRight_{idxFace}", boundaryType='wall')
            wallFaceRight.add_sub_face(rightBlock.backFace())
            wallFaceRight.add_sub_face(backRightBlock.backFace())
            wallFaceLeft = Face(f"{name}WallFluidLeft_{idxFace}", boundaryType='wall')
            wallFaceLeft.add_sub_face(leftBlock.backFace())
            wallFaceLeft.add_sub_face(backLeftBlock.backFace())
            wallFaceHoleLeft = Face(f"{name}WallHoleLeft_{idxFace}", boundaryType='wall')
            wallFaceHoleLeft.add_sub_face(leftBlock.leftFace())
            wallFaceHoleLeft.add_sub_face(frontLeftBlock.leftFace())
            wallFaceHoleRight = Face(f"{name}WallHoleRight_{idxFace}", boundaryType='wall')
            wallFaceHoleRight.add_sub_face(rightBlock.rightFace())
            wallFaceHoleRight.add_sub_face(frontRightBlock.rightFace())
            wallFaceHoleBack = Face(f"{name}WallHoleBack_{idxFace}", boundaryType='wall')
            wallFaceHoleBack.add_sub_face(backLeftBlock.rightFace())
            wallFaceHoleBack.add_sub_face(backRightBlock.leftFace())

            internalFace1 = Face(f"{name}Internal1_{idxFace}", boundaryType='int')
            internalFace1.add_sub_face(backRightBlock.frontFace())
            internalFace2 = Face(f"{name}Internal2_{idxFace}", boundaryType='int')
            internalFace2.add_sub_face(backLeftBlock.frontFace())

            # self.mergePatchPairs.append((internalFace1, internalFace2))

            self.add_boundary(wallFaceFront)
            self.add_boundary(wallFaceRight)
            self.add_boundary(wallFaceLeft)
            self.add_boundary(wallFaceHoleLeft)
            self.add_boundary(wallFaceHoleRight)
            self.add_boundary(wallFaceHoleBack)
            self.add_boundary(internalFace1)
            self.add_boundary(internalFace2)

        return(
            frontRightBlock, frontLeftBlock, leftBlock, rightBlock,
            backLeftBlock, backRightBlock
        )


    def add_pipe_1D_from_direction(
            self,
            name: str,
            originPosition: Vector | Block,
            direction: Vector,
            length: float,
            equivalentHydraulicDiameter: float,
            n: int = 1,
            elbowRadius: float = 0,
            isAddBoundaryConditions: bool = False,
            originPositionOutletFaceName: str = 'top',
            isCustomNames: bool = False,
            inletCustomName: str = None,
            outletCustomName: str = None,
            loss_coeff: float = 0,
        ) -> Block:
        """
        Create a 1D square pipe starting from an origin position and extending
        along a direction.

        Parameters
        ----------
        name : str
            Name of the pipe
        originPosition : Vector | Block
            Origin point as a vector or as a Block. If Block, the origin point
            is computed as the barycenter of the top face.
        direction : Vector
            Direction of the pipe, can be unnormalized
        length : float
            Length of the pipe
        equivalentHydraulicDiameter : float
            Equivalent hydraulic diameter of a cylindrical pipe. Size of the
            square computed to conserve cross-section flow area as:

                `side = sqrt(pi) * eqDh`

        n: int
            Number cells along the pipe (default `1`)
        elbowRadius : float
            Offset the pipe knowing the elbow curvature radius and if
            `originPosition` is a `Block` (default `0`).
        isAddBoundaryConditions : bool
            If `True`, set left, right, front and back faces to `empty` BC
            (default `False`). If `originPosition` is a `Block`, connect the
            target block to the new pipe via the `connectPipes` or
            `connect_pipes_custom_names` method.
        originPositionOutletFaceName : str
            Facename of the origin block to attach the BC (default `top`).
        isCustomNames : bool
            If `True`, use custom cyclic patch names via connect_pipes_custom_names.
        inletCustomName : str
            Custom name for the inlet patch (default `None` → automatic).
        outletCustomName : str
            Custom name for the outlet patch (default `None` → automatic).

        Return
        ------
            (block)
        """
        check_type("originPosition", originPosition, (Vector, Block))
        check_type("direction", direction, Vector)
        check_type("length", length, (float, int))
        check_type("equivalentHydraulicDiameter", equivalentHydraulicDiameter, (float, int))
        check_type("n", n, int)
        check_positive("n", n)
        check_type("elbowRadius", elbowRadius, (float, int))
        check_positive("elbowRadius", elbowRadius)
        check_type("originPositionOutletFaceName", originPositionOutletFaceName, str)
        check_value("originPositionOutletFaceName", originPositionOutletFaceName, _FACE_NAME_TYPES)
        check_type("isCustomNames", isCustomNames, bool)

        connectingBlock = originPosition
        offset = 0

        # Recompute origin position and offset knowing the elbow radius
        if isinstance(connectingBlock, Block):
            pipe1outletFace = connectingBlock.get_face(originPositionOutletFaceName)
            originPosition = connectingBlock.get_face_barycenter(pipe1outletFace)
            connectingBlockDir = connectingBlock.get_face_normal(originPositionOutletFaceName)

            theta = np.arccos(connectingBlockDir.dot(direction) / (connectingBlockDir.norm() * direction.norm()))
            offset = elbowRadius * np.tan(theta / 2)

            connectingBlockDir.normalize(offset)
            originPosition += connectingBlockDir

        # Conserve cross-section flow area between a square and circle
        halfDh = np.sqrt(np.pi)*equivalentHydraulicDiameter / 4

        x, y, z = originPosition.x, originPosition.y, originPosition.z
        direction.normalize()
        dx = (length + 2 * offset) * direction.x
        dy = (length + 2 * offset) * direction.y
        dz = (length + 2 * offset) * direction.z

        theta = np.arccos(direction.z)
        phi = np.arctan2(direction.y, direction.x)

        # Create the block at the origin
        block = self.create_block(name, [
            Point(-halfDh, -halfDh, -length/2),
            Point(+halfDh, -halfDh, -length/2),
            Point(+halfDh, +halfDh, -length/2),
            Point(-halfDh, +halfDh, -length/2),
            Point(-halfDh, -halfDh, +length/2),
            Point(+halfDh, -halfDh, +length/2),
            Point(+halfDh, +halfDh, +length/2),
            Point(-halfDh, +halfDh, +length/2),
        ], nx=1, ny=1, nz=n)

        # Rotate all points and place to final position
        points = self.get_unique_points([block], withEdge=True)
        for point in points:
            point.rotateY(theta=-theta)
            point.rotateZ(theta=phi)
            point.translate(dx=x + dx / 2, dy=y + dy / 2, dz=z + dz / 2)

        if isAddBoundaryConditions:
            # 'block' is always from bottom to top
            self.pipeWallBC.add_sub_face(block.leftFace())
            self.pipeWallBC.add_sub_face(block.rightFace())
            self.pipeWallBC.add_sub_face(block.frontFace())
            self.pipeWallBC.add_sub_face(block.backFace())

            if isinstance(connectingBlock, Block):
                if isCustomNames:
                    self.connect_pipes_custom_names(
                        pipe1=connectingBlock,
                        pipe2=block,
                        elbowRadius=elbowRadius,
                        pipe1outletFaceName=originPositionOutletFaceName,
                        pipe2inletFaceName='bottom',  # default same as connectPipes
                        customOutletName=outletCustomName or f"{connectingBlock.name}_outletAMI",
                        customInletName=inletCustomName or f"{name}_inletAMI",
                        loss_coeff=loss_coeff,
                    )
                else:
                    self.connect_pipes(
                        pipe1=connectingBlock,
                        pipe2=block,
                        elbowRadius=elbowRadius,
                        pipe1outletFaceName=originPositionOutletFaceName,
                        loss_coeff=loss_coeff,
                    )

        return block



    def add_pipe_1D_from_2points(
            self,
            name: str,
            originPosition: Vector | Block,
            finalPosition: Vector | Block,
            equivalentHydraulicDiameter: float,
            n: int=1,
            elbowRadius: float=0,
            isAddBoundaryConditions: bool=False,
            originPositionOutletFaceName: str='top',
            finalPositionInletFaceName: str='bottom',
            tolerance: float=1e-12
        ) -> Block:
        """
        Create a 1D square pipe between two points. The length is automatically
        computed. Works analytically in U-shape curve and numerically in S-shape
        curve.

        Parameters
        ----------
        name : str
            Name of the pipe
        originPosition : Vector | Block
            Origin point as a vector or as a Block. If Block, the origin point
            is computed as the barycenter of the top face.
        finalPosition: Vector | Block
            Final point as a vector or as a Block. If Block, the final point
            is computed as the barycenter of the bottom face.
        equivalentHydraulicDiameter : float
            Equivalent hydraulic diameter of a cylindrical pipe. Size of the
            square computed to conserve cross-section flow area as
            s = sqrt(pi) * eqDh / 2
        n: int
            Number cells along the pipe (default `1`)
        elbowRadius : float
            Offset the pipe knowing the elbow curvature radius (default `0`).
        isAddBoundaryConditions : bool
            If `True`, set left, right, front and back face to `empty` BC.
            If `True` and `finalPosition` is a `Block`, connect the new pipe to
            `finalPosition` block. Can be used to close loop.
        originPositionOutletFaceName : str
            Facename of the origin block to attach the BC (default `top`).
        finalPositionInletFaceName : str
            Facename of the new pipe block to attach the BC (default `bottom`).
        tolerance : float
            Tolerance when solving for connecting two pipes in S-shape
            (default 1e-12).

        Return
        ------
            (block)
        """
        check_type("originPosition", originPosition, (Vector, Block))
        check_type("finalPosition", finalPosition, (Vector, Block))
        check_type("originPositionOutletFaceName", originPositionOutletFaceName, str)
        check_value("originPositionOutletFaceName", originPositionOutletFaceName, _FACE_NAME_TYPES)
        check_type("finalPositionInletFaceName", finalPositionInletFaceName, str)
        check_value("finalPositionInletFaceName", finalPositionInletFaceName, _FACE_NAME_TYPES)


        # Extract origin position as a vector
        if (isinstance(originPosition, Vector)):
            originPositionVec = originPosition
        elif (isinstance(originPosition, Block)):
            pipe1outletFace = originPosition.get_face(originPositionOutletFaceName)
            originPositionVec = originPosition.get_face_barycenter(pipe1outletFace)

        # Extract final position as a vector
        if (isinstance(finalPosition, Vector)):
            finalPositionVec = finalPosition
        elif (isinstance(finalPosition, Block)):
            pipe2inletFace = finalPosition.get_face(finalPositionInletFaceName)
            finalPositionVec = finalPosition.get_face_barycenter(pipe2inletFace)

        direction: Vector = finalPositionVec - originPositionVec

        # Recompute direction if both origin and final position come from Block
        # Suppose the same elbow radius
        if (isinstance(originPosition, Block) and isinstance(finalPosition, Block)):
            # pipe1inletFace = originPosition.get_opposite_face(originPositionOutletFaceName)
            # pipe2outletFace = finalPosition.get_opposite_face(finalPositionInletFaceName)
            # pipe1Inlet = originPosition.get_face_barycenter(pipe1inletFace)
            # pipe2Outlet = finalPosition.get_face_barycenter(pipe2outletFace)

            # originDir = originPositionVec - pipe1Inlet
            # finalDir = pipe2Outlet - finalPositionVec
            originDir = originPosition.get_face_normal(originPositionOutletFaceName)
            finalDir = finalPosition.get_face_normal(finalPositionInletFaceName)

            rotationAxisOrigin = direction.cross(originDir)
            rotationAxisFinal = direction.cross(finalDir)

            isUshape = rotationAxisOrigin.dot(rotationAxisFinal) > 0

            R1 = rotationAxisOrigin.cross(originDir)
            R1.normalize(elbowRadius)
            R2 = rotationAxisFinal.cross(finalDir)
            R2.normalize(elbowRadius)

            if (isUshape):
                direction = direction + R1 + R2
            else:
                R1p = copy(R1)

                newDirTemp = direction + R1 + R2 - R1p - R1p

                isSshapePositive = newDirTemp.cross(finalDir).y > 0

                for i in range(10000):
                    if (isSshapePositive):
                        newdir = direction + R1 + R2 - R1p - R1p
                    else:
                        newdir = direction + R1 + R2 + R1p + R1p

                    costheta = R1p.dot(newdir) / (R1p.norm() * newdir.norm())

                    R1p.rotateY(0.1*costheta)

                    if (abs(costheta) < tolerance):
                        break

                direction = newdir

        length = direction.norm()

        block = self.add_pipe_1D_from_direction(
            name=name,
            originPosition=originPosition,
            direction=direction,
            length=length,
            equivalentHydraulicDiameter=equivalentHydraulicDiameter,
            n=n,
            elbowRadius=elbowRadius,
            isAddBoundaryConditions=isAddBoundaryConditions,
            originPositionOutletFaceName=originPositionOutletFaceName
        )

        if (isAddBoundaryConditions and isinstance(finalPosition, Block)):
            self.connect_pipes(
                pipe1=block,
                pipe2=finalPosition,
                elbowRadius=elbowRadius,
                pipe1outletFaceName='top', # 'block' is always oriented from bottom to top
                pipe2inletFaceName=finalPositionInletFaceName
            )

        return(block)


    def connect_pipes(
            self,
            pipe1: Block,
            pipe2: Block,
            elbowRadius: float = 0,
            pipe1outletFaceName: str = 'top',
            pipe2inletFaceName: str = 'bottom',
            loss_coeff: float = 0,
        ) -> None:
        """
        Connect two pipes, i.e `pipe1` outlet to `pipe2` inlet. Create a cyclic
        boundary condition.

        Parameters
        ----------
        pipe1 : Block
            Block to connect
        pipe2 : Block
            Block to connect
        elbowRadius : float
            Offset the pipe knowing the elbow curvature radius (default `0`).
        pipe1outletFaceName : str
            Name of the face to connect the `pipe1` (default `'top'`).
            Options: (`top`, `bottom`, `left`, `right`, `front`, `back`).
        pipe2inletFaceName : str
            Name of the face to connect the `pipe2` (default `'bottom'`).
            Options: (`top`, `bottom`, `left`, `right`, `front`, `back`).
        """
        check_type("pipe1", pipe1, Block)
        check_type("pipe2", pipe2, Block)
        check_type("elbowRadius", elbowRadius, (float, int))
        check_type("pipe1outletFaceName", pipe1outletFaceName, str)
        check_type("pipe2inletFaceName", pipe2inletFaceName, str)
        check_value("pipe1outletFaceName", pipe1outletFaceName, _FACE_NAME_TYPES)
        check_value("pipe2inletFaceName", pipe2inletFaceName, _FACE_NAME_TYPES)

        # Extract faces
        pipe1outletFace = pipe1.get_face(pipe1outletFaceName)
        pipe2inletFace = pipe2.get_face(pipe2inletFaceName)

        # Compute barycenters
        pipe1Outlet = pipe1.get_face_barycenter(pipe1outletFace)
        pipe2Inlet = pipe2.get_face_barycenter(pipe2inletFace)

        # Compute directions
        dir1 = pipe1.get_face_normal(pipe1outletFaceName)
        dir2 = -pipe2.get_face_normal(pipe2inletFaceName)

        # Check alignment using dot product
        dir1.normalize()
        dir2.normalize()
        dot_product = dir1.dot(dir2)
        aligned = abs(dot_product - 1.0) < 1e-6 or abs(dot_product + 1.0) < 1e-6

        if aligned:
            # === TRANSLATIONAL CYCLIC ===
            separationVector = pipe2Inlet - pipe1Outlet

            inlet = FaceCyclic(
                name=f"{pipe1.name}_outletAMI",
                neighbourPatch=f"{pipe2.name}_inletAMI",
                transform="translational",
                separationVector=separationVector
            )
            inlet.add_sub_face(pipe1outletFace)

            outlet = FaceCyclic(
                name=f"{pipe2.name}_inletAMI",
                neighbourPatch=f"{pipe1.name}_outletAMI",
                transform="translational",
                separationVector=-separationVector
            )
            outlet.add_sub_face(pipe2inletFace)

        else:
            # === ROTATIONAL CYCLIC ===
            rotationAxis1 = dir2.cross(dir1)
            rotationAxis2 = dir1.cross(dir2)
            rotationAxis1.normalize()
            rotationAxis2.normalize()

            if elbowRadius == 0:
                rotationCentre = pipe1Outlet
            else:
                R1 = dir1.cross(rotationAxis1)
                R1.normalize(elbowRadius)
                rotationCentre = pipe1Outlet + R1

            inlet = FaceCyclic(
                name=f"{pipe1.name}_outletAMI",
                neighbourPatch=f"{pipe2.name}_inletAMI",
                transform="rotational",
                rotationAxis=rotationAxis1,
                rotationCentre=rotationCentre
            )
            inlet.add_sub_face(pipe1outletFace)

            outlet = FaceCyclic(
                name=f"{pipe2.name}_inletAMI",
                neighbourPatch=f"{pipe1.name}_outletAMI",
                transform="rotational",
                rotationAxis=rotationAxis2,
                rotationCentre=rotationCentre
            )
            outlet.add_sub_face(pipe2inletFace)

        self.add_boundary(inlet)
        self.add_boundary(outlet)

        self._1dth_connections.append({
            'outlet_patch': inlet.name,   # pipe1 outlet (confusingly named 'inlet' in local scope)
            'inlet_patch':  outlet.name,  # pipe2 inlet
            'from_pipe': pipe1.name,
            'from_face': pipe1outletFaceName,
            'to_pipe': pipe2.name,
            'to_face': pipe2inletFaceName,
            'loss_coeff': loss_coeff,
        })

    def createPipeBranch(
        self,
        originPipe: Block,
        branches: list[dict],
        isAddBoundaryConditions: bool = False,
        originOutletFaceName: str = 'top'
    ) -> list[Block]:
        """
        Create N branching pipes from a single origin pipe.

        Parameters
        ----------
        originPipe : Block
            The pipe block from which the branches originate.
        branches : list of dict
            Each dict must contain:
                - name: str
                - direction: Vector
                - length: float
                - equivalentHydraulicDiameter: float
                - elbowRadius: float
                - n: int (optional, default 1)
        isAddBoundaryConditions : bool
            Whether to add wall boundary conditions and connect pipes.
        originOutletFaceName : str
            Face name of the origin pipe to branch from.

        Returns
        -------
        list[Block]
            The list of newly created pipe blocks.
        """
        createdPipes = []

        for branch in branches:
            name = branch["name"]
            direction = branch["direction"]
            length = branch["length"]
            dh = branch["equivalentHydraulicDiameter"]
            elbow = branch["elbowRadius"]
            n = branch.get("n", 1)

            newPipe = self.addPipe1DFromDirection(
                name=name,
                originPosition=originPipe,
                direction=direction,
                length=length,
                equivalentHydraulicDiameter=dh,
                n=n,
                elbowRadius=elbow,
                isAddBoundaryConditions=False,
                originPositionOutletFaceName=originOutletFaceName
            )

            createdPipes.append(newPipe)

            if isAddBoundaryConditions:
                self.pipeWallBC.add_sub_face(newPipe.leftFace())
                self.pipeWallBC.add_sub_face(newPipe.rightFace())
                self.pipeWallBC.add_sub_face(newPipe.frontFace())
                self.pipeWallBC.add_sub_face(newPipe.backFace())

                self.connect_pipes_custom_names(
                    pipe1=originPipe,
                    pipe2=newPipe,
                    elbowRadius=elbow,
                    pipe1outletFaceName=originOutletFaceName,
                    pipe2inletFaceName='bottom',
                    customOutletName=f"{originPipe.name}to{name}_outletAMI",
                    customInletName=f"{name}_inletAMI"
                )

        return createdPipes



    # def reconnectBranchedToFinal(
    #     self,
    #     remainingBranches: list,
    #     firstIntermediate: 'Block',
    #     finalPipe: 'Block',
    #     intermediatePipeSpecs: list,
    #     elbowRadius: float = 0.0
    # ) -> list[Block]:
    #     """
    #     Reconnect branched pipes to the final pipe via new intermediate pipes.
    #     Returns the list of newly created intermediate pipes.

    #     Parameters
    #     ----------
    #     remainingBranches : list[Block]
    #         List of branch pipes that still need to reach the final pipe.
    #     firstIntermediate : Block
    #         The first intermediate pipe (already created by the user).
    #     finalPipe : Block
    #         The final pipe (already created by the user).
    #     intermediatePipeSpecs : list[dict]
    #         List of specs for the intermediate pipes to create for each remaining branch:
    #         [
    #             {"name": str, "length": float, "direction": Vector, "equivalentHydraulicDiameter": float, "n": int, "elbowRadius": float},
    #             ...
    #         ]
    #     elbowRadius : float
    #         Default elbow radius.
    #     """
    #     createdIntermediates = []

    #     # Step 1: connect first intermediate → final pipe
    #     self.connect_pipes_custom_names(
    #         pipe1=firstIntermediate,
    #         pipe2=finalPipe,
    #         customOutletName=f"{firstIntermediate.name}_outletAMI",
    #         customInletName=f"{finalPipe.name}from{firstIntermediate.name}_inletAMI",
    #         pipe1outletFaceName='top',
    #         pipe2inletFaceName='bottom',
    #         elbowRadius=elbowRadius
    #     )

    #     # Step 2: add wall BCs to final pipe
    #     self.pipeWallBC.add_sub_face(finalPipe.leftFace())
    #     self.pipeWallBC.add_sub_face(finalPipe.rightFace())
    #     self.pipeWallBC.add_sub_face(finalPipe.frontFace())
    #     self.pipeWallBC.add_sub_face(finalPipe.backFace())

    #     # Step 3: loop over remaining branches
    #     for branch, spec in zip(remainingBranches, intermediatePipeSpecs):
    #         # create intermediate pipe between branch and final
    #         intermediate = self.addPipe1DFrom2Points(
    #             name=spec["name"],
    #             originPosition=branch,
    #             finalPosition=finalPipe,
    #             equivalentHydraulicDiameter=spec["equivalentHydraulicDiameter"],
    #             n=spec["n"],
    #             elbowRadius=spec.get("elbowRadius", elbowRadius),
    #             isAddBoundaryConditions=False
    #         )

    #         createdIntermediates.append(intermediate)

    #         # normal connect branch → intermediate
    #         self.connectPipes(branch, intermediate, elbowRadius=elbowRadius)

    #         # custom connect intermediate → final pipe
    #         self.connect_pipes_custom_names(
    #             pipe1=intermediate,
    #             pipe2=finalPipe,
    #             customOutletName=f"{intermediate.name}_outletAMI",
    #             customInletName=f"{finalPipe.name}from{intermediate.name}_inletAMI",
    #             pipe1outletFaceName='top',
    #             pipe2inletFaceName='bottom',
    #             elbowRadius=elbowRadius
    #         )

    #         # add wall BCs to intermediate pipe
    #         self.pipeWallBC.add_sub_face(intermediate.leftFace())
    #         self.pipeWallBC.add_sub_face(intermediate.rightFace())
    #         self.pipeWallBC.add_sub_face(intermediate.frontFace())
    #         self.pipeWallBC.add_sub_face(intermediate.backFace())

    #     return createdIntermediates

    def connect_pipes_custom_names(
        self,
        pipe1: Block,
        pipe2: Block,
        elbowRadius: float = 0,
        pipe1outletFaceName: str = 'top',
        pipe2inletFaceName: str = 'bottom',
        customOutletName: str = None,
        customInletName: str = None,
        loss_coeff: float = 0,
    ) -> None:
        """
        Connect two pipes with custom cyclic patch names to avoid duplication.

        CHANGES:
        - Accepts both customOutletName and customInletName
        - Applies patch names to the correct owning blocks
        """
        check_type("pipe1", pipe1, Block)
        check_type("pipe2", pipe2, Block)
        check_type("elbowRadius", elbowRadius, (float, int))
        check_type("pipe1outletFaceName", pipe1outletFaceName, str)
        check_type("pipe2inletFaceName", pipe2inletFaceName, str)
        check_value("pipe1outletFaceName", pipe1outletFaceName, _FACE_NAME_TYPES)
        check_value("pipe2inletFaceName", pipe2inletFaceName, _FACE_NAME_TYPES)

        pipe1outletFace = pipe1.get_face(pipe1outletFaceName)
        pipe2inletFace = pipe2.get_face(pipe2inletFaceName)

        pipe1Outlet = pipe1.get_face_barycenter(pipe1outletFace)
        pipe2Inlet = pipe2.get_face_barycenter(pipe2inletFace)

        dir1 = pipe1.get_face_normal(pipe1outletFaceName)
        dir2 = -pipe2.get_face_normal(pipe2inletFaceName)

        dir1.normalize()
        dir2.normalize()
        dot_product = dir1.dot(dir2)
        aligned = abs(dot_product - 1.0) < 1e-6 or abs(dot_product + 1.0) < 1e-6

        if aligned:
            separationVector = pipe2Inlet - pipe1Outlet

            inlet = FaceCyclic(
                name=customOutletName,
                neighbourPatch=customInletName,
                transform="translational",
                separationVector=separationVector
            )
            inlet.add_sub_face(pipe1outletFace)

            outlet = FaceCyclic(
                name=customInletName,
                neighbourPatch=customOutletName,
                transform="translational",
                separationVector=-separationVector
            )
            outlet.add_sub_face(pipe2inletFace)

        else:
            rotationAxis1 = dir2.cross(dir1)
            rotationAxis2 = dir1.cross(dir2)
            rotationAxis1.normalize()
            rotationAxis2.normalize()

            if elbowRadius == 0:
                rotationCentre = pipe1Outlet
            else:
                R1 = dir1.cross(rotationAxis1)
                R1.normalize(elbowRadius)
                rotationCentre = pipe1Outlet + R1

            inlet = FaceCyclic(
                name=customOutletName,
                neighbourPatch=customInletName,
                transform="rotational",
                rotationAxis=rotationAxis1,
                rotationCentre=rotationCentre
            )
            inlet.add_sub_face(pipe1outletFace)

            outlet = FaceCyclic(
                name=customInletName,
                neighbourPatch=customOutletName,
                transform="rotational",
                rotationAxis=rotationAxis2,
                rotationCentre=rotationCentre
            )
            outlet.add_sub_face(pipe2inletFace)

        self.add_boundary(inlet)
        self.add_boundary(outlet)

        self._1dth_connections.append({
            'outlet_patch': customOutletName,
            'inlet_patch':  customInletName,
            'from_pipe': pipe1.name,
            'from_face': pipe1outletFaceName,
            'to_pipe': pipe2.name,
            'to_face': pipe2inletFaceName,
            'loss_coeff': loss_coeff,
        })

    def create_pipe_cylindrical_manifold_along_z(
            self,
            name: str,
            nEntries: int,
            innerRadius: float,
            outerRadius: float,
            equivalentHydraulicDiameter: float,
            lowZ: float=None,
            highZ: float=None,
            angleStart: float=0,
            x: float=0,
            y: float=0,
            nr: int=1,
            nt: int=1,
            isAddGap: bool=False
        ) -> list[Block]:
        """
        Create a cylindrical ring with `nEntries` for pipes. The face to attach
        the pipes is the `front` face. The pipe size is computed using the
        `equivalentHydraulicDiameter`. Between each pipe entry is an
        intermediate arc with `nt` azimutal cells discretization.

        Parameters
        ----------
        equivalentHydraulicDiameter : float
            Equivalent hydraulic diameter of a cylindrical pipe. Size of the
            square computed to conserve cross-section flow area as:

                `side = sqrt(pi) * eqDh`

        angleStart : float
            Angle start in degrees (default `0`).
        nr : int
            Number of cells radially (default `1`).
        nt : int
            Number of cells azimutally for the intermediate arcs (default `1`).
        isAddGap : bool
            If `True`, add a gap at regular interval between the pipes entry of
            the equivalent size of the eqDh (default `False`). If `False`, stich
            all the blocks without gaps in between.

        Return
        ------
        Return a list Block with the first element being the first pipe entry
        block directed toward the `+y` direction (or offset by `angleStart`).
        """
        check_type("name", name, str)
        check_type("nEntries", nEntries, int)
        check_type("innerRadius", innerRadius, (float, int))
        check_type("outerRadius", outerRadius, (float, int))
        check_type("equivalentHydraulicDiameter", equivalentHydraulicDiameter, (float, int))
        check_type("lowZ", lowZ, (float, int), none_ok=True)
        check_type("highZ", highZ, (float, int), none_ok=True)
        check_type("angleStart", angleStart, (float, int))
        check_type("x", x, (float, int))
        check_type("y", y, (float, int))
        check_type("nr", nr, int)
        check_type("nt", nt, int)
        if ((lowZ is None and highZ is None) or (lowZ is not None and highZ is not None)):
            msg = "Provide either 'lowZ' or 'highZ'"
            raise ValueError(msg)

        halfDh = np.sqrt(np.pi) * equivalentHydraulicDiameter/2

        anglePipe = 2*np.arcsin(np.sqrt(np.pi)*equivalentHydraulicDiameter / (2*outerRadius)) * 180/np.pi
        angleSection = (360 - nEntries*anglePipe)/nEntries

        if (highZ is None):
            highZ = lowZ + 2*halfDh
        elif (lowZ is None):
            lowZ = highZ - 2*halfDh

        if (isAddGap):
            blocks = []
            for i in range(nEntries):
                arc = self.create_ring_sector_along_z(
                    name=f"{name}_pipe{i}",
                    innerRadius=innerRadius, outerRadius=outerRadius,
                    angleStart=angleStart - anglePipe/2 + i*360/nEntries, angleArc=anglePipe,
                    lowZ=lowZ, highZ=highZ,
                    nr=nr, nt=1, nz=1,
                    x=x, y=y
                )
                blocks.append(arc)

            angleInnerPipe = 2*np.arcsin(np.sqrt(np.pi)*equivalentHydraulicDiameter / (2*innerRadius)) * 180/np.pi
            angleSection = (360/nEntries - anglePipe - angleInnerPipe)/2

            for arc in blocks[:nEntries]:
                arc1 = self.extrude_normal_arc(
                    arc, 'right', name, angleSection, arcCenter=Vector(x, y, 0), nt=nt
                )
                arc2 = self.extrude_normal_arc(
                    arc, 'left', name, -angleSection, arcCenter=Vector(x, y, 0), nt=nt
                )
                blocks.append(arc1)
                blocks.append(arc2)

            return(blocks)

        # No gaps
        firstArc = self.create_ring_sector_along_z(
            name=f"{name}_pipe0",
            innerRadius=innerRadius, outerRadius=outerRadius,
            angleStart=angleStart - anglePipe/2, angleArc=anglePipe,
            lowZ=lowZ, highZ=highZ,
            nr=nr, nt=1, nz=1,
            x=x, y=y
        )
        blocks = [firstArc]
        for i in range(nEntries-1):
            arc1 = self.extrude_normal_arc(
                blocks[-1], 'right', name, angleSection, arcCenter=Vector(x, y, 0), nt=nt
            )
            arc2 = self.extrude_normal_arc(
                arc1, 'right', f"{name}_pipe{i+1}", anglePipe, arcCenter=Vector(x, y, 0), nt=1
            )
            blocks.append(arc1)
            blocks.append(arc2)

        # Last section to close the loop
        lastArc = self.add_right(blocks[-1], name, [
            firstArc.points[0], firstArc.points[3],
            firstArc.points[4], firstArc.points[7]
        ], nx=nt)
        lastArc.add_edge_arc(0, 1, x, y, isOrigin=True)
        lastArc.add_edge_arc(2, 3, x, y, isOrigin=True)
        lastArc.add_edge_arc(4, 5, x, y, isOrigin=True)
        lastArc.add_edge_arc(6, 7, x, y, isOrigin=True)
        blocks.append(lastArc)

        return(blocks)


    def hexagonal_lattice_assembly(
            self,
            pitch: float,
            lattice: str, latticeNXY: int,
            zmin: float, zmax: float,
            wrapperFlatToFlat: float,
            xAssembly: float=0, yAssembly: float=0,
            nrEdge: int=3,
            ntEdge: int=4,
            nzEdge: int=2,
            funcElementGeneratorPin: dict={}
        ):
        """
        Parameters
        ----------
        funcElementGeneratorPin : dict[str, (lambda name, x, y)]
            Dictionnary of generator functions
        """
        for pinKey, funcGen in funcElementGeneratorPin.items():
            self.lattice_placement(
                funcElementGenerator=funcGen,
                lattice=lattice,
                latticeType='hexagon',
                pitch=pitch,
                nx=latticeNXY,
                ny=latticeNXY,
                x=xAssembly, y=yAssembly,
                elementsToPlace=pinKey
            )

        def angle(x_, y_):
            theta = np.arctan2(y_, x_)  # Angle in radians, range [-π, π]
            if theta < 0:
                theta += 2 * np.pi  # Normalize to [0, 2π)

            quantized = round(theta / (np.pi / 3)) * (np.pi / 3)
            return quantized


        distanceCenterToEdge = 0.5 * (wrapperFlatToFlat - (latticeNXY + (latticeNXY-2-1)/2)*pitch/np.sqrt(3))

        self.lattice_placement(
            funcElementGenerator=lambda name, x, y: self.create_edge_hexagon_prism_along_z(
                "edge",
                zmin=zmin, zmax=zmax,
                pitch=pitch,
                distanceCenterToEdge=distanceCenterToEdge,
                edgeFaceOrientation=angle(x-xAssembly, y-yAssembly),
                x=x, y=y,
                nr=nrEdge, nt=ntEdge, nz=nzEdge,
                isAddAllBC=True
            ),
            lattice=lattice,
            latticeType='hexagon',
            pitch=pitch,
            nx=latticeNXY,
            ny=latticeNXY,
            x=xAssembly, y=yAssembly,
            elementsToPlace='E'
        )

        self.lattice_placement(
            funcElementGenerator=lambda name, x, y: self.create_corner_hexagon_prism_along_z(
                "corner",
                zmin=zmin, zmax=zmax,
                pitch=pitch,
                distanceCenterToEdge=distanceCenterToEdge,
                edgeFaceOrientation=np.arctan2(y-yAssembly, x-xAssembly)-np.pi/6,
                x=x, y=y,
                nr=nrEdge, nt=ntEdge, nz=nzEdge,
                isAddAllBC=True
            ),
            lattice=lattice,
            latticeType='hexagon',
            pitch=pitch,
            nx=latticeNXY,
            ny=latticeNXY,
            x=xAssembly, y=yAssembly,
            elementsToPlace='C'
        )


    def get_neibours_by_index(
            self,
            lattice: str,
            idx: int,
            latticeType: str,
            nx: int,
            ny: int
        ) -> list[int]:
        """
        Used in lattice mesh generation
        """
        check_type("latticeType", latticeType, str)
        check_value("latticeType", latticeType, _LATTICE_TYPES)

        def dist(x0, y0, x1, y1):
            return((x0-x1)**2 + (y0-y1)**2)

        flatLattice = (' '.join(lattice.split("\n"))).split()

        coords = self.computeCoordinates(latticeType, 1, nx, ny)

        res = []
        for i, element, coord in zip(range(len(flatLattice)), flatLattice, coords):
            d = dist(coords[idx][0], coords[idx][1], coord[0], coord[1])
            if (element != "0" and 0 < d and d <= 1+1e-6):
                res.append(i)

        return(res)


    def lattice_placement(
            self,
            funcElementGenerator,
            lattice: str,
            nx: int,
            ny: int,
            pitch: float,
            latticeType: str,
            flatToFlatDirection: str='y',
            x: float=0,
            y: float=0,
            elementsToPlace: list[str] | str=None,
            isMergePatches: bool=False
        ):
        """
        Place the elementary submesh generated by funcElementGenerator using a
        lattice map.

        The lattice map can be a regular MCNP/Serpent format.
        Recommended use the Honeycomb tool
        https://foam-for-nuclear.gitlab.io/honeycomb/ to translate from OpenMC
        or CASMO.

        Usage ::

            # Define the lattice
            lattice = "0 0 W F W
             0 F F F F
              W F F F W
               F F F F 0
                W F W 0 0"

            mesh = ffn.BlockMesh()

            mesh.lattice_placement(
                funcElementGenerator=lambda name, x, y: mesh.create_hexagon_prism_along_z(
                    name=name,
                    zmin=0,
                    zmax=0.5,
                    pitch=latticePitch,
                    x=x, y=y,
                    nr=1,
                    nt=1,
                    nz=3,
                    isAddAllBC=True
                ),
                lattice=lattice,
                latticeType="hexagon",
                nx=5, ny=5, pitch=latticePitch,
                elementsToPlace=["F", "W"],
                isMergePatches=True
            )

        Parameters
        ----------
        funcElementGenerator : lambda name, x, y: None
            Generator function that create the elementary mesh to be replicated
        lattice : str
            Lattice map in text format, see Usage
        nx : int
            Number of rows in the lattice
        ny : int
            Number of columns in the lattice
        pitch : float
            Pitch of the lattice
        latticeType : str
            Lattice type (`hexagon` or `square`)
        flatToFlatDirection : str
            Flat to flat alignment direction ('x', 'y'), (default `'y'`).
        x : float
            Offset in the X-direction (default `0`).
        y : float
            Offset in the Y-direction (default `0`).
        elementsToPlace : list[str] | str | None
            Elements present in the lattice to be placed. If None (default) is
            found, place all the non-0 elements in the lattice.
        isMergePatches : bool
            Merge all the internal patches that might overlap during the
            placement (default `False`).
        """
        latticeElements = self.getLatticeAsList(
            lattice=lattice,
            nx=nx, ny=ny,
            pitch=pitch,
            latticeType=latticeType,
            flatToFlatDirection=flatToFlatDirection,
            x=x, y=y,
            elementsToPlace=elementsToPlace
        )

        for elementName, coord0, coord1 in latticeElements:
            funcElementGenerator(f"{elementName}", coord0, coord1)

        if (isMergePatches):
            self.add_merge_patch_pairs()


    def fill_lattice_ring_gap(
            self,
            name: str,
            ringRadius: float,
            nxLat: int,
            nyLat: int,
            pitch: float,
            latticeType: str,
            nxBlock: int,
            nyBlock: int,
            nzBlock: int,
            zmin: float,
            zmax: float,
            flatToFlatDirection: str='y',
            x: float=0,
            y: float=0,
            isAddAllBC: bool=False,
            isAddTopBC: bool=False,
            isAddBottomBC: bool=False,
            isAddOuterBC: bool=False
        ):
        """
        Create cutted blocks that cross an infinite cylinder along the Z-axis.
        This function doesn't need to know the lattice because it assumes that
        the lattice expands the maximum space inside a circle. The blocks
        generated are just here to fill the gap between the lattice and the
        cylinder.

        Parameters
        ----------
        nxLat : int
            Number of rows in the lattice.
        nyLat : int
            Number of columns in the lattice.
        pitch : float
            Pitch of the lattice.
        latticeType : str {"hexagon", "square"}
            Lattice type.
        nxBlock : int
            Number of element in each blocks in the X-direction.
        nyBlock : int
            Number of element in each blocks in the Y-direction.
        nzBlock : int
            Number of element in each blocks in the Z-direction.
        zmin : float
            Minumum Z value.
        zmax : float
            Maximum Z value.
        flatToFlatDirection : str {"x", "y"}
            Flat to flat alignment direction (default `y`).
        x : float
            Offset in the X-direction (default `0`).
        y : float
            Offset in the Y-direction (default `0`).
        """
        check_type("latticeType", latticeType, str)
        check_value("latticeType", latticeType, _LATTICE_TYPES)

        coords = self.computeCoordinates(
            latticeType, pitch, nxLat+2, nyLat+2, xoffset=x, yoffset=y
        )

        isInside = lambda x, y: np.sqrt(x**2 + y**2) <= ringRadius

        idxFace = len(self.faces)

        if (isAddAllBC or isAddTopBC):
            topFace = Face(f"{name}Top_{idxFace}")
            self.add_boundary(topFace)

        if (isAddAllBC or isAddBottomBC):
            botFace = Face(f"{name}Bottom_{idxFace}")
            self.add_boundary(botFace)

        if (isAddAllBC or isAddOuterBC):
            wallFace = Face(f"{name}WallOuter_{idxFace}")
            self.add_boundary(wallFace)

        if (latticeType == 'square'):
            blockCorners = []
            cornerInsideRing = []

            # Create coords list
            for coord in coords:
                if (flatToFlatDirection == 'y'):
                    blockCorners.append((
                        coord[0]-pitch/2, # xmin
                        coord[0]+pitch/2, # xmax
                        coord[1]-pitch/2, # ymin
                        coord[1]+pitch/2, # ymax
                    ))
                elif (flatToFlatDirection == 'x'):
                    blockCorners.append((
                        coord[1]-pitch/2, # xmin
                        coord[1]+pitch/2, # xmax
                        coord[0]-pitch/2, # ymin
                        coord[0]+pitch/2, # ymax
                    ))

            # Check block corner inside the ring
            for xmin, xmax, ymin, ymax in blockCorners:
                cornerInsideRing.append((
                    isInside(xmin, ymin),
                    isInside(xmax, ymin),
                    isInside(xmax, ymax),
                    isInside(xmin, ymax),
                ))

            # Filter to block that have at least one corner inside but not all
            # corners
            chopedBlocks = [
                block for block, test in zip(blockCorners, cornerInsideRing)
                if any(test) and not all(test)
            ]

            for block, test in zip(blockCorners, cornerInsideRing):
                nCornerInside = len([val for val in test if val])

                # Create a wedge
                if (nCornerInside == 1):
                    # Back right
                    if (test == (True, False, False, False)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(xmin, ymin, zmin),
                            Point(x + np.sqrt(ringRadius**2 - (ymin-x)**2), ymin, zmin),
                            Point(xmin, y + np.sqrt(ringRadius**2 - (xmin-x)**2), zmin),
                            Point(xmin, ymin, zmin),
                            Point(xmin, ymin, zmax),
                            Point(x + np.sqrt(ringRadius**2 - (ymin-x)**2), ymin, zmax),
                            Point(xmin, y + np.sqrt(ringRadius**2 - (xmin-x)**2), zmax),
                            Point(xmin, ymin, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(1, 2, x, y, isOrigin=True)
                        newBlock.add_edge_arc(5, 6, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.rightFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallCorner1_{idxFace}")
                            wall1.add_sub_face(newBlock.frontFace())
                            wall2 = Face(f"{name}WallCorner2_{idxFace}")
                            wall2.add_sub_face(newBlock.backFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)

                    # Front left
                    elif (test == (False, False, True, False)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(x - np.sqrt(ringRadius**2 - (ymax-x)**2), ymax, zmin),
                            Point(xmax, y - np.sqrt(ringRadius**2 - (xmax-x)**2), zmin),
                            Point(xmax, ymax, zmin),
                            Point(xmax, ymax, zmin),
                            Point(x - np.sqrt(ringRadius**2 - (ymax-x)**2), ymax, zmax),
                            Point(xmax, y - np.sqrt(ringRadius**2 - (xmax-x)**2), zmax),
                            Point(xmax, ymax, zmax),
                            Point(xmax, ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(0, 1, x, y, isOrigin=True)
                        newBlock.add_edge_arc(4, 5, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.frontFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallCorner1_{idxFace}")
                            wall1.add_sub_face(newBlock.leftFace())
                            wall2 = Face(f"{name}WallCorner2_{idxFace}")
                            wall2.add_sub_face(newBlock.rightFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)

                    # Front right
                    elif (test == (False, False, False, True)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(xmin, y - np.sqrt(ringRadius**2 - (xmin-x)**2), zmin),
                            Point(x + np.sqrt(ringRadius**2 - (ymax-x)**2), ymax, zmin),
                            Point(xmin, ymax, zmin),
                            Point(xmin, ymax, zmin),
                            Point(xmin, y - np.sqrt(ringRadius**2 - (xmin-x)**2), zmax),
                            Point(x + np.sqrt(ringRadius**2 - (ymax-x)**2), ymax, zmax),
                            Point(xmin, ymax, zmax),
                            Point(xmin, ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(0, 1, x, y, isOrigin=True)
                        newBlock.add_edge_arc(4, 5, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.frontFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallCorner1_{idxFace}")
                            wall1.add_sub_face(newBlock.leftFace())
                            wall2 = Face(f"{name}WallCorner2_{idxFace}")
                            wall2.add_sub_face(newBlock.rightFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)

                    # Back left
                    elif (test == (False, True, False, False)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(x - np.sqrt(ringRadius**2 - (ymin-x)**2), ymin, zmin),
                            Point(xmax, ymin, zmin),
                            Point(xmax, ymin, zmin),
                            Point(xmax, y + np.sqrt(ringRadius**2 - (xmax-x)**2), zmin),
                            Point(x - np.sqrt(ringRadius**2 - (ymin-x)**2), ymin, zmax),
                            Point(xmax, ymin, zmax),
                            Point(xmax, ymin, zmax),
                            Point(xmax, y + np.sqrt(ringRadius**2 - (xmax-x)**2), zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(0, 3, x, y, isOrigin=True)
                        newBlock.add_edge_arc(4, 7, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.leftFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallCorner1_{idxFace}")
                            wall1.add_sub_face(newBlock.frontFace())
                            wall2 = Face(f"{name}WallCorner2_{idxFace}")
                            wall2.add_sub_face(newBlock.backFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)

                    if (isAddAllBC or isAddTopBC):
                        topFace.add_sub_face(newBlock.topFace())

                    if (isAddAllBC or isAddBottomBC):
                        botFace.add_sub_face(newBlock.bottomFace())

                # Deform a cube
                elif (nCornerInside == 2):
                    # Back
                    if (test == (True, True, False, False)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(xmin, ymin, zmin),
                            Point(xmax, ymin, zmin),
                            Point(xmax, y + np.sqrt(ringRadius**2 - (xmax-x)**2), zmin),
                            Point(xmin, y + np.sqrt(ringRadius**2 - (xmin-x)**2), zmin),
                            Point(xmin, ymin, zmax),
                            Point(xmax, ymin, zmax),
                            Point(xmax, y + np.sqrt(ringRadius**2 - (xmax-x)**2), zmax),
                            Point(xmin, y + np.sqrt(ringRadius**2 - (xmin-x)**2), zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(2, 3, x, y, isOrigin=True)
                        newBlock.add_edge_arc(6, 7, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.backFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallFront_{idxFace}")
                            wall1.add_sub_face(newBlock.frontFace())
                            wall2 = Face(f"{name}WallRight_{idxFace}")
                            wall2.add_sub_face(newBlock.rightFace())
                            wall3 = Face(f"{name}WallLeft_{idxFace}")
                            wall3.add_sub_face(newBlock.leftFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)

                    # Front
                    elif (test == (False, False, True, True)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(xmin, y - np.sqrt(ringRadius**2 - (xmin-x)**2), zmin),
                            Point(xmax, y - np.sqrt(ringRadius**2 - (xmax-x)**2), zmin),
                            Point(xmax, ymax, zmin),
                            Point(xmin, ymax, zmin),
                            Point(xmin, y - np.sqrt(ringRadius**2 - (xmin-x)**2), zmax),
                            Point(xmax, y - np.sqrt(ringRadius**2 - (xmax-x)**2), zmax),
                            Point(xmax, ymax, zmax),
                            Point(xmin, ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(0, 1, x, y, isOrigin=True)
                        newBlock.add_edge_arc(4, 5, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.frontFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallBack_{idxFace}")
                            wall1.add_sub_face(newBlock.backFace())
                            wall2 = Face(f"{name}WallLeft_{idxFace}")
                            wall2.add_sub_face(newBlock.leftFace())
                            wall3 = Face(f"{name}WallRight_{idxFace}")
                            wall3.add_sub_face(newBlock.rightFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)

                    # Right
                    elif (test == (True, False, False, True)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(xmin, ymin, zmin),
                            Point(x + np.sqrt(ringRadius**2 - (ymin-y)**2), ymin, zmin),
                            Point(x + np.sqrt(ringRadius**2 - (ymax-y)**2), ymax, zmin),
                            Point(xmin, ymax, zmin),
                            Point(xmin, ymin, zmax),
                            Point(x + np.sqrt(ringRadius**2 - (ymin-y)**2), ymin, zmax),
                            Point(x + np.sqrt(ringRadius**2 - (ymax-y)**2), ymax, zmax),
                            Point(xmin, ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(1, 2, x, y, isOrigin=True)
                        newBlock.add_edge_arc(5, 6, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.rightFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallFront_{idxFace}")
                            wall1.add_sub_face(newBlock.frontFace())
                            wall2 = Face(f"{name}WallLeft_{idxFace}")
                            wall2.add_sub_face(newBlock.leftFace())
                            wall3 = Face(f"{name}WallBack_{idxFace}")
                            wall3.add_sub_face(newBlock.backFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)

                    # Left
                    elif (test == (False, True, True, False)):
                        xmin, xmax, ymin, ymax = block

                        newBlock = self.create_block(name, [
                            Point(x - np.sqrt(ringRadius**2 - (ymin-y)**2), ymin, zmin),
                            Point(xmax, ymin, zmin),
                            Point(xmax, ymax, zmin),
                            Point(x - np.sqrt(ringRadius**2 - (ymax-y)**2), ymax, zmin),
                            Point(x - np.sqrt(ringRadius**2 - (ymin-y)**2), ymin, zmax),
                            Point(xmax, ymin, zmax),
                            Point(xmax, ymax, zmax),
                            Point(x - np.sqrt(ringRadius**2 - (ymax-y)**2), ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock.add_edge_arc(0, 3, x, y, isOrigin=True)
                        newBlock.add_edge_arc(4, 7, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock.leftFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallFront_{idxFace}")
                            wall1.add_sub_face(newBlock.frontFace())
                            wall2 = Face(f"{name}WallRight_{idxFace}")
                            wall2.add_sub_face(newBlock.rightFace())
                            wall3 = Face(f"{name}WallBack_{idxFace}")
                            wall3.add_sub_face(newBlock.backFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)

                    if (isAddAllBC or isAddTopBC):
                        topFace.add_sub_face(newBlock.topFace())

                    if (isAddAllBC or isAddBottomBC):
                        botFace.add_sub_face(newBlock.bottomFace())

                # Double hex
                elif (nCornerInside == 3):
                    # Back Right
                    if (test == (True, True, False, True)):
                        xmin, xmax, ymin, ymax = block

                        x1 = xmax
                        y1 = y + np.sqrt(ringRadius**2 - (xmax-x)**2)
                        x2 = x + np.sqrt(ringRadius**2 - (ymax-y)**2)
                        y2 = ymax
                        xMid = (x1+x2)/2
                        yMid = y + np.sqrt(ringRadius**2 - (xMid-x)**2)

                        newBlock1 = self.create_block(name, [
                            Point(xmin, ymin, zmin),
                            Point(xmax, ymin, zmin),
                            Point(x1, y1, zmin),
                            Point(xMid, yMid, zmin),
                            Point(xmin, ymin, zmax),
                            Point(xmax, ymin, zmax),
                            Point(x1, y1, zmax),
                            Point(xMid, yMid, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock2 = self.create_block(name, [
                            newBlock1.points[0],
                            newBlock1.points[3],
                            Point(x2, y2, zmin),
                            Point(xmin, ymax, zmin),
                            newBlock1.points[4],
                            newBlock1.points[7],
                            Point(x2, y2, zmax),
                            Point(xmin, ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock1.add_edge_arc(2, 3, x, y, isOrigin=True)
                        newBlock1.add_edge_arc(6, 7, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(1, 2, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(5, 6, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock1.backFace())
                            wallFace.add_sub_face(newBlock2.rightFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallFront1_{idxFace}")
                            wall1.add_sub_face(newBlock1.frontFace())
                            wall2 = Face(f"{name}WallRight1_{idxFace}")
                            wall2.add_sub_face(newBlock1.rightFace())
                            wall3 = Face(f"{name}WallBack2_{idxFace}")
                            wall3.add_sub_face(newBlock2.backFace())
                            wall4 = Face(f"{name}WallLeft2_{idxFace}")
                            wall4.add_sub_face(newBlock2.leftFace())


                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)
                            self.add_boundary(wall4)

                    # Front left
                    if (test == (False, True, True, True)):
                        xmin, xmax, ymin, ymax = block

                        x1 = xmin
                        y1 = y - np.sqrt(ringRadius**2 - (xmin-x)**2)
                        x2 = x - np.sqrt(ringRadius**2 - (ymin-y)**2)
                        y2 = ymin
                        xMid = (x1+x2)/2
                        yMid = y - np.sqrt(ringRadius**2 - (xMid-x)**2)

                        newBlock1 = self.create_block(name, [
                            Point(x2, y2, zmin),
                            Point(xmax, ymin, zmin),
                            Point(xmax, ymax, zmin),
                            Point(xMid, yMid, zmin),
                            Point(x2, y2, zmax),
                            Point(xmax, ymin, zmax),
                            Point(xmax, ymax, zmax),
                            Point(xMid, yMid, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock2 = self.create_block(name, [
                            Point(x1, y1, zmin),
                            newBlock1.points[3],
                            newBlock1.points[2],
                            Point(xmin, ymax, zmin),
                            Point(x1, y1, zmax),
                            newBlock1.points[7],
                            newBlock1.points[6],
                            Point(xmin, ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock1.add_edge_arc(0, 3, x, y, isOrigin=True)
                        newBlock1.add_edge_arc(4, 7, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(0, 1, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(4, 5, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock1.leftFace())
                            wallFace.add_sub_face(newBlock2.frontFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallFront1_{idxFace}")
                            wall1.add_sub_face(newBlock1.frontFace())
                            wall2 = Face(f"{name}WallRight1_{idxFace}")
                            wall2.add_sub_face(newBlock1.rightFace())
                            wall3 = Face(f"{name}WallBack2_{idxFace}")
                            wall3.add_sub_face(newBlock2.backFace())
                            wall4 = Face(f"{name}WallLeft2_{idxFace}")
                            wall4.add_sub_face(newBlock2.leftFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)
                            self.add_boundary(wall4)


                            wall1 = Face(f"{name}WallFront1_{idxFace}")
                            wall1.add_sub_face(newBlock1.frontFace())
                            wall2 = Face(f"{name}WallRight1_{idxFace}")
                            wall2.add_sub_face(newBlock1.rightFace())
                            wall3 = Face(f"{name}WallBack2_{idxFace}")
                            wall3.add_sub_face(newBlock2.backFace())
                            wall4 = Face(f"{name}WallLeft2_{idxFace}")
                            wall4.add_sub_face(newBlock2.leftFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)
                            self.add_boundary(wall4)

                    # Front right
                    if (test == (True, False, True, True)):
                        xmin, xmax, ymin, ymax = block

                        x1 = xmax
                        y1 = y - np.sqrt(ringRadius**2 - (xmax-x)**2)
                        x2 = x + np.sqrt(ringRadius**2 - (ymin-y)**2)
                        y2 = ymin
                        xMid = (x1+x2)/2
                        yMid = y - np.sqrt(ringRadius**2 - (xMid-x)**2)

                        newBlock1 = self.create_block(name, [
                            Point(xmin, ymin, zmin),
                            Point(x2, y2, zmin),
                            Point(xMid, yMid, zmin),
                            Point(xmin, ymax, zmin),
                            Point(xmin, ymin, zmax),
                            Point(x2, y2, zmax),
                            Point(xMid, yMid, zmax),
                            Point(xmin, ymax, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock2 = self.create_block(name, [
                            newBlock1.points[2],
                            Point(x1, y1, zmin),
                            Point(xmax, ymax, zmin),
                            newBlock1.points[3],
                            newBlock1.points[6],
                            Point(x1, y1, zmax),
                            Point(xmax, ymax, zmax),
                            newBlock1.points[7],
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock1.add_edge_arc(1, 2, x, y, isOrigin=True)
                        newBlock1.add_edge_arc(5, 6, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(0, 1, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(4, 5, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock1.rightFace())
                            wallFace.add_sub_face(newBlock2.frontFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallFront1_{idxFace}")
                            wall1.add_sub_face(newBlock1.frontFace())
                            wall2 = Face(f"{name}WallLeft1_{idxFace}")
                            wall2.add_sub_face(newBlock1.leftFace())
                            wall3 = Face(f"{name}WallBack2_{idxFace}")
                            wall3.add_sub_face(newBlock2.backFace())
                            wall4 = Face(f"{name}WallRight2_{idxFace}")
                            wall4.add_sub_face(newBlock2.rightFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)
                            self.add_boundary(wall4)

                            wall1 = Face(f"{name}WallFront1_{idxFace}")
                            wall1.add_sub_face(newBlock1.frontFace())
                            wall2 = Face(f"{name}WallLeft1_{idxFace}")
                            wall2.add_sub_face(newBlock1.leftFace())
                            wall3 = Face(f"{name}WallBack2_{idxFace}")
                            wall3.add_sub_face(newBlock2.backFace())
                            wall4 = Face(f"{name}WallRight2_{idxFace}")
                            wall4.add_sub_face(newBlock2.rightFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)
                            self.add_boundary(wall4)

                    # Back left
                    if (test == (True, True, True, False)):
                        xmin, xmax, ymin, ymax = block

                        x1 = xmin
                        y1 = y + np.sqrt(ringRadius**2 - (xmin-x)**2)
                        x2 = x - np.sqrt(ringRadius**2 - (ymax-y)**2)
                        y2 = ymax
                        xMid = (x1+x2)/2
                        yMid = y + np.sqrt(ringRadius**2 - (xMid-x)**2)

                        newBlock1 = self.create_block(name, [
                            Point(xmin, ymin, zmin),
                            Point(xmax, ymin, zmin),
                            Point(xMid, yMid, zmin),
                            Point(x1, y1, zmin),
                            Point(xmin, ymin, zmax),
                            Point(xmax, ymin, zmax),
                            Point(xMid, yMid, zmax),
                            Point(x1, y1, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock2 = self.create_block(name, [
                            newBlock1.points[2],
                            newBlock1.points[1],
                            Point(xmax, ymax, zmin),
                            Point(x2, y2, zmin),
                            newBlock1.points[6],
                            newBlock1.points[5],
                            Point(xmax, ymax, zmax),
                            Point(x2, y2, zmax),
                        ], nx=nxBlock, ny=nyBlock, nz=nzBlock)

                        newBlock1.add_edge_arc(2, 3, x, y, isOrigin=True)
                        newBlock1.add_edge_arc(6, 7, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(0, 3, x, y, isOrigin=True)
                        newBlock2.add_edge_arc(4, 7, x, y, isOrigin=True)

                        if (isAddAllBC or isAddOuterBC):
                            wallFace.add_sub_face(newBlock1.backFace())
                            wallFace.add_sub_face(newBlock2.leftFace())

                        if (isAddAllBC):
                            idxFace = len(self.faces)

                            wall1 = Face(f"{name}WallFront1_{idxFace}")
                            wall1.add_sub_face(newBlock1.frontFace())
                            wall2 = Face(f"{name}WallLeft1_{idxFace}")
                            wall2.add_sub_face(newBlock1.leftFace())
                            wall3 = Face(f"{name}WallBack2_{idxFace}")
                            wall3.add_sub_face(newBlock2.backFace())
                            wall4 = Face(f"{name}WallRight2_{idxFace}")
                            wall4.add_sub_face(newBlock2.rightFace())

                            self.add_boundary(wall1)
                            self.add_boundary(wall2)
                            self.add_boundary(wall3)
                            self.add_boundary(wall4)


                    if (isAddAllBC or isAddTopBC):
                        topFace.add_sub_face(newBlock1.topFace())
                        topFace.add_sub_face(newBlock2.topFace())

                    if (isAddAllBC or isAddBottomBC):
                        botFace.add_sub_face(newBlock1.bottomFace())
                        botFace.add_sub_face(newBlock2.bottomFace())

        elif (latticeType == 'hexagon'):
            msg = "Lattice type 'hexagon' not yet implemented in 'fill_lattice_ring_gap'"
            raise NotImplementedError(msg)


    def get_overlapping_faces(
            self,
            overlappingFaces: list[Face]=[],
            includeFacename: list[str]=[],
            excludeFacename: list[str]=[],
            description: str='overlappingFaces'
        ) -> list[tuple[Face]]:
        """
        Look for overlapping patches i.e exact one-to-one patch face matching.
        Be very careful with this method, it is extremely computational heavy
        both for Python and `blockMesh`.

        Parameters
        ----------
        overlappingFaces : list[Face]
            List of faces to not take into account in the search of overlapping
            faces.
        includeFacename : list[str]
            List of keyword include in face names to include the faces. For
            example (`faces = ['wall1', 'wall2', 'top']`,
            `includeFacename = ['wall']`, `results = ['wall1', 'wall2']`)
        excludeFacename : list[str]
            List of keyword include in face names to exclude the faces. For
            example (`faces = ['wall1', 'wall2', 'top']`,
            `excludeFacename = ['wall']`, `results = ['top']`)
        description : str
            Optional description during progress bar (default `overlappingFaces`).

        Returns
        -------
        List of face pairs
        """
        check_type("overlappingFaces", overlappingFaces, list)
        check_type("includeFacename", includeFacename, list)
        check_type("excludeFacename", excludeFacename, list)

        overlappingFaceNames = [face.name for face in overlappingFaces]

        # Remove already overlap faces
        faces = [
            (
                i,
                face,
                face.name in overlappingFaceNames # True means not look for it
            )
            for i, face in enumerate(self.faces)
        ]

        # Filter remaining faces to include
        if (len(includeFacename) != 0):
            faces = [
                (
                    i,
                    face,
                    isOverlapi if any([regex in face.name for regex in includeFacename]) else True
                )
                for i, face, isOverlapi in faces
            ]

        # Filter remaining faces to exclude
        if (len(excludeFacename) != 0):
            faces = [
                (
                    i,
                    face,
                    True if any([regex in face.name for regex in excludeFacename]) else isOverlapi
                )
                for i, face, isOverlapi in faces
            ]

        # Search
        coupledFaces = []
        for i, facei, isOverlapi in tqdm.tqdm(faces, desc=f"{self.region} {description}"):
            if (isOverlapi):
                continue

            isBreak = False
            for j, facej, isOverlapj in faces[i:]:
                if (isOverlapj or facei == facej):
                    continue

                # Loop over single subface for each patch, need at least one
                # subface to say it overlaps
                for faceii in facei.faces:
                    for facejj in facej.faces:
                        if (isEqualSubFace(faceii, facejj)):
                            coupledFaces.append((facei, facej))
                            # overlappingFaces.append(facei)
                            # overlappingFaces.append(facej)
                            faces[i] = (i, facei, True)
                            faces[j] = (j, facej, True)
                            isBreak = True
                            break
                    if (isBreak):
                        break
                if (isBreak):
                    break

        return(coupledFaces)


    def get_standalone_faces(
            self,
            includeFacename: list[str]=[],
            excludeFacename: list[str]=[]
        ) -> list[Face]:
        """
        Extract all standalone faces based on patch names.

        Parameters
        ----------
        includeFacename : list[str]
            List of keyword include in face names to include the faces. For
            example (`faces = ['wall1', 'wall2', 'top']`,
            `includeFacename = ['wall']`, `results = ['wall1', 'wall2']`)
        excludeFacename : list[str]
            List of keyword include in face names to exclude the faces. For
            example (`faces = ['wall1', 'wall2', 'top']`,
            `excludeFacename = ['wall']`, `results = ['top']`)

        Return
        ------
        List of standalone faces
        """
        check_type("includeFacename", includeFacename, list)
        check_type("excludeFacename", excludeFacename, list)

        mergedFaces  = [f1 for f1, f2 in self.mergePatchPairs] + [f2 for f1, f2 in self.mergePatchPairs]
        mergedFaces += [f1 for f1, f2 in self.baffleFaces] + [f2 for f1, f2 in self.baffleFaces]
        coupledFaces = self.get_overlapping_faces(
            overlappingFaces=mergedFaces,
            description='standaloneFaces'
        )

        coupledFaces = [f1.name for f1, f2 in coupledFaces] + [f2.name for f1, f2 in coupledFaces]
        coupledFaces += [face.name for face in mergedFaces]

        standaloneFaces = [face for face in self.faces if face.name not in coupledFaces]

        if (len(includeFacename) != 0):
            standaloneFaces = [
                face
                for face in standaloneFaces
                if any([regex in face.name for regex in includeFacename])
            ]

        if (len(excludeFacename) != 0):
            standaloneFaces = [
                face
                for face in standaloneFaces
                if all([regex not in face.name for regex in excludeFacename])
            ]

        return(standaloneFaces)


    def get_standalone_faces_as_list_blocks(self):
        """
        Extract all standalone faces based on face vertices coincidence. If two
        faces from two blocks share the same unique barycenter, and assuming
        that the mesh is strictly conformal, the two faces are assumed to be
        overlapping. Otherwise, if no matching barycenter is found, the face is
        assumed to be standalone.

        Return
        ------
        List of standalone faces as [(block1, facename1, barycenter1), ...]
        """

        allBarycenters = set()
        overlapBarycenters = set()
        allFaceList = []
        for block in self.blocks:
            for facename in _FACE_NAME_TYPES:
                barycenter = block.get_face_barycenter(block.get_face(faceName=facename))

                allFaceList.append((block, facename, barycenter))

                if (barycenter in allBarycenters):
                    overlapBarycenters.add(barycenter)

                allBarycenters.add(barycenter)

        faceList = [(b, f, c) for b, f, c in allFaceList if c not in overlapBarycenters]

        return(faceList)



    def add_baffles(
            self,
            baffleName: str='baffle',
            includeFacename: list[str]=[],
            excludeFacename: list[str]=[]
        ) -> list[Face]:
        """
        Add faces into a baffle zone to merged in `createPatchDict`. Create 2
        new baffle faces named `<baffleName>0` and `<baffleName>1`

        Parameters
        ----------
        includeFacename : list[str]
            List of keyword include in face names to include the faces. For
            example (`faces = ['wall1', 'wall2', 'top']`,
            `includeFacename = ['wall']`, `results = ['wall1', 'wall2']`)
        excludeFacename : list[str]
            List of keyword include in face names to exclude the faces. For
            example (`faces = ['wall1', 'wall2', 'top']`,
            `excludeFacename = ['wall']`, `results = ['top']`)

        Returns
        -------
        List of baffle faces
        """
        check_type("baffleName", baffleName, str)
        check_type("includeFacename", includeFacename, list)
        check_type("excludeFacename", excludeFacename, list)

        mergedFaces  = [f1 for f1, f2 in self.mergePatchPairs] + [f2 for f1, f2 in self.mergePatchPairs]

        baffleFaces = self.get_overlapping_faces(
            overlappingFaces=mergedFaces,
            includeFacename=includeFacename,
            excludeFacename=excludeFacename,
            description='baffles'
        )
        self.baffleFaces += baffleFaces
        leftFaces  = [face0 for face0, face1 in baffleFaces]
        rightFaces = [face1 for face0, face1 in baffleFaces]

        baffle0 = Face(
            name=f"{baffleName}0",
            boundaryType="mappedWall",
            inGroups=['wall', 'mappedPatch', 'baffleFaces'],
            extraParameters={
                'sampleMode': 'nearestPatchFace',
                'samplePatch': f'{baffleName}1'
            }
        )
        baffle1 = Face(
            name=f"{baffleName}1",
            boundaryType="mappedWall",
            inGroups=['wall', 'mappedPatch', 'baffleFaces'],
            extraParameters={
                'sampleMode': 'nearestPatchFace',
                'samplePatch': f'{baffleName}0'
            }
        )

        for face in leftFaces:
            for face_i in face.faces:
                baffle0.add_sub_face(face_i)
        for face in rightFaces:
            for face_i in face.faces:
                baffle1.add_sub_face(face_i)

        leftNames = [face.name for face in leftFaces]
        rightNames = [face.name for face in rightFaces]

        self.faces = [face for face in self.faces if (face.name not in leftNames and face.name not in rightNames)]

        self.add_boundary(baffle0)
        self.add_boundary(baffle1)

        return(leftFaces + rightFaces)


    def add_merge_patch_pairs(
            self,
            includeFacename: list[str]=[],
            excludeFacename: list[str]=[],
        ) -> None:
        """
        Add merge patch pairs in `mergePatchPairs` dict of `blockMeshDict`. Find
        exact one-to-one patch pair matching for all faces.

        Usage ::

            # List of faces: `faces = ['wall1', 'wall2', 'top']`

            newMesh.add_merge_patch_pairs(
                includeFacename=['wall']
            )
            # >>> ['wall1', 'wall2']

            newMesh.add_merge_patch_pairs(
                excludeFacename=['wall']
            )
            # >>> ['top']

        If more than 2 faces need to be merged, please use `merge_boundary_faces`.

        Be very careful with this method, it is extremely computational heavy
        both for Python and `blockMesh`.

        Parameters
        ----------
        includeFacename : list[str]
            List of keyword include in face names to include the faces. If
            `includeFacename` is kept empty, look for all faces.
        excludeFacename : list[str]
            List of keyword include in face names to exclude the faces. If
            `excludeFacename` is kept empty, look for all faces.
        """
        check_type("includeFacename", includeFacename, list)
        check_type("excludeFacename", excludeFacename, list)

        mergedFaces  = [f1 for f1, f2 in self.mergePatchPairs] + [f2 for f1, f2 in self.mergePatchPairs]
        mergedFaces += [f1 for f1, f2 in self.baffleFaces] + [f2 for f1, f2 in self.baffleFaces]

        mergeableFaces = self.get_overlapping_faces(
            mergedFaces,
            includeFacename=includeFacename,
            excludeFacename=excludeFacename,
            description='mergePatchPairs'
        )
        self.mergePatchPairs += mergeableFaces
        for pair in mergeableFaces:
            for f in pair:
                f.toBeMerged = True


    def merge_patches_with_name(
            self,
            name: str,
            includeFacename: list[str]=[],
            excludeFacename: list[str]=[],
            patchType: str='patch',
            inGroups: list[str]=[],
            sampleMode: str=None,
            samplePatch: str=None,
            isStrict: bool=False
        ) -> Face:
        """
        Merge patches with name and create a new patch using `name`. Doesn't
        rely on `createPatch`.

        Parameters
        ----------
        name : str
            Name of the new patch
        patchType : str
            Patch type (e.g `patch`, `wall`, ...)
        isStrict : bool
            If true, use the exact name in the `includeFacename`.
        """
        check_type("includeFacename", includeFacename, list)
        check_type("excludeFacename", excludeFacename, list)
        check_type("patchType", patchType, str)
        check_type("inGroups", inGroups, list)
        check_type("sampleMode", sampleMode, str, none_ok=True)
        check_type("samplePatch", samplePatch, str, none_ok=True)

        extraParameters = {}
        if (sampleMode is not None):
            extraParameters['sampleMode'] = sampleMode
        if (samplePatch is not None):
            extraParameters['samplePatch'] = samplePatch

        newFace = Face(
            name=name,
            boundaryType=patchType,
            inGroups=inGroups,
            extraParameters=extraParameters
        )

        strictExcludeFacenames = [face_i.name for face_i, face_j in self.baffleFaces]
        strictExcludeFacenames += [face_j.name for face_i, face_j in self.baffleFaces]
        strictExcludeFacenames += [face_i.name for face_i, face_j in self.mergePatchPairs]
        strictExcludeFacenames += [face_j.name for face_i, face_j in self.mergePatchPairs]

        facesToInclude = [
            face for face in self.faces
            if
                any([faceName == face.name if isStrict else faceName in face.name for faceName in includeFacename])
                and
                all([faceName not in face.name for faceName in excludeFacename])
                and
                all([faceName != face.name for faceName in strictExcludeFacenames])
        ]

        for face in facesToInclude:
            for face_i in face.faces:
                newFace.add_sub_face(face_i)

        faceNameToInclude = [face.name for face in facesToInclude]
        self.faces = [face for face in self.faces if (face.name not in faceNameToInclude)]

        self.add_boundary(newFace)

        return(newFace)


    def merge_boundary_faces(
            self,
            includeFacename: list[str],
            newBoundaryName: str,
            newBoundaryType: str='patch'
        ) -> Face:
        """
        Merge/aggregate multiple boundary face already defined in `boundary`
        dict of `blockMeshDict`. To be used before `add_merge_patch_pairs`. This
        method is directly modifying the `blockMeshDict` and doesn't require to
        use `merge_patches_with_name`.

        Parameters
        ----------
        includeFacename : list[str]
            List of keyword include in face names to include the faces.
        newBoundaryName : str
            New boundary condition name
        newBoundaryType : str
            New boundary condition type (default `patch`)
        """
        check_type("includeFacename", includeFacename, list)
        check_type("newBoundaryName", newBoundaryName, str)
        check_type("newBoundaryType", newBoundaryType, str)

        # Create a filtered list with only the faces that matches the
        # includeFacename list
        facesToInclude: list[Face] = [
            face for face in self.faces
            if len([regex for regex in includeFacename if regex in face.name]) > 0
        ]

        # Filter the self.faces list with only the faces that never matches the
        # includeFacename list
        self.faces = [
            face for face in self.faces
            if len([regex for regex in includeFacename if regex in face.name]) == 0
        ]

        # Create new Face and append to the list of boundary conditions
        newFace = Face(
            name=newBoundaryName,
            boundaryType=newBoundaryType
        )
        for face in facesToInclude:
            for facei in face.faces:
                newFace.add_sub_face(facei)

        self.add_boundary(newFace)

        return(newFace)


    def merge_patch_pairs_by_name(
            self,
            facename1: str,
            facename2: str
        ) -> None:
        """
        Merge already defined boundary faces using their names. Append to
        `mergePatchPairs` the merge of `facename1` and `facename2`. Doesn't
        create any new boundary.
        """
        check_type("facename1", facename1, str)
        check_type("facename2", facename2, str)

        self.mergePatchPairs.append((
            [face for face in self.faces if face.name == facename1][0],
            [face for face in self.faces if face.name == facename2][0]
        ))

        for face in self.faces:
            if (face.name == facename1) | (face.name == facename2):
                face.toBeMerged = True


    def duplicate_block(
            self,
            targetBlock: Block,
            newName: str,
            xoffset: float=0,
            yoffset: float=0,
            zoffset: float=0
        ):
        """
        To be improved
        """
        newPoints = [
            Point(point.x+xoffset, point.y+yoffset, point.z+zoffset, isIndexed=False)
            for point in targetBlock.points
        ]

        newBlock = Block(
            newName,
            newPoints,
            nx=targetBlock.nx,
            ny=targetBlock.ny,
            nz=targetBlock.nz,
        )

        # for i, newPoint in enumerate(newPoints):
        #     isFound = False
        #     for block in self.blocks:
        #         for point in block.leftFace():
        #             if (newPoint == point and point.id not in [p.id for p in newPoints]):
        #                 newPoints[i] = point
        #                 isFound = True
        #                 break
        #         if (isFound):
        #             break
        #     if (not isFound):
        #         newPoints[i].setIndex()

        # for block in self.blocks:
        #     if (isEqualSubFace(newBlock.rightFace(), block.leftFace())):
        #         for point in newBlock.points:
        #             for point_r in newBlock.rightFace():

        #         break

        for i in range(len(newBlock.points)):
            if (newBlock.points[i].id == -1):
                newBlock.points[i].setIndex()
        # print([p.id for p in newPoints])

        # newBlock = self.create_block(
        #     newName,
        #     newPoints,
        #     nx=targetBlock.nx,
        #     ny=targetBlock.ny,
        #     nz=targetBlock.nz,
        # )

        self.blocks.append(newBlock)

        return(newBlock)


    def get_unique_points(self, blocks: list[Block], withEdge: bool=False) -> list[Point]:
        points = []
        for block in blocks:
            for point in block.points:
                if (id(point) not in [id(p) for p in points]):
                    points.append(point)
            if (withEdge):
                for edge in block.edges:
                    if (id(edge.midPoint) not in [id(p) for p in points]):
                        points.append(edge.midPoint)
        return(points)


    def add_boundary(self, face: Face) -> None:
        """
        Add a boundary to the face collection, can be used later for boundary
        condition definition.
        """
        check_type("face", face, Face)
        self.faces.append(face)


    def add_top(self, targetBlock: Block, name: str, points: list[Point], nz: int=1, gradz: float=1) -> Block:
        """
        Add a block on top of the targetBlock using 4 explicit points.
        """
        check_type("targetBlock", targetBlock, Block)

        for block in self.blocks:
            if (block == targetBlock):
                newBlock = Block(
                    name, block.points[4:]+points, block.nx, block.ny, nz,
                    gradx=block.gradx, grady=block.grady, gradz=gradz
                )
                self.blocks.append(newBlock)
                return(newBlock)

        msg = f"Could not find a block name {targetBlock.name}"
        raise ValueError(msg)

    def add_bottom(self, targetBlock: Block, name: str, points: list[Point], nz: int=1, gradz: float=1) -> Block:
        """
        Add a block on bottom of the targetBlock using 4 explicit points.
        """
        check_type("targetBlock", targetBlock, Block)

        for block in self.blocks:
            if (block == targetBlock):
                newBlock = Block(
                    name, points+block.points[:4], block.nx, block.ny, nz,
                    gradx=block.gradx, grady=block.grady, gradz=gradz
                )
                self.blocks.append(newBlock)
                return(newBlock)

        msg = f"Could not find a block name {targetBlock.name}"
        raise ValueError(msg)

    def add_front(self, targetBlock: Block, name: str, points: list[Point], ny: int=1, grady: float=1) -> Block:
        """
        Add a block on the front of the targetBlock using 4 explicit points.
        """
        check_type("targetBlock", targetBlock, Block)

        for block in self.blocks:
            if (block == targetBlock):
                newBlock = Block(
                    name, [
                        points[0], points[1], block.points[1], block.points[0],
                        points[2], points[3], block.points[5], block.points[4]
                    ],
                    block.nx, ny, block.nz,
                    gradx=block.gradx, grady=grady, gradz=block.gradz
                )
                self.blocks.append(newBlock)
                return(newBlock)

        msg = f"Could not find a block name {targetBlock.name}"
        raise ValueError(msg)

    def add_back(self, targetBlock: Block, name: str, points: list[Point], ny: int=1, grady: float=1) -> Block:
        """
        Add a block on the back of the targetBlock using 4 explicit points.
        """
        check_type("targetBlock", targetBlock, Block)

        for block in self.blocks:
            if (block == targetBlock):
                newBlock = Block(
                    name, [
                        block.points[3], block.points[2], points[0], points[1],
                        block.points[7], block.points[6], points[2], points[3]
                    ],
                    block.nx, ny, block.nz,
                    gradx=block.gradx, grady=grady, gradz=block.gradz
                )
                self.blocks.append(newBlock)
                return(newBlock)

        msg = f"Could not find a block name {targetBlock.name}"
        raise ValueError(msg)

    def add_left(self, targetBlock: Block, name: str, points: list[Point], nx: int=1, gradx: float=1) -> Block:
        """
        Add a block on the left of the targetBlock using 4 explicit points.
        """
        check_type("targetBlock", targetBlock, Block)

        for block in self.blocks:
            if (block == targetBlock):
                newBlock = Block(
                    name, [
                        points[0], block.points[0], block.points[3], points[1],
                        points[2], block.points[4], block.points[7], points[3]
                    ],
                    nx, block.ny, block.nz,
                    gradx=gradx, grady=block.grady, gradz=block.gradz
                )
                self.blocks.append(newBlock)
                return(newBlock)

        msg = f"Could not find a block name {targetBlock.name}"
        raise ValueError(msg)

    def add_right(self, targetBlock: Block, name: str, points: list[Point], nx: int=1, gradx: float=1) -> Block:
        """
        Add a block on the right of the targetBlock using 4 explicit points.
        """
        check_type("targetBlock", targetBlock, Block)

        for block in self.blocks:
            if (block == targetBlock):
                newBlock = Block(
                    name, [
                        block.points[1], points[0], points[1], block.points[2],
                        block.points[5], points[2], points[3], block.points[6]
                    ],
                    nx, block.ny, block.nz,
                    gradx=gradx, grady=block.grady, gradz=block.gradz
                )
                self.blocks.append(newBlock)
                return(newBlock)

        msg = f"Could not find a block name {targetBlock.name}"
        raise ValueError(msg)


    def get_points_for_block(
            self,
            originalPoints: list[Point],
            existingPoints: dict[Point],
            fx=lambda x: x,
            fy=lambda y: y,
            fz=lambda z: z
        ) -> list[Point]:
        """
        Generate a list of Point objects that are unique in coordinates, i.e
        that are not overlapping.

        Parameters
        ----------
        originalPoints : list[Point]
            List of base points, e.g reference points for extrusion
        existingPoints : dict[Point]
            List of existing points, is filled by this function if necessary
        fx : lambda
            Displacement along the X-axis
        fy : lambda
            Displacement along the Y-axis
        fz : lambda
            Displacement along the Z-axis
        """
        newPointsForCurrBlock: list[Point] = []
        for point in originalPoints:
            newPointCoord = (fx(point.x), fy(point.y), fz(point.z))
            if (newPointCoord not in existingPoints.keys()):
                newPoint = Point(newPointCoord[0], newPointCoord[1], newPointCoord[2])
                existingPoints[newPointCoord] = newPoint
                newPointsForCurrBlock.append(newPoint)
            else:
                newPointsForCurrBlock.append(existingPoints[newPointCoord])
        return(newPointsForCurrBlock)


    def extrude_top(self, targetBlocks: list[Block] | Block, name: str, dz: float, nz: int=1, gradz: float=1) -> tuple[Block] | Block:
        """
        Extrude a block using the top faces of the targetBlocks. The face of the
        new blocks is the same as the targetBlocks top faces. nx and ny are also
        preserved.
        """
        if (isinstance(targetBlocks, Block)):
            targetBlocks = [targetBlocks]

        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                targetBlock.points[4:],
                newPoints,
                fz=lambda z: z + dz
            )

            newBlocks.append(self.add_top(
                targetBlock, name, newPointsForCurrBlock, nz=nz, gradz=gradz
            ))

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])

    def extrude_bottom(self, targetBlocks: list[Block] | Block, name: str, dz: float, nz: int=1, gradz: float=1) -> tuple[Block] | Block:
        """
        Extrude a block using the bottom faces of the targetBlocks. The face of the
        new blocks is the same as the targetBlocks bottom faces. nx and ny are also
        preserved.
        """
        if (isinstance(targetBlocks, Block)):
            targetBlocks = [targetBlocks]

        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                targetBlock.points[:4],
                newPoints,
                fz=lambda z: z - dz
            )

            newBlocks.append(self.add_bottom(
                targetBlock, name, newPointsForCurrBlock, nz=nz, gradz=gradz
            ))

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])

    def extrude_front(self, targetBlocks: list[Block] | Block, name: str, dy: float, ny: int=1, grady: float=1) -> tuple[Block] | Block:
        """
        Extrude a block using the front faces of the targetBlocks. The face of the
        new blocks is the same as the targetBlocks front faces. nx and nz are also
        preserved.
        """
        if (isinstance(targetBlocks, Block)):
            targetBlocks = [targetBlocks]

        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                [targetBlock.points[0], targetBlock.points[1], targetBlock.points[4], targetBlock.points[5]],
                newPoints,
                fy=lambda y: y - dy
            )

            newBlocks.append(self.add_front(
                targetBlock, name, newPointsForCurrBlock, ny=ny, grady=grady
            ))

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])

    def extrude_back(self, targetBlocks: list[Block] | Block, name: str, dy: float, ny: int=1, grady: float=1) -> tuple[Block] | Block:
        """
        Extrude a block using the back faces of the targetBlocks. The face of the
        new blocks is the same as the targetBlocks back faces. nx and nz are also
        preserved.
        """
        if (isinstance(targetBlocks, Block)):
            targetBlocks = [targetBlocks]

        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                [targetBlock.points[2], targetBlock.points[3], targetBlock.points[6], targetBlock.points[7]],
                newPoints,
                fy=lambda y: y + dy
            )

            newBlocks.append(self.add_back(
                targetBlock, name, newPointsForCurrBlock, ny=ny, grady=grady
            ))

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])

    def extrude_left(self, targetBlocks: list[Block] | Block, name: str, dx: float, nx: int=1, gradx: float=1) -> tuple[Block] | Block:
        """
        Extrude a block using the back left of the targetBlocks. The face of the
        new blocks is the same as the targetBlocks back left. ny and nz are also
        preserved.
        """
        if (isinstance(targetBlocks, Block)):
            targetBlocks = [targetBlocks]

        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                [targetBlock.points[0], targetBlock.points[3], targetBlock.points[4], targetBlock.points[7]],
                newPoints,
                fx=lambda x: x - dx
            )

            newBlocks.append(self.add_left(
                targetBlock, name, newPointsForCurrBlock, nx=nx, gradx=gradx
            ))

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])

    def extrude_right(self, targetBlocks: list[Block] | Block, name: str, dx: float, nx: int=1, gradx: float=1) -> tuple[Block] | Block:
        """
        Extrude a block using the back right of the targetBlocks. The face of the
        new blocks is the same as the targetBlocks back right. ny and nz are also
        preserved.
        """
        if (isinstance(targetBlocks, Block)):
            targetBlocks = [targetBlocks]

        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                [targetBlock.points[1], targetBlock.points[2], targetBlock.points[5], targetBlock.points[6]],
                newPoints,
                fx=lambda x: x + dx
            )

            newBlocks.append(self.add_right(
                targetBlock, name, newPointsForCurrBlock, nx=nx, gradx=gradx
            ))

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])

    def extrude_normal(
            self,
            targetBlock: Block,
            facename: str,
            name: str,
            length: float,
            n: int=1,
            grad: float=1
        ) -> Block:
        """
        Extrude a block from the normal face of the target block.

        Equivalence between `facename` and new block generation function:
        - `top`: `add_top(...)`
        - `bottom`: `add_bottom(...)`
        - `left`: `add_left(...)`
        - `right`: `add_right(...)`
        - `front`: `add_front(...)`
        - `back`: `add_back(...)`

        Parameters
        ----------
        targetBlock : Block
            Target block to extrude.
        facename : str
            Name of the face to extrude from the `targetBlock`. Options (`top`,
            `bottom`, `left`, `right`, `front`, `back`).
        name : str
            Name of the extruded block.
        length : float
            Length of the extrusion.
        n : int
            Number of cells along the extrusion (default `1`).
        grad : float
            Grading along the extrusion (default `1`).
        """
        check_type("targetBlock", targetBlock, Block)
        check_type("facename", facename, str)
        check_value("facename", facename, _FACE_NAME_TYPES)
        check_type("name", name, str)
        check_type("length", length, (float, int))
        check_type("n", n, int)
        check_type("grad", grad, (float, int))

        normalVector: Vector = targetBlock.get_face_normal(facename)
        normalVector.normalize(length)

        facePoints = targetBlock.get_face(facename)
        newPoints = []
        for point in facePoints:
            newPos = Vector(point.x, point.y, point.z) + normalVector
            newPoints.append(Point(newPos.x, newPos.y, newPos.z))

        if (facename == 'top'):
            return(self.add_top(targetBlock=targetBlock, name=name, points=newPoints, nz=n, gradz=grad))
        if (facename == 'bottom'):
            newPoints[1], newPoints[3] = newPoints[3], newPoints[1]
            return(self.add_bottom(targetBlock=targetBlock, name=name, points=newPoints, nz=n, gradz=grad))
        if (facename == 'left'):
            newPoints[1], newPoints[2], newPoints[3] = newPoints[3], newPoints[1], newPoints[2]
            return(self.add_left(targetBlock=targetBlock, name=name, points=newPoints, nx=n, gradx=grad))
        if (facename == 'right'):
            newPoints[2], newPoints[3] = newPoints[3], newPoints[2]
            return(self.add_right(targetBlock=targetBlock, name=name, points=newPoints, nx=n, gradx=grad))
        if (facename == 'front'):
            newPoints[2], newPoints[3] = newPoints[3], newPoints[2]
            return(self.add_front(targetBlock=targetBlock, name=name, points=newPoints, ny=n, grady=grad))
        if (facename == 'back'):
            newPoints[0], newPoints[1], newPoints[3] = newPoints[3], newPoints[0], newPoints[1]
            return(self.add_back(targetBlock=targetBlock, name=name, points=newPoints, ny=n, grady=grad))


    def extrude_normal_arc(
            self,
            targetBlock: Block,
            facename: str,
            name: str,
            angleSpan: float,
            arcCenter: Vector,
            nt: int=1,
            grad: float=1,
            rotationAxis: str='z'
        ) -> Block:
        """
        Extrude arc block, curved along the `rotationAxis`, from the normal face
        of the target block. Fully rely on `self.extrude_normal(...)`

        Parameters
        ----------
        targetBlock : Block
            Target block to extrude.
        facename : str
            Name of the face to extrude from the `targetBlock`. Options (`top`,
            `bottom`, `left`, `right`, `front`, back`).
        name : str
            Name of the extruded block.
        angleSpan : float
            Arc angle in degrees. Create an arc in the anti-clockwise
            orientation if `angleSpan` is positive.
        arcCenter : Vector
            Origin position of the arc.
        nt : int
            Number of cells along the extrusion (default `1`).
        grad : float
            Grading along the extrusion (default `1`).
        rotationAxis : str
            Arc rotation axis around a cylinder. Options (`x`, `y`, `z`).
        """
        check_type("targetBlock", targetBlock, Block)
        check_type("facename", facename, str)
        check_value("facename", facename, _FACE_NAME_TYPES)
        check_type("name", name, str)
        check_type("angleSpan", angleSpan, (float, int))
        check_type("arcCenter", arcCenter, Vector)
        check_type("nt", nt, int)
        check_type("rotationAxis", rotationAxis, str)
        check_value("rotationAxis", rotationAxis, {'x', 'y', 'z'})

        newBlock = self.extrude_normal(targetBlock, facename, name, length=0, n=nt, grad=grad)

        if (facename == "right"):
            points = newBlock.rightFace()
            arcPoints = [(0, 1), (2, 3), (4, 5), (6, 7)]
        elif (facename == "left"):
            points = newBlock.leftFace()
            arcPoints = [(0, 1), (2, 3), (4, 5), (6, 7)]
        elif (facename == "front"):
            points = newBlock.frontFace()
            arcPoints = [(0, 3), (2, 1), (4, 7), (6, 5)]
        elif (facename == "back"):
            points = newBlock.backFace()
            arcPoints = [(0, 3), (2, 1), (4, 7), (6, 5)]
        elif (facename == "top"):
            points = newBlock.topFace()
            arcPoints = [(0, 4), (1, 5), (2, 6), (3, 7)]
        elif (facename == "bottom"):
            points = newBlock.bottomFace()
            arcPoints = [(0, 4), (1, 5), (2, 6), (3, 7)]

        #  Add arcs
        centerX = arcCenter.x if rotationAxis != 'x' else None
        centerY = arcCenter.y if rotationAxis != 'y' else None
        centerZ = arcCenter.z if rotationAxis != 'z' else None
        for pointA, pointB in arcPoints:
            newBlock.add_edge_arc(pointA, pointB, centerX, centerY, centerZ, isOrigin=True)

        # Compute displacement
        dx = arcCenter.x if rotationAxis != 'x' else 0
        dy = arcCenter.y if rotationAxis != 'y' else 0
        dz = arcCenter.z if rotationAxis != 'z' else 0

        # Update position
        for point in points:
            # Move to origin
            point.translate(-dx, -dy, -dz)

            # Rotate
            if (rotationAxis == 'x'):
                point.rotateX(angleSpan * np.pi/180)
            elif (rotationAxis == 'y'):
                point.rotateY(angleSpan * np.pi/180)
            elif (rotationAxis == 'z'):
                point.rotateZ(angleSpan * np.pi/180)

            # Back to initial location
            point.translate(dx, dy, dz)

        return(newBlock)


    def extrude_normal_ring_section(
            self,
            targetBlock: Block,
            facename: str,
            name: str,
            r: float,
            xCenter: float,
            yCenter: float,
            nr: int=1,
            grad: float=1
        ) -> Block:
        """
        Extrude a block from the normal face of the target block preserving the
        new radius from a specified arc center. The ring section axis is along
        the Z-direction.

        Equivalence between `facename` and new block generation function:
        - `left`: `add_left(...)`
        - `right`: `add_right(...)`
        - `front`: `add_front(...)`
        - `back`: `add_back(...)`

        Parameters
        ----------
        targetBlock : Block
            Target block to extrude.
        facename : str
            Name of the face to extrude from the `targetBlock`. Options (
            `left`, `right`, `front`, `back`).
        name : str
            Name of the extruded block.
        r : float
            New radius traced by the extrusion.
        xCenter : float
            X-coordinate of the axis center.
        yCenter : float
            Y-coordinate of the axis center.
        nr : int
            Number of cells along the extrusion (default `1`).
        grad : float
            Grading along the extrusion (default `1`).
        """
        check_type("targetBlock", targetBlock, Block)
        check_type("facename", facename, str)
        check_value("facename", facename, _FACE_NAME_TYPES)
        check_type("name", name, str)
        check_type("r", r, (float, int))
        check_positive("r", r, is_strict=True)
        check_type("xCenter", xCenter, (float, int))
        check_type("yCenter", yCenter, (float, int))
        check_type("nr", nr, int)
        check_positive("nr", nr, is_strict=True)
        check_type("grad", grad, (float, int))

        facePoints = targetBlock.get_face(facename)

        newPoints = []
        for point in facePoints:
            centerPoint = Vector(xCenter, yCenter, point.z)
            normalVector = point - centerPoint
            normalVector.normalize(r)
            newPos = normalVector + centerPoint
            newPoints.append(Point(newPos.x, newPos.y, point.z))

        newBlock = None

        if (facename == 'left'):
            newPoints[1], newPoints[2], newPoints[3] = newPoints[3], newPoints[1], newPoints[2]
            newBlock = self.add_left(
                targetBlock=targetBlock, name=name, points=newPoints,
                nx=nr, gradx=grad
            )

            lowZ  = 0.5 * (newPoints[0].z + newPoints[1].z)
            highZ = 0.5 * (newPoints[2].z + newPoints[3].z)
            newBlock.add_edge_arc(0, 3, x=xCenter, y=yCenter, z=lowZ, isOrigin=True)
            newBlock.add_edge_arc(4, 7, x=xCenter, y=yCenter, z=highZ, isOrigin=True)

        if (facename == 'right'):
            newPoints[2], newPoints[3] = newPoints[3], newPoints[2]
            newBlock = self.add_right(
                targetBlock=targetBlock, name=name, points=newPoints,
                nx=nr, gradx=grad
            )

            lowZ  = 0.5 * (newPoints[0].z + newPoints[1].z)
            highZ = 0.5 * (newPoints[2].z + newPoints[3].z)
            newBlock.add_edge_arc(1, 2, x=xCenter, y=yCenter, z=lowZ, isOrigin=True)
            newBlock.add_edge_arc(5, 6, x=xCenter, y=yCenter, z=highZ, isOrigin=True)

        if (facename == 'front'):
            newPoints[2], newPoints[3] = newPoints[3], newPoints[2]
            newBlock = self.add_front(
                targetBlock=targetBlock, name=name, points=newPoints,
                ny=nr, grady=grad
            )

            lowZ  = 0.5 * (newPoints[0].z + newPoints[1].z)
            highZ = 0.5 * (newPoints[2].z + newPoints[3].z)
            newBlock.add_edge_arc(0, 1, x=xCenter, y=yCenter, z=lowZ, isOrigin=True)
            newBlock.add_edge_arc(4, 5, x=xCenter, y=yCenter, z=highZ, isOrigin=True)

        if (facename == 'back'):
            newPoints[0], newPoints[1], newPoints[3] = newPoints[3], newPoints[0], newPoints[1]
            newBlock = self.add_back(
                targetBlock=targetBlock, name=name, points=newPoints,
                ny=nr, grady=grad
            )

            lowZ  = 0.5 * (newPoints[0].z + newPoints[1].z)
            highZ = 0.5 * (newPoints[2].z + newPoints[3].z)
            newBlock.add_edge_arc(2, 3, x=xCenter, y=yCenter, z=lowZ, isOrigin=True)
            newBlock.add_edge_arc(6, 7, x=xCenter, y=yCenter, z=highZ, isOrigin=True)

        return(newBlock)


    def add_by_symmetry_x(
            self,
            name: str,
            faceToClone: list[Point],
            targetFaceToAttach: list[Point],
            nx: int=1
        ) -> None:
        self.create_block(name, [
            Point(-targetFaceToAttach[0].x, targetFaceToAttach[0].y, targetFaceToAttach[0].z),
            faceToClone[0],
            faceToClone[1],
            Point(-targetFaceToAttach[1].x, targetFaceToAttach[1].y, targetFaceToAttach[1].z),
            Point(-targetFaceToAttach[2].x, targetFaceToAttach[2].y, targetFaceToAttach[2].z),
            faceToClone[2],
            faceToClone[3],
            Point(-targetFaceToAttach[3].x, targetFaceToAttach[3].y, targetFaceToAttach[3].z),
        ], nx=nx)


    def print_blocks(self) -> str:
        text = "blocks\n"
        text += "(\n"
        for block in self.blocks:
            if (self.isReducedCells):
                block.nx = 1
                block.ny = 1
                block.nz = 1
            if (block.isPrint):
                text += f"{tab}{block}\n"

        text += ");\n"
        return(text)

    def print_points(self) -> str:
        self.allPoints = [
            point
            for block in self.blocks
            for point in block.points
            if point.isIndexed
        ]

        # Find duplicate points
        if (self.isMergeCoincidentPoints and self.isSafeCoincidenceMode):
            self.pointsPlaced = []
            alreadyPlaced = []
            for point in tqdm.tqdm(self.allPoints, desc=f'{self.region} points duplicate'):
                if (point in self.pointsPlaced):
                    alreadyPlaced.append(point)
                else:
                    self.pointsPlaced.append(point)

        elif (self.isMergeCoincidentPoints and not self.isSafeCoincidenceMode):
            self.pointsPlaced = []
            alreadyPlaced = []
            seen = set()

            for point in tqdm.tqdm(self.allPoints, desc=f"{self.region} points duplicate"):
                if (point in seen):
                    alreadyPlaced.append(point)
                else:
                    seen.add(point)
                    self.pointsPlaced.append(point)

        else:
            self.pointsPlaced = self.allPoints


        # Set unique id to each point
        for i, point in enumerate(self.pointsPlaced):
            self.pointsPlaced[i].id = i

        # Get unique list of id
        pointsIds = list(set([p.id for p in self.pointsPlaced]))

        # Filter unique list of points
        self.pointsPlaced = [self.pointsPlaced[pointId] for pointId in pointsIds]

        # Change id of duplicated points
        if (self.isMergeCoincidentPoints and self.isSafeCoincidenceMode):
            for point in tqdm.tqdm(alreadyPlaced, desc=f'{self.region} points change id'):
                for pointUnique in self.pointsPlaced:
                    if (point == pointUnique):
                        point.id = pointUnique.id
                        break

        elif (self.isMergeCoincidentPoints and not self.isSafeCoincidenceMode):
            point_to_id = {
                p: pid for p, pid in zip(self.pointsPlaced, pointsIds)
            }

            for point in tqdm.tqdm(alreadyPlaced, desc=f'{self.region} points change id'):
                pid = point_to_id.get(point)
                if (pid is not None):
                    point.id = pid


        # Sort list of points by id
        pointsSorted = sorted(self.pointsPlaced, key=lambda p: p.id)

        # Generate text
        text = "vertices\n"
        text += "(\n"
        for point in pointsSorted:
            text += f"{tab}{point}\n"
        text += ");\n"
        return(text)

    def print_edges(self) -> str:
        text = "edges\n"
        text += "(\n"
        pointIdEdges = []
        for block in self.blocks:
            for edge in block.edges:
                edgePoints = (edge.point1.id, edge.point2.id)
                if (edgePoints not in pointIdEdges and edgePoints[::-1] not in pointIdEdges):
                    text += f"{tab}{edge}\n"
                    pointIdEdges.append(edgePoints)

            for edgeProjection in block.edgeProjection:
                text += f"{tab}projectCurve {edgeProjection['verticeIdx1']} {edgeProjection['verticeIdx2']} ({edgeProjection['geometryNames']})\n"

        text += ");\n"
        return(text)

    def print_faces(self) -> str:
        text = "faces\n(\n"
        for i, block in enumerate(self.blocks):
            for faceProjection in block.faceProjection:
                text += f"{tab}project ({i} {faceProjection['faceId']}) {faceProjection['geometryName']}\n"
        text += ");\n"
        return(text)

    def print_boundaries(self) -> str:
        if (self.isMergeCoincidentPoints):
            mergedFaces  = [f1 for f1, f2 in self.mergePatchPairs] + [f2 for f1, f2 in self.mergePatchPairs]
            mergedFaces += [f1 for f1, f2 in self.baffleFaces] + [f2 for f1, f2 in self.baffleFaces]

            coupledFaces = self.get_overlapping_faces(overlappingFaces=mergedFaces)

            for face_i, face_j in coupledFaces:
                if (face_i.boundaryType == "mappedWall"):
                    continue

                face_i.isPrint = False
                face_j.isPrint = False

        text = "boundary\n"
        text += "(\n"
        for face in self.faces:
            if (face.isPrint and not face.is_empty):
                text += f"{face}\n"
        text += ");\n"
        return(text)

    def print_merge_patch_pairs(self) -> str:
        text = "mergePatchPairs\n(\n"
        for facei, facej in self.mergePatchPairs:
            if (isinstance(facei, str) and isinstance(facej, str)):
                text += f"{tab}({facei} {facej})\n"
            elif (isinstance(facei, Face) and isinstance(facej, Face)):
                text += f"{tab}({facei.name} {facej.name})\n"
            else:
                raise ValueError("mergePatchPairs must contains str or Face")
        text += ");\n"
        return(text)

    def print_geometries(self) -> str:
        """
        Print `geometry` section in the blockMeshDict. This section usually
        groups the geometries shape used for projection of edge and faces.
        """
        text = "geometry\n{\n"

        # Spheres
        for sphere in self.spheres:
            text += f"{tab}{sphere['name']}\n"
            text += f"{tab}"+"{\n"
            text += f"{2*tab}type   sphere;\n"
            text += f"{2*tab}origin ({' '.join([str(e) for e in list(sphere['origin'])])});\n"
            text += f"{2*tab}radius {sphere['radius']};\n"
            text += f"{tab}"+"}\n"

        # Cylinders
        for cylinder in self.cylinders:
            text += f"{tab}{cylinder['name']}\n"
            text += f"{tab}"+"{\n"
            text += f"{2*tab}type   cylinder;\n"
            text += f"{2*tab}point1 ({' '.join([str(e) for e in list(cylinder['point1'])])});\n"
            text += f"{2*tab}point2 ({' '.join([str(e) for e in list(cylinder['point2'])])});\n"
            text += f"{2*tab}radius {cylinder['radius']};\n"
            text += f"{tab}"+"}\n"

        # Cones
        for cone in self.cones:
            text += f"{tab}{cone['name']}\n"
            text += f"{tab}"+"{\n"
            text += f"{2*tab}type       cone;\n"
            text += f"{2*tab}point1     ({' '.join([str(e) for e in list(cone['point1'])])});\n"
            text += f"{2*tab}point2     ({' '.join([str(e) for e in list(cone['point2'])])});\n"
            text += f"{2*tab}radius1    {cone['radius1']};\n"
            text += f"{2*tab}radius2    {cone['radius2']};\n"
            text += f"{tab}"+"}\n"

        text += "}\n"
        return(text)


    @OpenFOAMFile._write_to_file
    def export_to_openfoam(self):
        """
        Export the mesh into OpenFOAM's blockMeshDict.
        """
        Mesh.export_to_openfoam(self)

        text = ""

        text += addParameter("scale", self.scale, isAddExtraLine=True)

        text += self.print_geometries()+"\n"

        text += self.print_points()+"\n"

        text += self.print_blocks()+"\n"

        text += self.print_edges()+"\n"

        text += self.print_faces()+"\n"

        text += self.print_boundaries()+"\n"

        text += self.print_merge_patch_pairs()+"\n"

        return(text)

    # =========================================================================
    # 1D-TH automated boundary condition generation
    # =========================================================================

    def generate_pipe_network_bc(
        self,
        isTurbulent: bool = False,
        inletBCs: dict | None = None,
        outletBCs: dict | None = None,
        outputDir: str | None = None,
        defaultLossCoeff: float = 0.0,
        pumpBCs: dict | None = None,
    ) -> None:
        """
        Generate OpenFOAM boundary condition files for a 1D pipe network.

        Analyses the connections recorded via ``connect_pipes`` /
        ``connect_pipes_custom_names`` / ``add_pipe_1D_from_direction`` to
        determine T-junction topology and writes the ``0/{region}/`` BC files
        automatically.

        Parameters
        ----------
        isTurbulent : bool
            If ``True``, also write ``k`` and ``epsilon`` BC files.
        inletBCs : dict | None
            Per-patch inlet BCs.  Format::

                {'patchName': {'U': (ux, uy, uz), 'T': T0, 'p_rgh': p0,
                               'k': k0, 'epsilon': eps0}}

            Use ``None`` as a field value for ``zeroGradient``.
        outletBCs : dict | None
            Same format as *inletBCs*.
        outputDir : str | None
            Directory where BC files are written.  Defaults to
            ``0/{self.region}`` (or ``0`` when ``self.region`` is empty).
        defaultLossCoeff : float
            Loss coefficient applied to the regex catch-all in ``p_rgh``
            (default 0.0).
        """
        import os
        from collections import defaultdict

        if inletBCs is None:
            inletBCs = {}
        if outletBCs is None:
            outletBCs = {}

        if outputDir is None:
            outputDir = os.path.join("0", self.region) if self.region else "0"

        os.makedirs(outputDir, exist_ok=True)

        # ------------------------------------------------------------------ #
        # Analyse connections to find T-junctions
        # ------------------------------------------------------------------ #
        # Group connections by upstream pipe-face (splits) and downstream
        # pipe-face (merges).
        splits = defaultdict(list)
        merges = defaultdict(list)
        for conn in self._1dth_connections:
            splits[(conn['from_pipe'], conn['from_face'])].append(conn)
            merges[(conn['to_pipe'],   conn['to_face'])].append(conn)

        # Build per-patch metadata
        # patch_info[name] = {connectedPatches, correctFluxAndAreas, loss_coeff, is_owner}
        patch_info: dict[str, dict] = {}

        for conn in self._1dth_connections:
            if conn['outlet_patch'] not in patch_info:
                patch_info[conn['outlet_patch']] = {
                    'connectedPatches': [],
                    'correctFluxAndAreas': False,
                    'loss_coeff': conn['loss_coeff'],
                    'is_owner': True,
                }
            if conn['inlet_patch'] not in patch_info:
                patch_info[conn['inlet_patch']] = {
                    'connectedPatches': [],
                    'correctFluxAndAreas': False,
                    'loss_coeff': 0,
                    'is_owner': False,
                }

        # Splits: one upstream face → multiple downstream patches
        for (_fp, _ff), conns in splits.items():
            if len(conns) > 1:
                all_inlets = [c['inlet_patch'] for c in conns]
                for conn in conns:
                    siblings = [p for p in all_inlets if p != conn['inlet_patch']]
                    # Outlet patches (duplicated → correctFluxAndAreas)
                    patch_info[conn['outlet_patch']]['connectedPatches'] = siblings
                    patch_info[conn['outlet_patch']]['correctFluxAndAreas'] = True
                    # Inlet patches list the same siblings
                    patch_info[conn['inlet_patch']]['connectedPatches'] = siblings

        # Merges: multiple upstream patches → one downstream face
        for (_tp, _tf), conns in merges.items():
            if len(conns) > 1:
                all_outlets = [c['outlet_patch'] for c in conns]
                for conn in conns:
                    siblings = [p for p in all_outlets if p != conn['outlet_patch']]
                    # Inlet patches (duplicated → correctFluxAndAreas)
                    patch_info[conn['inlet_patch']]['connectedPatches'] = siblings
                    patch_info[conn['inlet_patch']]['correctFluxAndAreas'] = True
                    # Outlet patches list the same siblings
                    patch_info[conn['outlet_patch']]['connectedPatches'] = siblings

        # ------------------------------------------------------------------ #
        # Attach pump data to the relevant (owner) patch entries
        # ------------------------------------------------------------------ #
        if pumpBCs:
            for patch_name, pump_data in pumpBCs.items():
                if patch_name in patch_info:
                    patch_info[patch_name]['pump'] = pump_data
                else:
                    # Pump on a simple connection not yet in patch_info
                    patch_info[patch_name] = {
                        'connectedPatches': [],
                        'correctFluxAndAreas': False,
                        'loss_coeff': 0,
                        'is_owner': True,
                        'pump': pump_data,
                    }

        # ------------------------------------------------------------------ #
        # Write files
        # ------------------------------------------------------------------ #
        _write = lambda name, text: open(os.path.join(outputDir, name), 'w').write(text)

        _write('U',       self._gen_U_bc(patch_info, inletBCs, outletBCs))
        _write('p_rgh',   self._gen_p_rgh_bc(patch_info, inletBCs, outletBCs, defaultLossCoeff))
        _write('T',       self._gen_T_bc(patch_info, inletBCs, outletBCs))
        if isTurbulent:
            _write('k',       self._gen_k_bc(patch_info, inletBCs, outletBCs))
            _write('epsilon', self._gen_epsilon_bc(patch_info, inletBCs, outletBCs))

    # ---------------------------------------------------------------------- #
    # Private BC file builders
    # ---------------------------------------------------------------------- #

    @staticmethod
    def _of_header(class_: str, object_: str) -> str:
        return (
            "/*--------------------------------*- C++ -*----------------------------------*\\\n"
            "| =========                 |                                                 |\n"
            "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
            "|  \\\\    /   O peration     | Version:  v2412                                 |\n"
            "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n"
            "|    \\\\/     M anipulation  |                                                 |\n"
            "\\*---------------------------------------------------------------------------*/\n"
            "FoamFile\n{\n"
            "    version     2.0;\n"
            "    format      ascii;\n"
            f"    class       {class_};\n"
            f"    object      {object_};\n"
            "}\n"
            "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n"
        )

    @staticmethod
    def _junction_U_entry(name: str, info: dict) -> str:
        lines = [f"    {name}\n    {{"]
        lines.append("        type            conditionalCyclicAMI;")
        lines.append("        patchType       discontinuousCyclicAMI;")
        if info['connectedPatches']:
            cp = ' '.join(info['connectedPatches'])
            lines.append(f"        connectedPatches ({cp});")
        if info['correctFluxAndAreas']:
            lines.append("        correctFluxAndAreas true;")
        lines.append("    }")
        return '\n'.join(lines) + '\n'

    @staticmethod
    def _pump_subdict(pump: dict) -> str:
        """Return the indented pump { ... } block for a p_rgh patch entry."""
        model = pump.get('model_type', 'homologous')
        out = ["        pump", "        {"]
        if model == 'homologous':
            out.append(f"            type            homologous;")
            for key in ('QR', 'HR', 'omegaR', 'omega0', 'inertia', 'TR', 'rhoR'):
                out.append(f"            {key:<16}{pump.get(key, 0)};")
            trip = pump.get('trip_type', 'none')
            if trip != 'none':
                out.append("            trip")
                out.append("            {")
                out.append(f"                type            {trip};")
                if trip == 'time':
                    out.append(f"                tripTime        {pump.get('trip_time', 5.0)};")
                # coded trip: no extra parameters needed here
                out.append("            }")
        elif model == 'polynomial':
            out.append(f"            type            polynomial;")
            coeffs = pump.get('poly_coeffs', '1.0').strip()
            out.append(f"            coeffs          ({coeffs});")
            out.append(f"            nominalSpeed    {pump.get('poly_nominal_speed', 1500.0)};")
            speed_table = pump.get('poly_speed_table', '').strip()
            if speed_table:
                pairs = [p.strip().split() for p in speed_table.split(';') if p.strip()]
                tbl = ' '.join(f"({p[0]} {p[1]})" for p in pairs if len(p) >= 2)
                out.append(f"            speedTable      table ({tbl});")
        out.append("        }")
        return '\n'.join(out)

    @staticmethod
    def _junction_p_rgh_entry(name: str, info: dict) -> str:
        lines = [f"    {name}\n    {{"]
        lines.append("        type            pressureJumpAMI;")
        lines.append("        patchType       discontinuousCyclicAMI;")
        lines.append("        bernoulli       off;")
        if info['is_owner'] and info['loss_coeff'] != 0:
            lines.append(f"        lossCoeff       {info['loss_coeff']};")
        if info.get('connectedPatches'):
            cp = ' '.join(info['connectedPatches'])
            lines.append(f"        connectedPatches ({cp});")
        if info.get('correctFluxAndAreas'):
            lines.append("        correctFluxAndAreas true;")
        if info.get('pump'):
            lines.append(BlockMesh._pump_subdict(info['pump']))
        lines.append("    }")
        return '\n'.join(lines) + '\n'

    @staticmethod
    def _inlet_outlet_entry(field: str, name: str, value) -> str:
        """Return a single boundaryField entry for an inlet or outlet patch.

        ``value`` may be:
          - None            → zeroGradient
          - scalar / tuple  → fixedValue (legacy)
          - dict with 'type' and 'params' keys → rich BC (dispatches to _rich_bc_entry)
        """
        if isinstance(value, dict) and 'type' in value:
            return BlockMesh._rich_bc_entry(field, name, value['type'],
                                            value.get('params', {}))
        if value is None:
            return f"    {name}\n    {{\n        type            zeroGradient;\n    }}\n"
        if field == 'U':
            v = value if isinstance(value, (list, tuple)) else (value, 0, 0)
            return (f"    {name}\n    {{\n"
                    f"        type            fixedValue;\n"
                    f"        value           uniform ({v[0]} {v[1]} {v[2]});\n"
                    f"    }}\n")
        # Scalar fields
        return (f"    {name}\n    {{\n"
                f"        type            fixedValue;\n"
                f"        value           uniform {value};\n"
                f"    }}\n")

    @staticmethod
    def _rich_bc_entry(field: str, name: str, bc_type: str, params: dict) -> str:
        """Generate an OpenFOAM boundaryField entry for a named BC type."""

        def _s(v):
            """Format a scalar value."""
            return f"uniform {v}"

        def _v(vx, vy, vz):
            """Format a vector value."""
            return f"uniform ({vx} {vy} {vz})"

        body = f"        type            {bc_type};\n"

        if bc_type == "zeroGradient":
            pass  # no extra lines
        elif bc_type == "fixedValue":
            if field == "U":
                vx = params.get('Ux', 0.0)
                vy = params.get('Uy', 0.0)
                vz = params.get('Uz', 1.0)
                body += f"        value           {_v(vx, vy, vz)};\n"
            else:
                body += f"        value           {_s(params.get('value', 0.0))};\n"
        elif bc_type == "calculated":
            if field == "U":
                vx = params.get('Ux', 0.0)
                vy = params.get('Uy', 0.0)
                vz = params.get('Uz', 0.0)
                body += f"        value           {_v(vx, vy, vz)};\n"
            else:
                body += f"        value           {_s(params.get('value', 0.0))};\n"
        elif bc_type == "inletOutlet":
            if field == "U":
                vx = params.get('inletUx', 0.0)
                vy = params.get('inletUy', 0.0)
                vz = params.get('inletUz', 1.0)
                body += f"        inletValue      {_v(vx, vy, vz)};\n"
                body += f"        value           {_v(vx, vy, vz)};\n"
            else:
                iv = params.get('inletValue', 0.0)
                body += f"        inletValue      {_s(iv)};\n"
                body += f"        value           {_s(iv)};\n"
        elif bc_type == "slip":
            pass
        elif bc_type == "noSlip":
            pass
        elif bc_type == "symmetry":
            pass
        elif bc_type == "pressureInletOutletVelocity":
            body += f"        value           {_v(0, 0, 0)};\n"
        elif bc_type == "flowRateInletVelocity":
            body += f"        massFlowRate    {params.get('massFlowRate', 1.0)};\n"
            body += f"        value           {_v(0, 0, 0)};\n"
        elif bc_type == "fixedFluxPressure":
            body += f"        value           {_s(params.get('value', 0.0))};\n"
        elif bc_type == "prghPressure":
            body += f"        p               {_s(params.get('p', 1e5))};\n"
            body += f"        value           {_s(params.get('p', 1e5))};\n"
        elif bc_type == "prghTotalPressure":
            body += f"        p0              {_s(params.get('p0', 1e5))};\n"
            body += f"        value           {_s(params.get('p0', 1e5))};\n"
        elif bc_type == "kqRWallFunction":
            body += f"        value           {_s(params.get('value', 1e-6))};\n"
        elif bc_type == "epsilonWallFunction":
            body += f"        value           {_s(params.get('value', 1e-6))};\n"
        # fall-through: unknown type → emit as-is, user may need to edit manually

        return f"    {name}\n    {{\n{body}    }}\n"

    def _gen_U_bc(self, patch_info, inletBCs, outletBCs) -> str:
        junction_patches = {n: i for n, i in patch_info.items() if i['connectedPatches']}
        text  = self._of_header("volVectorField", "U")
        text += "dimensions      [0 1 -1 0 0 0 0];\n\n"
        text += "internalField   uniform (0 0 0);\n\n"
        text += "boundaryField\n{\n"
        text += "    pipeWall\n    {\n        type            slip;\n    }\n\n"

        if junction_patches:
            text += "    // T-junction patches\n\n"
            for name, info in junction_patches.items():
                text += self._junction_U_entry(name, info) + "\n"

        text += (
            '    ".*_inletAMI$|.*_outletAMI$"\n    {\n'
            '        type            conditionalCyclicAMI;\n'
            '        patchType       discontinuousCyclicAMI;\n'
            '    }\n\n'
        )
        for name, vals in inletBCs.items():
            text += self._inlet_outlet_entry('U', name, vals.get('U')) + "\n"
        for name, vals in outletBCs.items():
            text += self._inlet_outlet_entry('U', name, vals.get('U')) + "\n"
        text += "}\n\n\n// ************************************************************************* //\n"
        return text

    def _gen_p_rgh_bc(self, patch_info, inletBCs, outletBCs, defaultLossCoeff) -> str:
        junction_patches = {n: i for n, i in patch_info.items() if i['connectedPatches']}
        # Non-junction owner patches needing explicit entries: non-zero lossCoeff OR pump
        owner_patches = {n: i for n, i in patch_info.items()
                         if i['is_owner']
                         and (i['loss_coeff'] != 0 or i.get('pump'))
                         and n not in junction_patches}

        text  = self._of_header("volScalarField", "p_rgh")
        text += "dimensions      [1 -1 -2 0 0 0 0];\n\n"
        text += "internalField   uniform 0;\n\n"
        text += "boundaryField\n{\n"
        text += "    pipeWall\n    {\n        type            zeroGradient;\n    }\n\n"

        if junction_patches:
            text += "    // T-junction patches\n\n"
            for name, info in junction_patches.items():
                text += self._junction_p_rgh_entry(name, info) + "\n"

        if owner_patches:
            text += "    // Connection patches with non-zero lossCoeff\n\n"
            for name, info in owner_patches.items():
                text += self._junction_p_rgh_entry(name, info) + "\n"

        text += (
            '    ".*_inletAMI$|.*_outletAMI$"\n    {\n'
            '        type            pressureJumpAMI;\n'
            '        patchType       discontinuousCyclicAMI;\n'
            '        bernoulli       off;\n'
            f'        lossCoeff       {defaultLossCoeff};\n'
            '    }\n\n'
        )
        for name, vals in inletBCs.items():
            text += self._inlet_outlet_entry('p_rgh', name, vals.get('p_rgh')) + "\n"
        for name, vals in outletBCs.items():
            text += self._inlet_outlet_entry('p_rgh', name, vals.get('p_rgh')) + "\n"
        text += "}\n\n\n// ************************************************************************* //\n"
        return text

    def _gen_T_bc(self, patch_info, inletBCs, outletBCs) -> str:
        text  = self._of_header("volScalarField", "T")
        text += "dimensions      [0 0 0 1 0 0 0];\n\n"
        text += "internalField   uniform 300;\n\n"
        text += "boundaryField\n{\n"
        text += "    pipeWall\n    {\n        type            zeroGradient;\n    }\n\n"
        text += (
            '    ".*"\n    {\n'
            '        type            discontinuousCyclicAMI;\n'
            '        patchType       discontinuousCyclicAMI;\n'
            '    }\n\n'
        )
        for name, vals in inletBCs.items():
            text += self._inlet_outlet_entry('T', name, vals.get('T')) + "\n"
        for name, vals in outletBCs.items():
            text += self._inlet_outlet_entry('T', name, vals.get('T')) + "\n"
        text += "}\n\n\n// ************************************************************************* //\n"
        return text

    def _gen_k_bc(self, patch_info, inletBCs, outletBCs) -> str:
        text  = self._of_header("volScalarField", "k")
        text += "dimensions      [0 2 -2 0 0 0 0];\n\n"
        text += "internalField   uniform 1e-6;\n\n"
        text += "boundaryField\n{\n"
        text += "    pipeWall\n    {\n        type            kqRWallFunction;\n        value           uniform 1e-6;\n    }\n\n"
        text += (
            '    ".*"\n    {\n'
            '        type            discontinuousCyclicAMI;\n'
            '        patchType       discontinuousCyclicAMI;\n'
            '    }\n\n'
        )
        for name, vals in inletBCs.items():
            text += self._inlet_outlet_entry('k', name, vals.get('k')) + "\n"
        for name, vals in outletBCs.items():
            text += self._inlet_outlet_entry('k', name, vals.get('k')) + "\n"
        text += "}\n\n\n// ************************************************************************* //\n"
        return text

    def _gen_epsilon_bc(self, patch_info, inletBCs, outletBCs) -> str:
        text  = self._of_header("volScalarField", "epsilon")
        text += "dimensions      [0 2 -3 0 0 0 0];\n\n"
        text += "internalField   uniform 1e-6;\n\n"
        text += "boundaryField\n{\n"
        text += "    pipeWall\n    {\n        type            epsilonWallFunction;\n        value           uniform 1e-6;\n    }\n\n"
        text += (
            '    ".*"\n    {\n'
            '        type            discontinuousCyclicAMI;\n'
            '        patchType       discontinuousCyclicAMI;\n'
            '    }\n\n'
        )
        for name, vals in inletBCs.items():
            text += self._inlet_outlet_entry('epsilon', name, vals.get('epsilon')) + "\n"
        for name, vals in outletBCs.items():
            text += self._inlet_outlet_entry('epsilon', name, vals.get('epsilon')) + "\n"
        text += "}\n\n\n// ************************************************************************* //\n"
        return text


class BlockMeshWedge(BlockMesh):
    """
    Special blockMesh builder for wedge geometry.
    The wedge faces are called "front" and "back".

    Parameters
    ----------
    appertureAngle : float
        Wedge angle in degree

    Attributes
    ----------
    faceFrontWedge : Face
        Front face of the wedge
    faceBackWedge : Face
        Back face of the wedge
    """
    def __init__(
            self,
            appertureAngle: float,
            region: str="",
            scale: float=1
        ):
        super().__init__(region, scale)

        self.appertureAngle = appertureAngle

        self.faceFrontWedge = Face("front", boundaryType='wedge')
        self.faceBackWedge  = Face("back", boundaryType='wedge')

        self.add_boundary(self.faceFrontWedge)
        self.add_boundary(self.faceBackWedge)


    @property
    def appertureAngle(self):
        return self._appertureAngle

    @appertureAngle.setter
    def appertureAngle(self, appertureAngle) -> None:
        check_type("appertureAngle", appertureAngle, (float, int))
        self._appertureAngle = appertureAngle * np.pi/180


    def create_wedge(
            self,
            name: str,
            innerRadius: float,
            outerRadius: float,
            lowZ: float,
            highZ: float,
            nr: int, nz: int
        ) -> Block:
        """
        Redefined `BlockMesh.create_wedge` by adding wedge patches
        """
        block = super().create_wedge(
            name, innerRadius, outerRadius, lowZ, highZ, self.appertureAngle*180/np.pi, nr, nz
        )

        self.faceFrontWedge.add_sub_face(block.frontFace())
        self.faceBackWedge.add_sub_face(block.backFace())

        return(block)


    def create_wedge_conical(
            self,
            name: str,
            innerRadiusBottom: float,
            outerRadiusBottom: float,
            innerRadiusTop: float,
            outerRadiusTop: float,
            lowZ: float,
            highZ: float,
            nr: int,
            nz: int
        ) -> Block:
        """
        Redefined `BlockMesh.create_wedge_conical` by adding wedge patches
        """
        block = super().create_wedge_conical(
            name,
            innerRadiusBottom, outerRadiusBottom,
            innerRadiusTop, outerRadiusTop,
            lowZ, highZ,
            self.appertureAngle*180/np.pi,
            nr, nz
        )

        self.faceFrontWedge.add_sub_face(block.frontFace())
        self.faceBackWedge.add_sub_face(block.backFace())

        return(block)


    def extrude_top(self, targetBlocks: list[Block], name: str, dz: float, nz: int=1) -> tuple[Block]:
        """
        Redefined `BlockMesh.extrude_top` by adding wedge patches
        """
        blocks = super().extrude_top(targetBlocks, name, dz, nz)

        if (isinstance(blocks, Block)):
            self.faceFrontWedge.add_sub_face(blocks.frontFace())
            self.faceBackWedge.add_sub_face(blocks.backFace())
        else:
            for block in blocks:
                self.faceFrontWedge.add_sub_face(block.frontFace())
                self.faceBackWedge.add_sub_face(block.backFace())

        return blocks


    def extrude_bottom(self, targetBlocks: list[Block], name: str, dz: float, nz: int=1) -> tuple[Block]:
        """
        Redefined `BlockMesh.extrude_bottom` by adding wedge patches
        """
        blocks = super().extrude_bottom(targetBlocks, name, dz, nz)

        if (isinstance(blocks, Block)):
            self.faceFrontWedge.add_sub_face(blocks.frontFace())
            self.faceBackWedge.add_sub_face(blocks.backFace())
        else:
            for block in blocks:
                self.faceFrontWedge.add_sub_face(block.frontFace())
                self.faceBackWedge.add_sub_face(block.backFace())

        return blocks


    def extrude_left(self, targetBlocks: list[Block], name: str, dr: float, nr: int=1) -> tuple[Block]:
        """
        Redefined `BlockMesh.extrude_left` by adding wedge patches and keeping
        the wedge angle hwile extruding
        """
        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                [targetBlock.points[0], targetBlock.points[3], targetBlock.points[4], targetBlock.points[7]],
                newPoints,
                fx=lambda x: x - dr*np.cos(self.appertureAngle/2),
                fy=lambda y: y - dr*np.sin(self.appertureAngle/2) if y > 0 else y + dr*np.sin(self.appertureAngle/2),
            )

            newBlock = self.add_left(
                targetBlock, name, newPointsForCurrBlock, nx=nr
            )

            newBlocks.append(newBlock)
            self.faceFrontWedge.add_sub_face(newBlock.frontFace())
            self.faceBackWedge.add_sub_face(newBlock.backFace())

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])


    def extrude_right(self, targetBlocks: list[Block], name: str, dr: float, nr: int=1) -> tuple[Block]:
        """
        Redefined `BlockMesh.extrude_right` by adding wedge patches and keeping
        the wedge angle hwile extruding
        """
        newBlocks = []
        newPoints: dict[Point] = {}
        for targetBlock in targetBlocks:
            newPointsForCurrBlock = self.get_points_for_block(
                [targetBlock.points[1], targetBlock.points[2], targetBlock.points[5], targetBlock.points[6]],
                newPoints,
                fx=lambda x: x + dr*np.cos(self.appertureAngle/2),
                fy=lambda y: y - dr*np.sin(self.appertureAngle/2) if y < 0 else y + dr*np.sin(self.appertureAngle/2),
            )

            newBlock = self.add_right(
                targetBlock, name, newPointsForCurrBlock, nx=nr
            )

            newBlocks.append(newBlock)
            self.faceFrontWedge.add_sub_face(newBlock.frontFace())
            self.faceBackWedge.add_sub_face(newBlock.backFace())

        if (len(newBlocks) > 1):
            return tuple(newBlocks)
        return(newBlocks[0])


    def add_right_face_edge_polyline(self, block: Block, rzCoords: list[tuple]) -> None:
        """
        Deforme the right face of the mesh following the rzCoords list in (r, z).

        Parameters
        ----------
        block : Block
            Block to attach the face deformation
        rzCoords : list[tuple]
            List of (r, z) tuple
        """
        pointsFront, pointsBack = [], []
        for r, z in rzCoords:
            pointsFront.append(Vector(
                r*np.cos(-self.appertureAngle/2),
                r*np.sin(-self.appertureAngle/2),
                z
            ))
            pointsBack.append(Vector(
                r*np.cos(self.appertureAngle/2),
                r*np.sin(self.appertureAngle/2),
                z
            ))

        block.add_edge_polyline(
            pointIdx1=1,
            pointIdx2=5,
            points=pointsFront
        )
        block.add_edge_polyline(
            pointIdx1=2,
            pointIdx2=6,
            points=pointsBack
        )
