from foamForNuclear.checkvalue import check_type, check_value
from foamForNuclear.common import List, OpenFOAMDict, OpenFOAMList, tab
from foamForNuclear.openfoamFile import OpenFOAMFile
from foamForNuclear.timeProfile import TimeProfile


_LOGIC_BLOCK_TYPES = {
    "timeProfile", "adder", "derivative", "doublingTime", "firstOrder",
    "gain", "integrator", "limiter", "minMax",
    "pidController"
}
_LOGIC_BLOCK_INTERFACE_TYPES = {"value", "uniform", "faceZone", "cellZone"}
_COMPARISON_TYPES = {"minimum", "maximum"}


class LogicBlock:
    def __init__(
            self,
            name: str,
            type: str,
            outputRegionType: str,
            outputField: str,
            outputRegionName: str | None=None,
        ):
        self.name = name
        self.type = type
        self.outputRegionType = outputRegionType
        self.outputRegionName = outputRegionName
        self.outputField = outputField


    def getAsDict(self):
        outputDict = {
            "type": self.type,
            "outputRegionType": self.outputRegionType,
        }

        if (self.outputRegionName is not None):
            outputDict["outputRegionName"] = self.outputRegionName

        outputDict["outputField"] = self.outputField

        return(outputDict)


    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, name):
        check_type("name", name, str)
        self._name = name

    @property
    def type(self):
        return self._type

    @type.setter
    def type(self, type):
        check_type("type", type, str)
        check_value("type", type, _LOGIC_BLOCK_TYPES)
        self._type = type

    @property
    def outputRegionType(self):
        return self._outputRegionType

    @outputRegionType.setter
    def outputRegionType(self, outputRegionType):
        check_type("outputRegionType", outputRegionType, str)
        check_value("outputRegionType", outputRegionType, _LOGIC_BLOCK_INTERFACE_TYPES)
        self._outputRegionType = outputRegionType

    @property
    def outputRegionName(self):
        return self._outputRegionName

    @outputRegionName.setter
    def outputRegionName(self, outputRegionName):
        check_type("outputRegionName", outputRegionName, str, none_ok=True)
        self._outputRegionName = outputRegionName

    @property
    def outputField(self):
        return self._outputField

    @outputField.setter
    def outputField(self, outputField):
        check_type("outputField", outputField, str)
        self._outputField = outputField


class LogicBlockSISO(LogicBlock):
    def __init__(
            self,
            name: str,
            type: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None,
        ):
        super().__init__(
            name=name,
            type=type,
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField
        )
        self.inputRegionType = inputRegionType
        self.inputRegionName = inputRegionName
        self.inputField = inputField

    def getAsDict(self):
        outputDict = super().getAsDict()

        outputDict["inputRegionType"] = self.inputRegionType
        if (self.inputRegionName is not None):
            outputDict["inputRegionName"] = self.inputRegionName
        outputDict["inputField"] = self.inputField

        return outputDict


    @property
    def inputRegionType(self):
        return self._inputRegionType

    @inputRegionType.setter
    def inputRegionType(self, inputRegionType):
        check_type("inputRegionType", inputRegionType, str)
        check_value("inputRegionType", inputRegionType, _LOGIC_BLOCK_INTERFACE_TYPES)
        self._inputRegionType = inputRegionType

    @property
    def inputRegionName(self):
        return self._inputRegionName

    @inputRegionName.setter
    def inputRegionName(self, inputRegionName):
        check_type("inputRegionName", inputRegionName, str, none_ok=True)
        self._inputRegionName = inputRegionName

    @property
    def inputField(self):
        return self._inputField

    @inputField.setter
    def inputField(self, inputField):
        check_type("inputField", inputField, str)
        self._inputField = inputField



class LogicBlockMISO(LogicBlock):
    def __init__(
            self,
            name: str,
            type: str,
            inputRegionTypes: list[str] | List[str],
            inputRegionNames: list[str] | List[str],
            inputFields: list[str] | List[str],
            outputRegionType: str,
            outputField: str,
            outputRegionName: str | None=None,
        ):
        super().__init__(
            name=name,
            type=type,
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField
        )
        self.inputRegionTypes = inputRegionTypes
        self.inputRegionNames = inputRegionNames
        self.inputFields = inputFields

    def getAsDict(self):
        outputDict = super().getAsDict()

        outputDict["inputRegionTypes"] = self.inputRegionTypes
        outputDict["inputRegionNames"] = self.inputRegionNames
        outputDict["inputFields"] = self.inputFields

        return outputDict


    @property
    def inputRegionTypes(self):
        return self._inputRegionTypes

    @inputRegionTypes.setter
    def inputRegionTypes(self, inputRegionTypes):
        check_type("inputRegionTypes", inputRegionTypes, (list, List))
        for i, value in enumerate(inputRegionTypes):
            check_type(f"inputRegionTypes[{i}]", value, str)
            check_value(f"inputRegionTypes[{i}]", value, _LOGIC_BLOCK_INTERFACE_TYPES)
        if (isinstance(inputRegionTypes, List)):
            self._inputRegionTypes = inputRegionTypes
        else:
            self._inputRegionTypes = List(inputRegionTypes)

    @property
    def inputRegionNames(self):
        return self._inputRegionNames

    @inputRegionNames.setter
    def inputRegionNames(self, inputRegionNames):
        check_type("inputRegionNames", inputRegionNames, (list, List))
        if (isinstance(inputRegionNames, List)):
            self._inputRegionNames = inputRegionNames
        else:
            self._inputRegionNames = List(inputRegionNames)


    @property
    def inputFields(self):
        return self._inputFields

    @inputFields.setter
    def inputFields(self, inputFields):
        check_type("inputFields", inputFields, (list, List))
        if (isinstance(inputFields, List)):
            self._inputFields = inputFields
        else:
            self._inputFields = inputFields


class Adder(LogicBlockMISO):
    def __init__(
            self,
            name: str,
            inputRegionTypes: list[str] | List[str],
            inputRegionNames: list[str] | List[str],
            inputFields: list[str] | List[str],
            weights: list[float] | List[float],
            outputRegionType: str,
            outputField: str,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="adder",
            inputRegionTypes=inputRegionTypes,
            inputFields=inputFields,
            outputRegionType=outputRegionType,
            outputField=outputField,
            inputRegionNames=inputRegionNames,
            outputRegionName=outputRegionName
        )

        self.weights = List(weights)


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "weights": self.weights
        }, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def weights(self):
        return self._weights

    @weights.setter
    def weights(self, weights):
        check_type("weights", weights, (list, List))
        if (isinstance(weights, List)):
            self._weights = weights
        else:
            self._weights = List(weights)


class Derivative(LogicBlockSISO):
    def __init__(
            self,
            name: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            gain: float,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="derivative",
            inputRegionType=inputRegionType,
            inputField=inputField,
            outputRegionType=outputRegionType,
            outputField=outputField,
            inputRegionName=inputRegionName,
            outputRegionName=outputRegionName
        )

        self.gain = gain


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "gain": self.gain
        }, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def gain(self):
        return self._gain

    @gain.setter
    def gain(self, gain):
        check_type("gain", gain, (float, int))
        self._gain = gain


class DoublingTime(LogicBlockSISO):
    def __init__(
            self,
            name: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="doublingTime",
            inputRegionType=inputRegionType,
            inputField=inputField,
            outputRegionType=outputRegionType,
            outputField=outputField,
            inputRegionName=inputRegionName,
            outputRegionName=outputRegionName
        )


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict(), name=self.name)
        return outputDict.__repr__(depth)


class FirstOrder(LogicBlockSISO):
    def __init__(
            self,
            name: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            gain: float,
            timeConstant: float,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="firstOrder",
            inputRegionType=inputRegionType,
            inputRegionName=inputRegionName,
            inputField=inputField,
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField,
        )

        self.gain = gain
        self.timeConstant = timeConstant


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "gain": self.gain,
            "timeConstant": self.timeConstant
        }, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def gain(self):
        return self._gain

    @gain.setter
    def gain(self, gain):
        check_type("gain", gain, (int, float))
        self._gain = gain

    @property
    def timeConstant(self):
        return self._timeConstant

    @timeConstant.setter
    def timeConstant(self, timeConstant):
        check_type("timeConstant", timeConstant, (int, float))
        self._timeConstant = timeConstant


class Gain(LogicBlockSISO):
    def __init__(
            self,
            name: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            gain: float,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="gain",
            inputRegionType=inputRegionType,
            inputRegionName=inputRegionName,
            inputField=inputField,
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField,
        )

        self.gain = gain


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "gain": self.gain
        }, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def gain(self):
        return self._gain

    @gain.setter
    def gain(self, gain):
        check_type("gain", gain, (int, float))
        self._gain = gain


class Integrator(LogicBlockSISO):
    def __init__(
            self,
            name: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            gain: float=1,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="integrator",
            inputRegionType=inputRegionType,
            inputRegionName=inputRegionName,
            inputField=inputField,
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField,
        )

        self.gain = gain


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "gain": self.gain
        }, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def gain(self):
        return self._gain

    @gain.setter
    def gain(self, gain):
        check_type("gain", gain, (int, float))
        self._gain = gain


class Limiter(LogicBlockSISO):
    def __init__(
            self,
            name: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            minimum: float,
            maximum: float,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="limiter",
            inputRegionType=inputRegionType,
            inputRegionName=inputRegionName,
            inputField=inputField,
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField,
        )

        self.minimum = minimum
        self.maximum = maximum


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "min": self.minimum,
            "max": self.maximum,
        }, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def minimum(self):
        return self._minimum

    @minimum.setter
    def minimum(self, minimum):
        check_type("minimum", minimum, (int, float))
        self._minimum = minimum

    @property
    def maximum(self):
        return self._maximum

    @maximum.setter
    def maximum(self, maximum):
        check_type("maximum", maximum, (int, float))
        self._maximum = maximum


class MinMax(LogicBlockMISO):
    def __init__(
            self,
            name: str,
            inputRegionTypes: list[str] | List[str],
            inputRegionNames: list[str] | List[str],
            inputFields: list[str] | List[str],
            comparisonType: str,
            outputRegionType: str,
            outputField: str,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="minMax",
            inputRegionTypes=inputRegionTypes,
            inputFields=inputFields,
            outputRegionType=outputRegionType,
            outputField=outputField,
            inputRegionNames=inputRegionNames,
            outputRegionName=outputRegionName
        )

        self.comparisonType = comparisonType


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "comparisonType": self.comparisonType
        }, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def comparisonType(self):
        return self._comparisonType

    @comparisonType.setter
    def comparisonType(self, comparisonType):
        check_type("comparisonType", comparisonType, str)
        check_value("comparisonType", comparisonType, _COMPARISON_TYPES)
        self._comparisonType = comparisonType


class Multiplier(LogicBlockMISO):
    def __init__(
            self,
            name: str,
            inputRegionTypes: list[str] | List[str],
            inputRegionNames: list[str] | List[str],
            inputFields: list[str] | List[str],
            outputRegionType: str,
            outputField: str,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="multiplier",
            inputRegionTypes=inputRegionTypes,
            inputFields=inputFields,
            outputRegionType=outputRegionType,
            outputField=outputField,
            inputRegionNames=inputRegionNames,
            outputRegionName=outputRegionName
        )


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict(), name=self.name)
        return outputDict.__repr__(depth)


class PIDController(LogicBlockSISO):
    """
    PID controller with anti-windup

    """
    def __init__(
            self,
            name: str,
            inputRegionType: str,
            inputField: str,
            outputRegionType: str,
            outputField: str,
            targetRegionType: str,
            targetField: float | str,
            inputRegionName: str | None=None,
            outputRegionName: str | None=None,
            targetRegionName: str | None=None,
            gain: float=1,
            integrationTimeConstant: float=0,
            derivativeTimeConstant: float=0,
            limiterMax: float | None=None,
            limiterMin: float | None=None
        ):
        super().__init__(
            name=name,
            type="pidController",
            inputRegionType=inputRegionType,
            inputRegionName=inputRegionName,
            inputField=inputField,
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField
        )
        self.targetRegionType = targetRegionType
        self.targetRegionName = targetRegionName
        self.targetField = targetField

        self.gain = gain
        self.integrationTimeConstant = integrationTimeConstant
        self.derivativeTimeConstant = derivativeTimeConstant
        self.limiterMax = limiterMax
        self.limiterMin = limiterMin


    def __repr__(self, depth: int=0):
        pidDict = {
            "gain": self.gain,
            "integrationTimeConstant": self.integrationTimeConstant,
            "derivativeTimeConstant": self.derivativeTimeConstant,
            "targetRegionType": self.targetRegionType
        }
        if (self.targetRegionName is not None):
            pidDict["targetRegionName"] = self.targetRegionName
        pidDict["targetField"] = self.targetField

        if (self.limiterMax is not None):
            pidDict["limiterMax"] = self.limiterMax
        if (self.limiterMin is not None):
            pidDict["limiterMin"] = self.limiterMin

        outputDict = OpenFOAMDict(self.getAsDict() | pidDict, name=self.name)
        return outputDict.__repr__(depth)


    @property
    def gain(self):
        return self._gain

    @gain.setter
    def gain(self, gain):
        check_type("gain", gain, (int, float))
        self._gain = gain

    @property
    def integrationTimeConstant(self):
        return self._integrationTimeConstant

    @integrationTimeConstant.setter
    def integrationTimeConstant(self, integrationTimeConstant):
        check_type("integrationTimeConstant", integrationTimeConstant, (int, float), none_ok=True)
        self._integrationTimeConstant = integrationTimeConstant

    @property
    def derivativeTimeConstant(self):
        return self._derivativeTimeConstant

    @derivativeTimeConstant.setter
    def derivativeTimeConstant(self, derivativeTimeConstant):
        check_type("derivativeTimeConstant", derivativeTimeConstant, (int, float), none_ok=True)
        self._derivativeTimeConstant = derivativeTimeConstant


    @property
    def targetRegionType(self):
        return self._targetRegionType

    @targetRegionType.setter
    def targetRegionType(self, targetRegionType):
        check_type("targetRegionType", targetRegionType, str)
        check_value("targetRegionType", targetRegionType, _LOGIC_BLOCK_INTERFACE_TYPES)
        self._targetRegionType = targetRegionType

    @property
    def targetRegionName(self):
        return self._targetRegionName

    @targetRegionName.setter
    def targetRegionName(self, targetRegionName):
        check_type("targetRegionName", targetRegionName, str, none_ok=True)
        self._targetRegionName = targetRegionName

    @property
    def targetField(self):
        return self._targetField

    @targetField.setter
    def targetField(self, targetField):
        check_type("targetField", targetField, (str, float, int))
        self._targetField = targetField

    @property
    def limiterMax(self):
        return self._limiterMax

    @limiterMax.setter
    def limiterMax(self, limiterMax):
        check_type("limiterMax", limiterMax, (int, float), none_ok=True)
        self._limiterMax = limiterMax

    @property
    def limiterMin(self):
        return self._limiterMin

    @limiterMin.setter
    def limiterMin(self, limiterMin):
        check_type("limiterMin", limiterMin, (int, float), none_ok=True)
        self._limiterMin = limiterMin


class TimeProfile(LogicBlock):
    def __init__(
            self,
            name: str,
            timeProfile: TimeProfile,
            outputRegionType: str,
            outputField: str,
            outputRegionName: str | None=None
        ):
        super().__init__(
            name=name,
            type="timeProfile",
            outputRegionType=outputRegionType,
            outputRegionName=outputRegionName,
            outputField=outputField,
        )

        self.timeProfile = timeProfile


    def __repr__(self, depth: int=0):
        outputDict = OpenFOAMDict(self.getAsDict() | {
            "timeProfile": self.timeProfile
        }, name=self.name)
        return outputDict.__repr__(depth)


    # @property
    # def timeProfile(self):
    #     return self._timeProfile

    # @timeProfile.setter
    # def timeProfile(self, timeProfile):
    #     check_type("timeProfile", timeProfile, TimeProfile)
    #     self._timeProfile = timeProfile


class ControllerProperties(OpenFOAMFile):
    """
    Controller properties

    Parameters
    ----------
    region : str
        Name of the region (default `""`)
    """
    def __init__(
            self,
            region: str="",
            logicBlocks: list[LogicBlock]=[]
        ):
        super().__init__("controllerProperties", folder="constant", region=region)

        self.logicBlocks = logicBlocks


    def add_logic_block(self, logicBlock: LogicBlock) -> None:
        check_type("logicBlock", logicBlock, LogicBlock)
        self.logicBlocks.append(logicBlock)


    def export_blocks_to_openfoam(self):
        text = "logicBlocks\n{\n"
        for logicBlock in self.logicBlocks:
            text += f"{tab}{logicBlock.__repr__(depth=1)}\n"

        text += "}\n"

        return(text)


    @OpenFOAMFile._write_to_file
    def export_to_openfoam(self) -> str:
        """
        Export the object into controllerProperties file in OpenFOAM format. The file
        will be located in ``constant/<regionName>/controllerProperties``.
        """
        # dictLogicBlocks = OpenFOAMDict({
        #     "pid1": OpenFOAMDict({
        #         "type": "pidController",
        #         "gain": self.gain,
        #         "integrationTimeConstant": self.integrationTimeConstant,
        #         "derivativeTimeConstant": self.derivativeTimeConstant,
        #         "targetRegionType": "value",
        #         # "targetRegionName": zone0,
        #         "targetField": self.targetInput,
        #         "inputRegionType": "cellZone",
        #         "inputRegionName": "detector0",
        #         "inputField": "input",
        #         "outputRegionType": "cellZone",
        #         "outputRegionName": "output1",
        #         "outputField": "outputPID1",
        #         # "limiterMax": 100000
        #     }),
        #     "integrator1": ffn.common.OpenFOAMDict({
        #         "type": "integrator",
        #         "inputRegionType": "cellZone",
        #         "inputRegionName": "detector0",
        #         "inputField": "input",
        #         "outputRegionType": "uniform",
        #         "outputField": "outputIntegrator",
        #     }),
        #     "adder1": ffn.common.OpenFOAMDict({
        #         "type": "adder",
        #         "inputRegionTypes": "(cellZone cellZone)",
        #         "inputRegionNames": "(detector0 detector0)",
        #         "inputFields": "(input input)",
        #         "weights": "(1 0.5)",
        #         "outputRegionType": "uniform",
        #         "outputField": "outputAdder",
        #     }),
        #     "min1": ffn.common.OpenFOAMDict({
        #         "type": "minMax",
        #         "inputRegionTypes": "(cellZone uniform)",
        #         "inputRegionNames": "(detector0 none)",
        #         "inputFields": "(input outputIntegrator)",
        #         "comparisonType": "minimum",
        #         "outputRegionType": "uniform",
        #         "outputField": "outputMin",
        #     }),
        #     "max1": ffn.common.OpenFOAMDict({
        #         "type": "minMax",
        #         "inputRegionTypes": "(cellZone uniform)",
        #         "inputRegionNames": "(detector0 none)",
        #         "inputFields": "(input outputIntegrator)",
        #         "comparisonType": "maximum",
        #         "outputRegionType": "uniform",
        #         "outputField": "outputMax",
        #     }),
        #     "limiter1": ffn.common.OpenFOAMDict({
        #         "type": "limiter",
        #         "inputRegionType": "cellZone",
        #         "inputRegionName": "detector0",
        #         "inputField": "input",
        #         "outputRegionType": "uniform",
        #         "outputField": "outputLimiter",
        #         "min": 20,
        #         "max": 80
        #     }),
        #     "firstOrder1": ffn.common.OpenFOAMDict({
        #         "type": "firstOrder",
        #         "inputRegionType": "cellZone",
        #         "inputRegionName": "detector0",
        #         "inputField": "input",
        #         "outputRegionType": "uniform",
        #         "outputField": "outputFirstOrder",
        #         "gain": 1,
        #         "timeConstant": 100
        #     }),
            # "inputUser": ffn.common.OpenFOAMDict({
            #     "type": "timeProfile",
            #     "timeProfile": ffn.TimeProfile(
            #         "table",
            #         table=[
            #             (t, 10 * 2**(t/5)) for t in np.arange(0, 100, 0.001)
            #         ] + [
            #             (t, 3.1415 * 2**(t/2)) for t in np.arange(200, 300, 0.001)
            #         ]
            #     ),
            #     "outputRegionType": "uniform",
            #     "outputField": "userInput0",
            # }),
            # "doublingTime1": ffn.common.OpenFOAMDict({
            #     "type": "doublingTime",
            #     "inputRegionType": "uniform",
            #     "inputField": "userInput0",
            #     "outputRegionType": "uniform",
            #     "outputField": "doublingTimeOut"
            # }),
        # })
        text = ""
        text += self.export_blocks_to_openfoam()
        return(text)