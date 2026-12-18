from foamForNuclear.checkvalue import check_type, check_value
from foamForNuclear.common import OpenFOAMDict


_FIELD_OPERATION_TYPES = {"min", "max"}
_CRITERION_TYPES = {"valueAboveThreshold", "valueBelowThreshold"}


class PowerOffCriterionModel(OpenFOAMDict):
    """
    Criterion that turns off the power of a power model (entry
    ``powerOffCriterionModel`` of the power model of a zone). Once off, the
    power stays off; the state is kept across restarts. This feature was
    added to model pin bundle boiling experiments.
    """
    def __init__(
            self,
            type
        ):
        super().__init__(name='powerOffCriterionModel')
        self.type = type

    @property
    def type(self):
        return self._type_

    @type.setter
    def type(self, type) -> None:
        check_type("type", type, str)
        self._type_ = type
        self.__setitem__("type", type)


class TimerPowerOffCriterionModel(PowerOffCriterionModel):
    """
    Turns the power off at the time ``time`` [s] (type ``timeThreshold``).
    """
    def __init__(
            self,
            time: float
        ):
        super().__init__("timeThreshold")
        self.time = time

    @property
    def time(self):
        return self._time

    @time.setter
    def time(self, time) -> None:
        check_type("time", time, (float, int))
        self._time = time
        self.__setitem__("time", time)


class FieldValuePowerOffCriterionModel(PowerOffCriterionModel):
    """
    Turns the power off when the minimum or maximum of a field has been above
    or below a threshold for ``timeDelay`` without interruption (type
    ``fieldValueThreshold``).

    Parameters
    ----------
    fieldName : str
        Name of the volScalarField used for the criterion evaluation.
    fieldOperation : str
        Field operation performed to obtain value for comparison against
        a threshold. Currently, only `min` and `max` are available
    criterion : str
        Criterion to be applied: `valueAboveThreshold` or
        `valueBelowThreshold`.
    threshold : float
    timeDelay : float
        Time [s] during which the criterion must be met without interruption
        before the power is turned off (default `0`).
    """
    def __init__(
            self,
            fieldName: str,
            fieldOperation: str,
            criterion: str,
            threshold: float,
            timeDelay: float=0
        ):
        super().__init__("fieldValueThreshold")
        self.fieldName = fieldName
        self.fieldOperation = fieldOperation
        self.criterion = criterion
        self.threshold = threshold
        self.timeDelay = timeDelay

    @property
    def fieldName(self):
        return self._fieldName

    @fieldName.setter
    def fieldName(self, fieldName) -> None:
        check_type("fieldName", fieldName, str)
        self._fieldName = fieldName
        self.__setitem__("fieldName", fieldName)

    @property
    def fieldOperation(self):
        return self._fieldOperation

    @fieldOperation.setter
    def fieldOperation(self, fieldOperation) -> None:
        check_type("fieldOperation", fieldOperation, str)
        check_value("fieldOperation", fieldOperation, _FIELD_OPERATION_TYPES)
        self._fieldOperation = fieldOperation
        self.__setitem__("fieldOperation", fieldOperation)

    @property
    def criterion(self):
        return self._criterion

    @criterion.setter
    def criterion(self, criterion) -> None:
        check_type("criterion", criterion, str)
        check_value("criterion", criterion, _CRITERION_TYPES)
        self._criterion = criterion
        self.__setitem__("criterion", criterion)

    @property
    def threshold(self):
        return self._threshold

    @threshold.setter
    def threshold(self, threshold) -> None:
        check_type("threshold", threshold, (float, int))
        self._threshold = threshold
        self.__setitem__("threshold", threshold)

    @property
    def timeDelay(self):
        return self._timeDelay

    @timeDelay.setter
    def timeDelay(self, timeDelay) -> None:
        check_type("timeDelay", timeDelay, (float, int))
        self._timeDelay = timeDelay
        self.__setitem__("timeDelay", timeDelay)
