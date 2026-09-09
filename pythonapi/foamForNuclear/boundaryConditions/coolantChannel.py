from foamForNuclear.boundaryConditions.boundaryCondition import Patch
from foamForNuclear.checkvalue import check_type, check_value
from foamForNuclear.common import OpenFOAMDict, Table


# Valid correlation names per category, matching the compiled C++ model
# (src/offbeatLib/fvPatchFields/coolantChannel/{coolantChannelfvPatchScalarFieldESI.C,
# htcCorrelations/*Model.C}). First entry in each set is the C++ default.
_SINGLE_PHASE_TYPES = {
    "Gnielinski", "analyticalLaminar", "DittusBoelter",
    "TRACETubeNC", "TRACERodBundleNC", "ChurchillChu",
}
_ONB_TYPES = {"Basu", "BerglesRohsenow"}
_SUBCOOLED_BOILING_TYPES = {"Rohsenow", "Chen", "JensLottes", "Thom"}
_SATURATED_BOILING_TYPES = {"Rohsenow", "Chen", "SchrockGrossman"}
_FILM_BOILING_TYPES = {
    "Frederking", "GroeneveldAnnular", "GroeneveldTubular",
    "BishopSandbergTong", "Sakurai",
}
_CHF_TYPES = {"EPRI", "GroeneveldTable", "Zuber", "ModifiedZuber", "GE", "None"}
_LEIDENFROST_TYPES = {
    "GroeneveldStewartCorrected", "GroeneveldStewart", "Ohnishi",
    "Gotovskij", "Zuber",
}
_TRANSITION_BOILING_TYPES = {"McDonoughMilichKing", "None"}


class CoolantChannel(Patch):
    """
    Full multi-phase coolant channel boundary condition
    (``coolantChannel`` fvPatchScalarField).

    Two operating modes, selected by *enthalpyModel*:

    - ``enthalpyModel=True`` (default): bulk coolant temperature is computed
      by integrating the homogeneous equilibrium model (HEM) along the pin.

    - ``enthalpyModel=False``: coolant bulk temperature is prescribed from a
      time × axial-location table (*timePoints*, *axialLocations*, *T0Data*).

    Regardless of *enthalpyModel*, an inlet temperature (*inletTemperature*
    / *inletTemperatureList*) is required whenever *chf* resolves to
    ``"EPRI"`` — including by default, since ``"EPRI"`` is the C++ default
    *chf* correlation. So in practice inlet temperature is only optional when
    *enthalpyModel=False* **and** a non-EPRI *chf* correlation is selected.

    Correlations default to the C++ defaults (see below); only the ones passed
    explicitly are written to the dict — unset keys fall back to C++ defaults.
    Correlation names are validated against the compiled model's actual
    options (raises ``ValueError`` immediately on a typo, instead of failing
    later inside the OpenFOAM run).

    Options
    -------
    value : float
        Initial temperature on the patch [K].

    coolantPressure : float
        Coolant pressure [Pa] (uniform, constant in time).
        Use this for a time-independent boundary condition. Exactly one of
        *coolantPressure* / *coolantPressureList* must be given.

    coolantPressureList : list[tuple] | Table
        Time-dependent coolant pressure table (list of (time, pressure) pairs,
        or a `Table`). Exactly one of *coolantPressure* / *coolantPressureList*
        must be given.

    massFlowRate : float
        Mass flow rate [kg/s] (uniform, constant in time). Exactly one of
        *massFlowRate* / *massFlowRateList* must be given.

    massFlowRateList : list[tuple] | Table
        Time-dependent mass flow rate table (list of (time, massFlowRate)
        pairs, or a `Table`). Exactly one of *massFlowRate* /
        *massFlowRateList* must be given.

    flowArea : float
        Cross-sectional flow area of the coolant channel [m²].

    hydraulicDiameter : float
        Hydraulic diameter of the coolant channel [m].

    inletTemperature : float
        Coolant inlet temperature [K] (uniform, constant in time). Required
        whenever *enthalpyModel=True* or *chf* resolves to ``"EPRI"`` (see
        class docstring). Exactly one of *inletTemperature* /
        *inletTemperatureList* must be given in that case.

    inletTemperatureList : list[tuple] | Table
        Time-dependent coolant inlet temperature table (list of (time,
        temperature) pairs, or a `Table`). Exactly one of *inletTemperature*
        / *inletTemperatureList* must be given when required (see above).

    enthalpyModel : bool
        Use HEM enthalpy model for bulk T evolution (default True).

    timePoints : list[float]
        Time points for the prescribed T0 table [s user-time].
        Required when *enthalpyModel=False*.

    axialLocations : list[float]
        Axial positions for the prescribed T0 table.
        Required when *enthalpyModel=False*.

    T0Data : list[list[float]]
        Coolant temperature table [K]. Shape (len(timePoints), len(axialLocations)).
        Required when *enthalpyModel=False*.

    axialInterpolationMethod : str
        Interpolation method along the axial-location axis of the T0 table.
        (default ``"linear"``; only used when *enthalpyModel=False*)

    timeInterpolationMethod : str
        Interpolation method along the time axis of the T0 table.
        (default ``"linear"``; only used when *enthalpyModel=False*)

    flowDirection : float
        Sign convention for axial flow direction (default 1.0).

    maxPicardIter : int
        Maximum Picard iterations for HEM convergence (default 10).

    picardTol : float
        Convergence tolerance for Picard iterations (default 1.0).

    kappa : str
        Name of the solid thermal-conductivity field (default ``"k"``).

    relax : float
        Under-relaxation factor for HTC update (default 1.0).

    Correlation keys (all optional — if None, C++ default is used). Valid
    options, first entry is the C++ default:
        singlePhase        : Gnielinski, analyticalLaminar, DittusBoelter,
                              TRACETubeNC, TRACERodBundleNC, ChurchillChu
        onb                : Basu, BerglesRohsenow
        subcooledBoiling   : Rohsenow, Chen, JensLottes, Thom
        saturatedBoiling   : Rohsenow, Chen, SchrockGrossman
        filmBoiling        : Frederking, GroeneveldAnnular, GroeneveldTubular,
                              BishopSandbergTong, Sakurai
        chf                : EPRI, GroeneveldTable, Zuber, ModifiedZuber, GE, None
                              (GroeneveldTable requires a constant/chfTableDict;
                              None disables CHF entirely — q''_CHF is always
                              ROOTVGREAT, so the BC never leaves the pre-CHF regime)
        leidenfrost        : GroeneveldStewartCorrected, GroeneveldStewart,
                              Ohnishi, Gotovskij, Zuber
        transitionBoiling  : McDonoughMilichKing, None
    """

    def __init__(
            self,
            value: float,
            flowArea: float,
            hydraulicDiameter: float,
            coolantPressure: float = None,
            coolantPressureList: list | Table = None,
            massFlowRate: float = None,
            massFlowRateList: list | Table = None,
            inletTemperature: float = None,
            inletTemperatureList: list | Table = None,
            enthalpyModel: bool = True,
            timePoints: list = None,
            axialLocations: list = None,
            T0Data: list = None,
            axialInterpolationMethod: str = None,
            timeInterpolationMethod: str = None,
            flowDirection: float = 1.0,
            maxPicardIter: int = 10,
            picardTol: float = 1.0,
            kappa: str = "k",
            relax: float = 1.0,
            singlePhase: str = None,
            onb: str = None,
            subcooledBoiling: str = None,
            saturatedBoiling: str = None,
            filmBoiling: str = None,
            chf: str = None,
            leidenfrost: str = None,
            transitionBoiling: str = None,
        ):
        super().__init__(type="coolantChannel", value=value)

        check_type("coolantPressure", coolantPressure, (int, float), none_ok=True)
        check_type("coolantPressureList", coolantPressureList, (list, Table), none_ok=True)
        check_type("massFlowRate", massFlowRate, (int, float), none_ok=True)
        check_type("massFlowRateList", massFlowRateList, (list, Table), none_ok=True)
        check_type("inletTemperature", inletTemperature, (int, float), none_ok=True)
        check_type("inletTemperatureList", inletTemperatureList, (list, Table), none_ok=True)
        check_type("flowArea", flowArea, (int, float))
        check_type("hydraulicDiameter", hydraulicDiameter, (int, float))
        check_type("enthalpyModel", enthalpyModel, bool)
        check_type("kappa", kappa, str)
        check_type("relax", relax, (int, float))

        if singlePhase is not None:
            check_value("singlePhase", singlePhase, _SINGLE_PHASE_TYPES)
        if onb is not None:
            check_value("onb", onb, _ONB_TYPES)
        if subcooledBoiling is not None:
            check_value("subcooledBoiling", subcooledBoiling, _SUBCOOLED_BOILING_TYPES)
        if saturatedBoiling is not None:
            check_value("saturatedBoiling", saturatedBoiling, _SATURATED_BOILING_TYPES)
        if filmBoiling is not None:
            check_value("filmBoiling", filmBoiling, _FILM_BOILING_TYPES)
        if chf is not None:
            check_value("chf", chf, _CHF_TYPES)
        if leidenfrost is not None:
            check_value("leidenfrost", leidenfrost, _LEIDENFROST_TYPES)
        if transitionBoiling is not None:
            check_value("transitionBoiling", transitionBoiling, _TRANSITION_BOILING_TYPES)

        if (coolantPressure is None) == (coolantPressureList is None):
            raise ValueError(
                "Provide exactly one of 'coolantPressure' or 'coolantPressureList'"
            )
        if (massFlowRate is None) == (massFlowRateList is None):
            raise ValueError(
                "Provide exactly one of 'massFlowRate' or 'massFlowRateList'"
            )

        # Matches coolantChannelModel.C: inlet temperature is required when
        # enthalpyModel=true OR chf resolves to "EPRI" (its own default).
        effective_chf = chf if chf is not None else "EPRI"
        inlet_temperature_required = enthalpyModel or (effective_chf == "EPRI")

        if inlet_temperature_required:
            if (inletTemperature is None) and (inletTemperatureList is None):
                raise ValueError(
                    "Provide 'inletTemperature' or 'inletTemperatureList' "
                    "(required when enthalpyModel=True or chf=='EPRI')"
                )
            if (inletTemperature is not None) and (inletTemperatureList is not None):
                raise ValueError(
                    "Provide only one of 'inletTemperature' or 'inletTemperatureList'"
                )
        if not enthalpyModel and (timePoints is None or axialLocations is None or T0Data is None):
            raise ValueError(
                "timePoints, axialLocations and T0Data are required when enthalpyModel=False"
            )

        self.__setitem__("kappa", kappa)
        self.__setitem__("flowArea", flowArea)
        self.__setitem__("hydraulicDiameter", hydraulicDiameter)
        self.__setitem__("flowDirection", flowDirection)
        self.__setitem__("enthalpyModel", enthalpyModel)

        if coolantPressureList is not None:
            self.__setitem__("coolantPressureList", OpenFOAMDict({
                "coolantPressureList": Table(coolantPressureList),
                "outOfBounds": "clamp"
            }))
        else:
            self.__setitem__("coolantPressure", f"uniform {coolantPressure}")

        if massFlowRateList is not None:
            self.__setitem__("massFlowRateList", OpenFOAMDict({
                "massFlowRateList": Table(massFlowRateList),
                "outOfBounds": "clamp"
            }))
        else:
            self.__setitem__("massFlowRate", f"uniform {massFlowRate}")

        self.__setitem__("relax", relax)

        if inletTemperatureList is not None:
            self.__setitem__("inletTemperatureList", OpenFOAMDict({
                "inletTemperatureList": Table(inletTemperatureList),
                "outOfBounds": "clamp"
            }))
        elif inletTemperature is not None:
            self.__setitem__("inletTemperature", inletTemperature)

        if maxPicardIter != 10:
            self.__setitem__("maxPicardIter", maxPicardIter)
        if picardTol != 1.0:
            self.__setitem__("picardTol", picardTol)

        # Correlations subdictionary — only write explicitly set values
        corr_items = {}
        if singlePhase is not None:
            corr_items["singlePhase"] = singlePhase
        if onb is not None:
            corr_items["onb"] = onb
        if subcooledBoiling is not None:
            corr_items["subcooledBoiling"] = subcooledBoiling
        if saturatedBoiling is not None:
            corr_items["saturatedBoiling"] = saturatedBoiling
        if filmBoiling is not None:
            corr_items["filmBoiling"] = filmBoiling
        if chf is not None:
            corr_items["chf"] = chf
        if leidenfrost is not None:
            corr_items["leidenfrost"] = leidenfrost
        if transitionBoiling is not None:
            corr_items["transitionBoiling"] = transitionBoiling

        # correlations subDict is always required by C++
        self.__setitem__("correlations", OpenFOAMDict(items=corr_items, name="correlations"))

        if not enthalpyModel:
            t0_rows = " ".join(
                f"( {' '.join(str(v) for v in row)} )" for row in T0Data
            )
            axial = OpenFOAMDict(name="axialProfileDict")
            axial["timePoints"] = timePoints
            axial["axialLocations"] = axialLocations
            axial["T0Data"] = f"( {t0_rows} )"
            if axialInterpolationMethod is not None:
                axial["axialInterpolationMethod"] = axialInterpolationMethod
            if timeInterpolationMethod is not None:
                axial["timeInterpolationMethod"] = timeInterpolationMethod
            self.__setitem__("axialProfileDict", axial)
