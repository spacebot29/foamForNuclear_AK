from foamForNuclear.boundaryConditions.boundaryCondition import Patch
from foamForNuclear.checkvalue import check_type
from foamForNuclear.common import OpenFOAMDict


class CoolantChannelRIA(Patch):
    """
    Coolant channel boundary condition for Reactivity Initiated Accident (RIA)
    transients (``coolantChannelRIA`` fvPatchScalarField).

    Applies a Bessiron (2007) boiling-crisis criterion: crisis is triggered when
    the vaporized water layer thickness exceeds *thicknessBessironRIA*, not when
    wall heat flux exceeds CHF. Coolant bulk temperature is prescribed via a
    time × axial-location table (``axialProfileDict``).

    Options
    -------
    value : float
        Initial temperature on the patch [K].

    coolantPressure : float
        Coolant pressure [Pa] (uniform, constant in time).

    massFlowRate : float
        Mass flow rate [kg/s] (uniform, constant in time).

    timePoints : list[float]
        Time points for the axial coolant-temperature table [s user-time].

    axialLocations : list[float]
        Axial positions of the table rows, normalised 0–1 or in metres
        depending on how the profile is specified.

    T0Data : list[list[float]]
        Coolant bulk temperature table [K]. Outer index = time, inner index =
        axial location. Shape must be (len(timePoints), len(axialLocations)).

    hydraulicDiameter : float
        Hydraulic diameter of the coolant channel [m].

    flowArea : float
        Cross-sectional flow area of the coolant channel [m²].

    kappa : str
        Name of the solid thermal-conductivity field (default ``"k"``).

    relax : float
        Under-relaxation factor for the HTC update in the pre-pulse and
        conduction branches (default 1); while vaporizing the wall is
        fixed at TCHF and post-crisis the heat flux is linearised.

    pulseStartTime : float
        User time at which the RIA pulse begins [s]. The transient conduction
        clock only starts from this moment; single-phase natural convection is
        used before it (default 0.0).

    singlePhase : str
        Single-phase HTC correlation (default ``"ChurchillChu"``).

    filmBoiling : str
        Film-boiling HTC correlation (default ``"Sakurai"``).

    filmBoilingRIACorrection : float
        Film-boiling HTC multiplier at the moment of boiling crisis (default 5.0).
        Linearly decays to 1 over *filmBoilingRIACorrectionDuration* seconds.

    filmBoilingRIACorrectionDuration : float
        Duration over which *filmBoilingRIACorrection* decays to 1 [s]
        (default 15.0).

    leidenfrostdTBessiron : float
        Temperature increment above T_sat defining the Leidenfrost point [K]
        (default 450.0).

    onbdTBessiron : float
        Temperature increment above T_sat defining the ONB / CHF point [K]
        (default 20.0).

    thicknessBessironRIA : float
        Vaporized layer thickness that triggers boiling crisis [m]
        (default 3e-5).

    resetDeltaTBessiron : float
        Wall–coolant temperature margin for post-crisis reset [K] (default 1.0).
    """

    def __init__(
            self,
            value: float,
            coolantPressure: float,
            massFlowRate: float,
            timePoints: list,
            axialLocations: list,
            T0Data: list,
            hydraulicDiameter: float,
            flowArea: float,
            kappa: str = "k",
            relax: float = 1.0,
            pulseStartTime: float = 0.0,
            singlePhase: str = "ChurchillChu",
            filmBoiling: str = "Sakurai",
            filmBoilingRIACorrection: float = 5.0,
            filmBoilingRIACorrectionDuration: float = 15.0,
            leidenfrostdTBessiron: float = 450.0,
            onbdTBessiron: float = 20.0,
            thicknessBessironRIA: float = 3e-5,
            resetDeltaTBessiron: float = 1.0,
        ):
        super().__init__(type="coolantChannelRIA", value=value)

        check_type("coolantPressure", coolantPressure, (int, float))
        check_type("massFlowRate", massFlowRate, (int, float))
        check_type("timePoints", timePoints, list)
        check_type("axialLocations", axialLocations, list)
        check_type("T0Data", T0Data, list)
        check_type("hydraulicDiameter", hydraulicDiameter, (int, float))
        check_type("flowArea", flowArea, (int, float))
        check_type("kappa", kappa, str)
        check_type("relax", relax, (int, float))
        check_type("pulseStartTime", pulseStartTime, (int, float))
        check_type("singlePhase", singlePhase, str)
        check_type("filmBoiling", filmBoiling, str)

        self.__setitem__("kappa", kappa)
        self.__setitem__("hydraulicDiameter", hydraulicDiameter)
        self.__setitem__("flowArea", flowArea)
        self.__setitem__("relax", relax)
        self.__setitem__("pulseStartTime", pulseStartTime)
        self.__setitem__("coolantPressure", f"uniform {coolantPressure}")
        self.__setitem__("massFlowRate", f"uniform {massFlowRate}")
        self.__setitem__("filmBoilingRIACorrection", filmBoilingRIACorrection)
        self.__setitem__("filmBoilingRIACorrectionDuration", filmBoilingRIACorrectionDuration)
        self.__setitem__("leidenfrostdTBessiron", leidenfrostdTBessiron)
        self.__setitem__("onbdTBessiron", onbdTBessiron)
        self.__setitem__("thicknessBessironRIA", thicknessBessironRIA)
        self.__setitem__("resetDeltaTBessiron", resetDeltaTBessiron)

        corr = OpenFOAMDict(
            items={"singlePhase": singlePhase, "filmBoiling": filmBoiling},
            name="correlations",
        )
        self.__setitem__("correlations", corr)

        t0_rows = " ".join(
            f"( {' '.join(str(v) for v in row)} )" for row in T0Data
        )
        axial = OpenFOAMDict(name="axialProfileDict")
        axial["timePoints"] = timePoints
        axial["axialLocations"] = axialLocations
        axial["T0Data"] = f"( {t0_rows} )"
        self.__setitem__("axialProfileDict", axial)
