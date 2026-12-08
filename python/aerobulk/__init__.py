"""AeroBulk from Python: turbulent air-sea fluxes from aerodynamic bulk formulae.

A thin binding to AeroBulk's Fortran library (https://github.com/brodeau/aerobulk):

turb(algo, zt, zu, T_s, t_zt, q_s, q_zt, U_zu, ...)
    transfer coefficients (Cd, Ch, Ce, ...) from one of the bulk algorithms (TURB_* in Fortran)
model(algo, zt, zu, sst, t_zt, hum_zt, U_zu, V_zu, slp, ...)
    turbulent fluxes (QL, QH, Tau_x, Tau_y, Evap) (AEROBULK_MODEL in Fortran)

Fields are numpy arrays (or scalars) of any shape, broadcast against each other; the results have
that shape. Results are returned as a dict of arrays.

The cool-skin and warm-layer schemes (COARE and ECMWF) keep a state from one time step to the
next: run them as a series, with time steps 1, 2, ..., nt (arguments kt/jt and nt) of fields of
the same shape. Time step 1 always starts a new series. The state is global to the process: one
series at a time.

Note: AeroBulk stops the process when it finds inconsistent input, so the arguments are checked
here first; model() also stops it when the fields are not in physical ranges (e.g. SST in deg C
instead of K). TODO: these checks can go once AeroBulk reports errors instead of STOP (see
"Future work" in python/README.md).
"""

from importlib.metadata import version as _version

import numpy as np

from . import _aerobulk

__all__ = ["ALGORITHMS", "turb", "model", "__version__"]

#: AeroBulk's version (project(aerobulk VERSION ...) in CMakeLists.txt)
__version__ = _version("aerobulk")

#: The bulk algorithms, with their numbers in include/aerobulk.hpp
ALGORITHMS = {"coare3p0": 1, "coare3p6": 2, "ncar": 3, "ecmwf": 4, "andreas": 5}
_SKIN_ALGORITHMS = ("coare3p0", "coare3p6", "ecmwf")

_series = None  # the running series: (kind, algo, shape, nt, last time step)


def _algorithm(algo):
    try:
        return ALGORITHMS[algo.lower()]
    except (KeyError, AttributeError):
        raise ValueError(f"unknown algorithm {algo!r}, use one of: {', '.join(ALGORITHMS)}") from None


def _fields(**kwargs):
    """Broadcast the fields (None: left out) to one shape; contiguous 1D float64 copies."""
    names = [k for k, v in kwargs.items() if v is not None]
    try:
        arrays = np.broadcast_arrays(*[np.asarray(kwargs[k], dtype=np.float64) for k in names])
    except ValueError:
        raise ValueError(f"fields {', '.join(names)} cannot be broadcast to one shape") from None
    shape = arrays[0].shape
    if arrays[0].size == 0:
        raise ValueError("fields are empty")
    out = {k: np.ascontiguousarray(a).ravel().copy() for k, a in zip(names, arrays)}
    return shape, out


def _time_step(kind, algo, shape, kt, nt):
    """Check a time step of a series; update the series."""
    global _series
    if not 1 <= kt <= nt:
        raise ValueError(f"time step {kt} not in 1..{nt}")
    if kt > 1:
        expected = (kind, algo, shape, nt, kt - 1)
        if _series != expected:
            raise ValueError(
                f"time step {kt} of {nt} must follow time step {kt - 1} of the same series "
                f"({kind}, {algo}, fields of shape {shape}); start a series with time step 1"
            )
    _series = None if kt == nt else (kind, algo, shape, nt, kt)


def _check_positive(**kwargs):
    for k, v in kwargs.items():
        if not v > 0:
            raise ValueError(f"{k} must be > 0, not {v}")


def _check_isecday(isecday_utc):
    if not 0 <= isecday_utc < 86400:
        raise ValueError(f"isecday_utc must be in [0, 86400), not {isecday_utc}")


def turb(algo, zt, zu, T_s, t_zt, q_s, q_zt, U_zu, *, cool_skin=False, warm_layer=False,
         Qsw=None, rad_lw=None, slp=None, isecday_utc=None, lon=None,
         kt=1, nt=1, niter=5, dt=3600.0):
    """Transfer coefficients from a bulk algorithm (TURB_COARE3P0, TURB_COARE3P6, TURB_NCAR, ...).

    Parameters
    ----------
    algo : 'coare3p0', 'coare3p6', 'ncar', 'ecmwf' or 'andreas'
    zt, zu : heights of t_zt/q_zt and of U_zu [m]
    T_s : sea surface temperature [K]
    t_zt : potential air temperature at zt [K]
    q_s : specific humidity at the sea surface [kg/kg]
    q_zt : specific air humidity at zt [kg/kg]
    U_zu : wind speed at zu [m/s]
    cool_skin, warm_layer : use the cool-skin / warm-layer schemes (COARE and ECMWF only); they
        need Qsw (net shortwave radiation [W/m2]), rad_lw (downwelling longwave radiation [W/m2])
        and slp (sea level pressure [Pa]), and the COARE warm layer also isecday_utc (time of day
        [s since 00:00 UTC]) and lon (longitude [deg E])
    kt, nt : time step and number of time steps of the series (warm layer)
    niter : number of iterations of the algorithm
    dt : time step of the warm-layer scheme [s]

    Returns
    -------
    dict of arrays: Cd, Ch, Ce (transfer coefficients for momentum, sensible heat and evaporation),
    t_zu, q_zu (air temperature and humidity at zu), Ubzu (bulk wind speed at zu), CdN, ChN, CeN
    (neutral transfer coefficients), z0 (roughness length [m]), u_star (friction velocity [m/s]),
    L (Obukhov length [m]), UN10 (neutral wind speed at 10 m [m/s]), and T_s, q_s (with cool skin
    or warm layer: skin temperature and humidity), dT_cs (cool skin: temperature change [K]),
    dT_wl, Hz_wl (warm layer: temperature change [K] and depth [m]).
    """
    ialgo = _algorithm(algo)
    algo = algo.lower()
    kt, nt, niter = int(kt), int(nt), int(niter)
    _check_positive(zt=zt, zu=zu, niter=niter, dt=dt)
    skin = bool(cool_skin) or bool(warm_layer)
    if skin:
        if algo not in _SKIN_ALGORITHMS:
            raise ValueError(f"the cool-skin and warm-layer schemes are not available with {algo}")
        if Qsw is None or rad_lw is None or slp is None:
            raise ValueError("cool_skin and warm_layer need Qsw, rad_lw and slp")
    coare_wl = bool(warm_layer) and algo.startswith("coare")
    if coare_wl:
        if isecday_utc is None or lon is None:
            raise ValueError("the warm layer of COARE needs isecday_utc and lon")
        _check_isecday(isecday_utc)

    shape, f = _fields(T_s=T_s, t_zt=t_zt, q_s=q_s, q_zt=q_zt, U_zu=U_zu,
                       Qsw=Qsw if skin else None, rad_lw=rad_lw if skin else None,
                       slp=slp if skin else None, lon=lon if coare_wl else None)
    n = f["T_s"].size
    for k in ("Qsw", "rad_lw", "slp", "lon"):
        f.setdefault(k, np.zeros(n))
    _time_step("turb", algo, shape, kt, nt)

    names = ("Cd", "Ch", "Ce", "t_zu", "q_zu", "Ubzu", "dT_cs", "dT_wl", "Hz_wl",
             "CdN", "ChN", "CeN", "z0", "u_star", "L", "UN10")
    out = {k: np.full(n, np.nan) for k in names}
    _aerobulk.turb(ialgo, kt, nt, niter, float(dt), float(zt), float(zu),
                   f["T_s"], f["t_zt"], f["q_s"], f["q_zt"], f["U_zu"],
                   bool(cool_skin), bool(warm_layer), f["Qsw"], f["rad_lw"], f["slp"],
                   int(isecday_utc) if coare_wl else 0, f["lon"],
                   *[out[k] for k in names])
    if not cool_skin:
        del out["dT_cs"]
    if not warm_layer:
        del out["dT_wl"], out["Hz_wl"]
    if skin:
        out["T_s"], out["q_s"] = f["T_s"], f["q_s"]
    return {k: v.reshape(shape) for k, v in out.items()}


def model(algo, zt, zu, sst, t_zt, hum_zt, U_zu, V_zu, slp, *, skin=False,
          rad_sw=None, rad_lw=None, isecday_utc=None, lon=None,
          jt=1, nt=1, niter=5, dt=3600.0):
    """Turbulent air-sea fluxes (AEROBULK_MODEL).

    Parameters
    ----------
    algo : 'coare3p0', 'coare3p6', 'ncar', 'ecmwf' or 'andreas'
    zt, zu : heights of t_zt/hum_zt and of U_zu/V_zu [m]
    sst : sea surface temperature [K]
    t_zt : absolute air temperature at zt [K]
    hum_zt : air humidity at zt: specific humidity [kg/kg], dew-point temperature [K] or relative
        humidity [%] (AeroBulk tells them apart by their range)
    U_zu, V_zu : wind components at zu [m/s]
    slp : sea level pressure [Pa]
    skin : use the cool-skin and warm-layer schemes (COARE and ECMWF only); needs rad_sw and
        rad_lw (downwelling shortwave and longwave radiation [W/m2]). COARE uses its warm layer
        only when isecday_utc (time of day [s since 00:00 UTC]) and lon (longitude [deg E]) are
        given, else its cool skin only.
    jt, nt : time step and number of time steps of the series (skin schemes)
    niter : number of iterations of the algorithm
    dt : time step of the warm-layer scheme [s]

    Returns
    -------
    dict of arrays: QL, QH (latent and sensible heat flux [W/m2]), Tau_x, Tau_y (wind stress
    [N/m2]), Evap (evaporation [kg/m2/s], < 0 when the ocean loses water), and with skin: T_s
    (skin temperature [K]).
    """
    ialgo = _algorithm(algo)
    algo = algo.lower()
    jt, nt, niter = int(jt), int(nt), int(niter)
    _check_positive(zt=zt, zu=zu, niter=niter, dt=dt)
    if (rad_sw is None) != (rad_lw is None):
        raise ValueError("give both rad_sw and rad_lw, or neither")
    rad = rad_sw is not None
    if skin:
        if algo not in _SKIN_ALGORITHMS:
            raise ValueError(f"the cool-skin and warm-layer schemes are not available with {algo}")
        if not rad:
            raise ValueError("skin needs rad_sw and rad_lw")
    if (isecday_utc is None) != (lon is None):
        raise ValueError("give both isecday_utc and lon, or neither")
    time = isecday_utc is not None
    if time:
        if not skin:
            raise ValueError("isecday_utc and lon are only used with skin")
        _check_isecday(isecday_utc)

    shape, f = _fields(sst=sst, t_zt=t_zt, hum_zt=hum_zt, U_zu=U_zu, V_zu=V_zu, slp=slp,
                       rad_sw=rad_sw, rad_lw=rad_lw, lon=lon)
    n = f["sst"].size
    for k in ("rad_sw", "rad_lw", "lon"):
        f.setdefault(k, np.zeros(n))
    _time_step("model", algo, shape, jt, nt)

    names = ("QL", "QH", "Tau_x", "Tau_y", "Evap", "T_s")
    out = {k: np.full(n, np.nan) for k in names}
    _aerobulk.model(ialgo, jt, nt, niter, float(dt), float(zt), float(zu),
                    f["sst"], f["t_zt"], f["hum_zt"], f["U_zu"], f["V_zu"], f["slp"],
                    bool(skin), rad, f["rad_sw"], f["rad_lw"],
                    time, int(isecday_utc) if time else 0, f["lon"],
                    *[out[k] for k in names])
    if not skin:
        del out["T_s"]
    return {k: v.reshape(shape) for k, v in out.items()}
