"""Tests of the Python binding of AeroBulk: pytest (after pip install .)"""

import numpy as np
import pytest

import aerobulk

# A few states of the near-surface atmosphere over the ocean (absolute temperatures in K)
SST = np.array([285.0, 300.0, 275.0, 295.0, 302.0])
T_AIR = np.array([283.0, 298.0, 270.0, 297.0, 300.0])
Q_AIR = np.array([0.007, 0.016, 0.002, 0.015, 0.018])
U = np.array([5.0, 10.0, 20.0, 2.0, 0.5])
V = np.array([1.0, -3.0, 0.0, 1.0, 0.2])
SLP = np.array([101000.0, 101500.0, 99000.0, 102000.0, 100800.0])
RAD_SW = np.array([0.0, 800.0, 50.0, 400.0, 900.0])
RAD_LW = np.array([330.0, 400.0, 250.0, 380.0, 420.0])
LON = np.array([0.0, 90.0, -45.0, 180.0, -120.0])
Q_S = 0.98 * np.array([0.01015, 0.02175, 0.00527, 0.01661, 0.02402])  # ~ 0.98 q_sat(SST, SLP)


def turb(algo, **kwargs):
    # t_zt: potential temperature; close enough to T_AIR at 2 m for these tests
    return aerobulk.turb(algo, 2.0, 10.0, SST, T_AIR, Q_S, Q_AIR, np.hypot(U, V), **kwargs)


def model(algo, **kwargs):
    return aerobulk.model(algo, 2.0, 10.0, SST, T_AIR, Q_AIR, U, V, SLP, **kwargs)


@pytest.mark.parametrize("algo", aerobulk.ALGORITHMS)
def test_turb(algo):
    r = turb(algo)
    for k in ("Cd", "Ch", "Ce", "t_zu", "q_zu", "Ubzu", "CdN", "ChN", "CeN", "z0", "u_star", "L", "UN10"):
        assert r[k].shape == SST.shape
        assert np.all(np.isfinite(r[k])), k
    # moderate to strong wind (the first three points): the usual range of the coefficients
    # (in weak wind they go far beyond: stable 2 m/s ~0.2e-3, convective 0.5 m/s up to ~8e-3)
    for k in ("Cd", "Ch", "Ce"):
        assert np.all((r[k][:3] > 0.8e-3) & (r[k][:3] < 2.6e-3)), k
    assert np.all(r["u_star"] > 0)
    assert "T_s" not in r and "dT_cs" not in r and "dT_wl" not in r


@pytest.mark.parametrize("algo", aerobulk.ALGORITHMS)
def test_model(algo):
    r = model(algo)
    assert set(r) == {"QL", "QH", "Tau_x", "Tau_y", "Evap"}
    for v in r.values():
        assert v.shape == SST.shape and np.all(np.isfinite(v))
    # the ocean loses water and latent heat where q_s > q_air
    assert np.all(r["Evap"] < 0) and np.all(r["QL"] < 0)
    # wind stress along the wind
    assert np.all(r["Tau_x"] * U >= 0) and np.all(r["Tau_y"] * V >= 0)
    # sensible heat flux: from the warmer to the colder
    assert np.all(np.sign(r["QH"]) == np.sign(T_AIR - SST))


def test_shapes_and_broadcasting():
    r = aerobulk.turb("coare3p6", 2.0, 10.0, SST.reshape(5, 1), T_AIR.reshape(5, 1), Q_S.reshape(5, 1),
                      0.01, np.array([[2.0, 5.0, 10.0]]))
    assert r["Cd"].shape == (5, 3)
    # Cd grows with the wind speed above ~5 m/s
    assert np.all(r["Cd"][:, 2] > r["Cd"][:, 1])
    s = aerobulk.turb("ncar", 10.0, 10.0, 290.0, 288.0, 0.012, 0.008, 8.0)
    assert s["Cd"].shape == ()
    # the same point as part of an array gives the same result
    a = aerobulk.turb("ncar", 10.0, 10.0, [290.0, 280.0], [288.0, 281.0], [0.012, 0.006], [0.008, 0.005], 8.0)
    assert a["Cd"][0] == s["Cd"]


def test_inputs_not_modified():
    sst = SST.copy()
    q_s = Q_S.copy()
    aerobulk.turb("coare3p6", 2.0, 10.0, sst, T_AIR, q_s, Q_AIR, U, cool_skin=True,
                  Qsw=RAD_SW, rad_lw=RAD_LW, slp=SLP)
    assert np.array_equal(sst, SST) and np.array_equal(q_s, Q_S)


@pytest.mark.parametrize("algo", ["coare3p0", "coare3p6", "ecmwf"])
def test_turb_cool_skin(algo):
    r = turb(algo, cool_skin=True, Qsw=RAD_SW, rad_lw=RAD_LW, slp=SLP)
    # the skin is cooler where the sun is weak (COARE: warmer in strong sun and weak wind)
    assert np.all(r["dT_cs"][:3] < 0)
    assert np.allclose(r["T_s"], SST + r["dT_cs"])


@pytest.mark.parametrize("algo", ["coare3p6", "ecmwf"])
def test_turb_warm_layer_series(algo):
    nt = 24
    kw = {"lon": LON} if algo.startswith("coare") else {}
    dT_wl = []
    for kt in range(1, nt + 1):
        if algo.startswith("coare"):
            kw["isecday_utc"] = (kt - 1) * 3600
        r = turb(algo, cool_skin=True, warm_layer=True, Qsw=RAD_SW, rad_lw=RAD_LW, slp=SLP, kt=kt, nt=nt, **kw)
        dT_wl.append(r["dT_wl"])
    dT_wl = np.array(dT_wl)
    assert np.all(np.isfinite(dT_wl)) and np.all(dT_wl >= 0)
    assert dT_wl[:, RAD_SW > 0].max() > 0  # the sun warms the top layer
    # a new series (time step 1) after a complete one, and after an interrupted one
    for _ in range(2):
        r1 = turb(algo, cool_skin=True, warm_layer=True, Qsw=RAD_SW, rad_lw=RAD_LW, slp=SLP, kt=1, nt=nt,
                  **({**kw, "isecday_utc": 0} if kw else {}))
        assert np.array_equal(r1["dT_wl"], dT_wl[0])


def test_model_skin_series():
    nt = 6
    first = None
    for jt in range(1, nt + 1):
        r = model("coare3p0", skin=True, rad_sw=RAD_SW, rad_lw=RAD_LW, isecday_utc=(jt - 1) * 3600, lon=LON,
                  jt=jt, nt=nt)
        assert np.all(np.isfinite(r["T_s"]))
        first = r if first is None else first
    again = model("coare3p0", skin=True, rad_sw=RAD_SW, rad_lw=RAD_LW, isecday_utc=0, lon=LON, jt=1, nt=nt)
    for k in first:
        assert np.array_equal(first[k], again[k])


def test_errors():
    with pytest.raises(ValueError, match="unknown algorithm"):
        turb("coare4")
    with pytest.raises(ValueError, match="not available"):
        turb("ncar", cool_skin=True, Qsw=RAD_SW, rad_lw=RAD_LW, slp=SLP)
    with pytest.raises(ValueError, match="need Qsw"):
        turb("ecmwf", cool_skin=True)
    with pytest.raises(ValueError, match="isecday_utc and lon"):
        turb("coare3p6", warm_layer=True, Qsw=RAD_SW, rad_lw=RAD_LW, slp=SLP)
    with pytest.raises(ValueError, match="broadcast"):
        aerobulk.turb("ncar", 2.0, 10.0, SST, T_AIR[:3], Q_S, Q_AIR, U)
    with pytest.raises(ValueError, match="must follow"):
        turb("ecmwf", cool_skin=True, warm_layer=True, Qsw=RAD_SW, rad_lw=RAD_LW, slp=SLP, kt=2, nt=3)
    with pytest.raises(ValueError, match="not in"):
        turb("ncar", kt=4, nt=3)
    with pytest.raises(ValueError, match="> 0"):
        aerobulk.turb("ncar", 0.0, 10.0, SST, T_AIR, Q_S, Q_AIR, U)
    with pytest.raises(ValueError, match="both rad_sw and rad_lw"):
        model("coare3p6", rad_sw=RAD_SW)
    with pytest.raises(ValueError, match="skin needs"):
        model("coare3p6", skin=True)
    with pytest.raises(ValueError, match="only used with skin"):
        model("coare3p6", isecday_utc=0, lon=LON)
