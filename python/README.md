# AeroBulk for Python

A thin Python binding to [AeroBulk](https://github.com/brodeau/aerobulk)'s Fortran library:
the bulk algorithms COARE 3.0, COARE 3.6, NCAR, ECMWF and Andreas, with the cool-skin and
warm-layer schemes of COARE and ECMWF.

(The other folders in `python/` are AeroBulk's standalone scripts for plots and forcing data;
they are not part of the package.)

## Installation

From the root of the AeroBulk repository (needs a Fortran and a C compiler, e.g. `gfortran` and `gcc`):

```sh
pip install .
```

This builds AeroBulk with CMake in `build/` (the Makefile is not used and not touched) and
installs the package `aerobulk`. To run the tests: `pip install pytest` and `pytest`.

## Use

```python
import numpy as np
import aerobulk

# transfer coefficients (TURB_* in Fortran): heights zt and zu [m], sea surface temperature [K],
# potential air temperature [K], specific humidity at the surface and in the air [kg/kg],
# wind speed [m/s]
r = aerobulk.turb("coare3p6", 2.0, 10.0, T_s=300.0, t_zt=298.0, q_s=0.0213, q_zt=0.016, U_zu=np.arange(1.0, 25.0))
r["Cd"], r["Ch"], r["Ce"], r["u_star"], r["L"]

# turbulent fluxes (AEROBULK_MODEL in Fortran): absolute air temperature [K], humidity as
# specific humidity [kg/kg], dew point [K] or relative humidity [%], wind components [m/s],
# sea level pressure [Pa]
f = aerobulk.model("ecmwf", 2.0, 10.0, sst=300.0, t_zt=298.0, hum_zt=80.0, U_zu=8.0, V_zu=-2.0, slp=101325.0)
f["QL"], f["QH"], f["Tau_x"], f["Tau_y"], f["Evap"]
```

Fields are numpy arrays or scalars of any shape, broadcast against each other; the results, a
dict of arrays, have that shape. See `help(aerobulk.turb)` and `help(aerobulk.model)`.

### Cool skin and warm layer

```python
for kt in range(1, nt + 1):
    r = aerobulk.turb("coare3p6", 2.0, 10.0, sst[kt - 1], ..., cool_skin=True, warm_layer=True,
                      Qsw=Qsw[kt - 1], rad_lw=rad_lw[kt - 1], slp=slp[kt - 1],
                      isecday_utc=isecday[kt - 1], lon=lon, kt=kt, nt=nt, dt=3600.0)
```

The warm layer keeps a state from one time step to the next, so it runs as a series of time
steps `kt = 1, ..., nt` (`jt` with `model`) of fields of the same shape; time step 1 always starts
a new series. AeroBulk keeps this state in its Fortran modules: one series at a time per process.

### Notes

- AeroBulk stops the process on inconsistent input. The binding checks the arguments first, but
  `model` also stops when the fields are out of physical range (e.g. temperatures in °C).
- `model` prints AeroBulk's log on standard output.
