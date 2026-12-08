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

The package has AeroBulk's version (`aerobulk.__version__`), set in one place: `project(aerobulk
VERSION ...)` in `CMakeLists.txt`.

## Example

[`examples/example_call_aerobulk.py`](examples/example_call_aerobulk.py) computes the fluxes of
the Fortran example `src/tests/example_call_aerobulk.f90` (same results) and the transfer
coefficients of all algorithms against the wind speed (plotted if matplotlib is installed):

```sh
python python/examples/example_call_aerobulk.py
```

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

## Future work: no STOP in the library

AeroBulk handles errors with `ctl_stop` (`src/mod_const.f90`), which ends with `STOP`. In a
program that is fine, but in a library it ends the host as well: here the whole Python session
(and in C++ the whole program). The binding works around it by checking the arguments in Python
before calling Fortran, which duplicates AeroBulk's own checks and cannot cover all of them (the
range checks of `AEROBULK_INIT`, `check_unit_consistency`).

The way out is for `ctl_stop` to record the error instead of stopping: an error flag and message
in `mod_const`, the routines returning early when it is set, and the `BIND(c)` routines of
`src/mod_aerobulk_c.f90` passing it on as a return code, which the Python layer turns into an
exception (and the C++ interface into `std::runtime_error`). The Fortran programs and the
Makefile build can keep stopping, by checking the flag (or with a `STOP` in `ctl_stop` kept
behind a switch). Once done, most checks in `python/aerobulk/__init__.py` can go.
