# cython: language_level=3, boundscheck=False, wraparound=False
#
# Low-level binding to the C interface of AeroBulk (src/mod_aerobulk_c.f90).
# All arrays: contiguous float64, 1D, of the same length n. Checking the arguments is up to the
# caller (aerobulk/__init__.py): AeroBulk stops the process on inconsistent input.

cdef extern from *:
    """
    void aerobulk_c_model(int ialgo, int jt, int Nt, int Niter, double dt, double zt, double zu, int n,
                          const double *sst, const double *t_zt, const double *hum_zt,
                          const double *U_zu, const double *V_zu, const double *slp,
                          int l_skin, int l_rad, const double *rad_sw, const double *rad_lw,
                          int l_time, int isecday_utc, const double *plong,
                          double *QL, double *QH, double *Tau_x, double *Tau_y, double *Evap, double *T_s);
    void aerobulk_c_turb(int ialgo, int kt, int Nt, int Niter, double dt, double zt, double zu, int n,
                         double *T_s, const double *t_zt, double *q_s, const double *q_zt, const double *U_zu,
                         int l_cs, int l_wl,
                         const double *Qsw, const double *rad_lw, const double *slp,
                         int isecday_utc, const double *plong,
                         double *Cd, double *Ch, double *Ce, double *t_zu, double *q_zu, double *Ubzu,
                         double *dT_cs, double *dT_wl, double *Hz_wl,
                         double *CdN, double *ChN, double *CeN, double *z0, double *u_star, double *L,
                         double *UN10);
    """
    void aerobulk_c_model(int ialgo, int jt, int Nt, int Niter, double dt, double zt, double zu, int n,
                          const double *sst, const double *t_zt, const double *hum_zt,
                          const double *U_zu, const double *V_zu, const double *slp,
                          int l_skin, int l_rad, const double *rad_sw, const double *rad_lw,
                          int l_time, int isecday_utc, const double *plong,
                          double *QL, double *QH, double *Tau_x, double *Tau_y, double *Evap, double *T_s)
    void aerobulk_c_turb(int ialgo, int kt, int Nt, int Niter, double dt, double zt, double zu, int n,
                         double *T_s, const double *t_zt, double *q_s, const double *q_zt, const double *U_zu,
                         int l_cs, int l_wl,
                         const double *Qsw, const double *rad_lw, const double *slp,
                         int isecday_utc, const double *plong,
                         double *Cd, double *Ch, double *Ce, double *t_zu, double *q_zu, double *Ubzu,
                         double *dT_cs, double *dT_wl, double *Hz_wl,
                         double *CdN, double *ChN, double *CeN, double *z0, double *u_star, double *L,
                         double *UN10)


def model(int ialgo, int jt, int nt, int niter, double dt, double zt, double zu,
          const double[::1] sst, const double[::1] t_zt, const double[::1] hum_zt,
          const double[::1] u_zu, const double[::1] v_zu, const double[::1] slp,
          bint skin, bint rad, const double[::1] rad_sw, const double[::1] rad_lw,
          bint time, int isecday_utc, const double[::1] lon,
          double[::1] ql, double[::1] qh, double[::1] tau_x, double[::1] tau_y,
          double[::1] evap, double[::1] t_s):
    cdef int n = sst.shape[0]
    # with the GIL: AeroBulk's state is global, one call at a time
    aerobulk_c_model(ialgo, jt, nt, niter, dt, zt, zu, n,
                     &sst[0], &t_zt[0], &hum_zt[0], &u_zu[0], &v_zu[0], &slp[0],
                     skin, rad, &rad_sw[0], &rad_lw[0], time, isecday_utc, &lon[0],
                     &ql[0], &qh[0], &tau_x[0], &tau_y[0], &evap[0], &t_s[0])


def turb(int ialgo, int kt, int nt, int niter, double dt, double zt, double zu,
         double[::1] t_s, const double[::1] t_zt, double[::1] q_s, const double[::1] q_zt,
         const double[::1] u_zu, bint cool_skin, bint warm_layer,
         const double[::1] qsw, const double[::1] rad_lw, const double[::1] slp,
         int isecday_utc, const double[::1] lon,
         double[::1] cd, double[::1] ch, double[::1] ce, double[::1] t_zu, double[::1] q_zu,
         double[::1] ubzu, double[::1] dt_cs, double[::1] dt_wl, double[::1] hz_wl,
         double[::1] cdn, double[::1] chn, double[::1] cen, double[::1] z0, double[::1] u_star,
         double[::1] l, double[::1] un10):
    cdef int n = t_s.shape[0]
    aerobulk_c_turb(ialgo, kt, nt, niter, dt, zt, zu, n,
                    &t_s[0], &t_zt[0], &q_s[0], &q_zt[0], &u_zu[0], cool_skin, warm_layer,
                    &qsw[0], &rad_lw[0], &slp[0], isecday_utc, &lon[0],
                    &cd[0], &ch[0], &ce[0], &t_zu[0], &q_zu[0], &ubzu[0],
                    &dt_cs[0], &dt_wl[0], &hz_wl[0],
                    &cdn[0], &chn[0], &cen[0], &z0[0], &u_star[0], &l[0], &un10[0])
