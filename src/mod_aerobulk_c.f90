! AeroBulk / 2015 / L. Brodeau
! https://github.com/brodeau/aerobulk/
!
! C interface (BIND(c)) to AEROBULK_MODEL and to the TURB_* routines of the bulk algorithms,
! used by the Python package (python/aerobulk). Plain C types only: scalars by value, fields as
! contiguous 1D arrays of n points (passed to AeroBulk as (n,1) arrays), logicals as C ints.
!
! The bulk algorithm is given as an integer, as in include/aerobulk.hpp:
!    1: coare3p0   2: coare3p6   3: ncar   4: ecmwf   5: andreas
!
! The caller is responsible for checking the arguments: AeroBulk stops the program (ctl_stop)
! on inconsistent input.
! TODO: once ctl_stop records the error instead of STOP, return it from these routines as an
! error code (see "Future work" in python/README.md).

MODULE mod_aerobulk_c

   USE iso_c_binding, ONLY: c_int, c_double
   USE mod_const,     ONLY: wp, nb_iter, nitend, rdt
   USE mod_aerobulk,  ONLY: AEROBULK_MODEL
   USE mod_blk_coare3p0, ONLY: TURB_COARE3P0
   USE mod_blk_coare3p6, ONLY: TURB_COARE3P6
   USE mod_blk_ncar,     ONLY: TURB_NCAR
   USE mod_blk_ecmwf,    ONLY: TURB_ECMWF
   USE mod_blk_andreas,  ONLY: TURB_ANDREAS
   USE mod_skin_coare,   ONLY: dT_wl_coare => dT_wl, Hz_wl_coare => Hz_wl, Qnt_ac, Tau_ac
   USE mod_skin_ecmwf,   ONLY: dT_wl_ecmwf => dT_wl, Hz_wl_ecmwf => Hz_wl

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: aerobulk_c_model, aerobulk_c_turb

   CHARACTER(len=8), DIMENSION(5), PARAMETER :: calgos = &
      & (/ 'coare3p0', 'coare3p6', 'ncar    ', 'ecmwf   ', 'andreas ' /)

CONTAINS

   SUBROUTINE start_series()
      !! The warm-layer state of COARE and ECMWF is allocated at the first time step and
      !! deallocated at the last. A series that was not run to its end leaves it allocated:
      !! free it, so that a new series (time step 1) can allocate it again.
      IF( ALLOCATED(Tau_ac) )      DEALLOCATE( Tau_ac )
      IF( ALLOCATED(Qnt_ac) )      DEALLOCATE( Qnt_ac )
      IF( ALLOCATED(dT_wl_coare) ) DEALLOCATE( dT_wl_coare )
      IF( ALLOCATED(Hz_wl_coare) ) DEALLOCATE( Hz_wl_coare )
      IF( ALLOCATED(dT_wl_ecmwf) ) DEALLOCATE( dT_wl_ecmwf )
      IF( ALLOCATED(Hz_wl_ecmwf) ) DEALLOCATE( Hz_wl_ecmwf )
   END SUBROUTINE start_series


   SUBROUTINE aerobulk_c_model( ialgo, jt, Nt, Niter, dt, zt, zu, n,          &
      &                         sst, t_zt, hum_zt, U_zu, V_zu, slp,           &
      &                         l_skin, l_rad, rad_sw, rad_lw,                &
      &                         l_time, isecday_utc, plong,                   &
      &                         QL, QH, Tau_x, Tau_y, Evap, T_s )             &
      &                         BIND(c, name='aerobulk_c_model')
      !! AEROBULK_MODEL: turbulent fluxes from the bulk state.
      !!  l_rad  : rad_sw and rad_lw are given
      !!  l_skin : use the cool-skin & warm-layer schemes (needs l_rad)
      !!  l_time : isecday_utc and plong are given (COARE warm layer)
      INTEGER(c_int), VALUE,             INTENT(in)  :: ialgo, jt, Nt, Niter, n
      REAL(c_double), VALUE,             INTENT(in)  :: dt, zt, zu
      REAL(c_double), DIMENSION(n,1),    INTENT(in)  :: sst, t_zt, hum_zt, U_zu, V_zu, slp
      INTEGER(c_int), VALUE,             INTENT(in)  :: l_skin, l_rad, l_time, isecday_utc
      REAL(c_double), DIMENSION(n,1),    INTENT(in)  :: rad_sw, rad_lw, plong
      REAL(c_double), DIMENSION(n,1),    INTENT(out) :: QL, QH, Tau_x, Tau_y, Evap, T_s

      IF( jt == 1 ) CALL start_series()
      rdt = dt

      IF( l_rad /= 0 .AND. l_time /= 0 ) THEN
         CALL AEROBULK_MODEL( jt, Nt, TRIM(calgos(ialgo)), zt, zu, sst, t_zt, hum_zt, U_zu, V_zu, slp, &
            &                 QL, QH, Tau_x, Tau_y, Evap,                                             &
            &                 Niter=Niter, l_use_skin=(l_skin /= 0), rad_sw=rad_sw, rad_lw=rad_lw,    &
            &                 T_s=T_s, isecday_utc=INT(isecday_utc), plong=plong )
      ELSEIF( l_rad /= 0 ) THEN
         CALL AEROBULK_MODEL( jt, Nt, TRIM(calgos(ialgo)), zt, zu, sst, t_zt, hum_zt, U_zu, V_zu, slp, &
            &                 QL, QH, Tau_x, Tau_y, Evap,                                             &
            &                 Niter=Niter, l_use_skin=(l_skin /= 0), rad_sw=rad_sw, rad_lw=rad_lw,    &
            &                 T_s=T_s )
      ELSE
         CALL AEROBULK_MODEL( jt, Nt, TRIM(calgos(ialgo)), zt, zu, sst, t_zt, hum_zt, U_zu, V_zu, slp, &
            &                 QL, QH, Tau_x, Tau_y, Evap, Niter=Niter )
         T_s = sst
      END IF

   END SUBROUTINE aerobulk_c_model


   SUBROUTINE aerobulk_c_turb( ialgo, kt, Nt, Niter, dt, zt, zu, n,              &
      &                        T_s, t_zt, q_s, q_zt, U_zu, l_cs, l_wl,           &
      &                        Qsw, rad_lw, slp, isecday_utc, plong,             &
      &                        Cd, Ch, Ce, t_zu, q_zu, Ubzu,                     &
      &                        dT_cs, dT_wl, Hz_wl,                              &
      &                        CdN, ChN, CeN, z0, u_star, L, UN10 )              &
      &                        BIND(c, name='aerobulk_c_turb')
      !! TURB_<algorithm>: transfer coefficients and air properties at zu.
      !!  T_s, q_s are updated to the skin values with the cool-skin / warm-layer schemes.
      !!  Qsw, rad_lw, slp, isecday_utc and plong are only used by those schemes (isecday_utc and
      !!  plong by the COARE warm layer), and kt and Nt only by the warm layer.
      INTEGER(c_int), VALUE,          INTENT(in)    :: ialgo, kt, Nt, Niter, n, l_cs, l_wl, isecday_utc
      REAL(c_double), VALUE,          INTENT(in)    :: dt, zt, zu
      REAL(c_double), DIMENSION(n,1), INTENT(inout) :: T_s, q_s
      REAL(c_double), DIMENSION(n,1), INTENT(in)    :: t_zt, q_zt, U_zu, Qsw, rad_lw, slp, plong
      REAL(c_double), DIMENSION(n,1), INTENT(out)   :: Cd, Ch, Ce, t_zu, q_zu, Ubzu, dT_cs, dT_wl, Hz_wl
      REAL(c_double), DIMENSION(n,1), INTENT(out)   :: CdN, ChN, CeN, z0, u_star, L, UN10
      LOGICAL :: lcs, lwl

      IF( kt == 1 ) CALL start_series()
      nb_iter = Niter
      nitend  = Nt
      rdt     = dt
      lcs = ( l_cs /= 0 )
      lwl = ( l_wl /= 0 )

      SELECT CASE( ialgo )
      CASE( 1 )
         CALL TURB_COARE3P0( kt, zt, zu, T_s, t_zt, q_s, q_zt, U_zu, lcs, lwl,           &
            &                Cd, Ch, Ce, t_zu, q_zu, Ubzu,                               &
            &                pQsw=Qsw, prad_lw=rad_lw, pslp=slp, pdT_cs=dT_cs,           &
            &                isecday_utc=INT(isecday_utc), plong=plong,                  &
            &                pdT_wl=dT_wl, pHz_wl=Hz_wl,                                 &
            &                pCdN=CdN, pChN=ChN, pCeN=CeN, pz0=z0, pu_star=u_star, pL=L, pUN10=UN10 )
      CASE( 2 )
         CALL TURB_COARE3P6( kt, zt, zu, T_s, t_zt, q_s, q_zt, U_zu, lcs, lwl,           &
            &                Cd, Ch, Ce, t_zu, q_zu, Ubzu,                               &
            &                Qsw=Qsw, rad_lw=rad_lw, slp=slp, pdT_cs=dT_cs,              &
            &                isecday_utc=INT(isecday_utc), plong=plong,                  &
            &                pdT_wl=dT_wl, pHz_wl=Hz_wl,                                 &
            &                CdN=CdN, ChN=ChN, CeN=CeN, xz0=z0, xu_star=u_star, xL=L, xUN10=UN10 )
      CASE( 3 )
         CALL TURB_NCAR( zt, zu, T_s, t_zt, q_s, q_zt, U_zu,                             &
            &            Cd, Ch, Ce, t_zu, q_zu, Ubzu,                                   &
            &            CdN=CdN, ChN=ChN, CeN=CeN, xz0=z0, xu_star=u_star, xL=L, xUN10=UN10 )
      CASE( 4 )
         CALL TURB_ECMWF( kt, zt, zu, T_s, t_zt, q_s, q_zt, U_zu, lcs, lwl,              &
            &             Cd, Ch, Ce, t_zu, q_zu, Ubzu,                                  &
            &             pQsw=Qsw, prad_lw=rad_lw, pslp=slp, pdT_cs=dT_cs,              &
            &             pdT_wl=dT_wl, pHz_wl=Hz_wl,                                    &
            &             pCdN=CdN, pChN=ChN, pCeN=CeN, pz0=z0, pu_star=u_star, pL=L, pUN10=UN10 )
      CASE( 5 )
         CALL TURB_ANDREAS( zt, zu, T_s, t_zt, q_s, q_zt, U_zu,                          &
            &               Cd, Ch, Ce, t_zu, q_zu, Ubzu,                                &
            &               pCdN=CdN, pChN=ChN, pCeN=CeN, pz0=z0, pu_star=u_star, pL=L, pUN10=UN10 )
      END SELECT

   END SUBROUTINE aerobulk_c_turb

END MODULE mod_aerobulk_c
