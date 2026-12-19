! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************

MODULE phen_budburst_mod

!-----------------------------------------------------------------------------
! Budburst for deciduous TRIFFID phenology, used for a PFT when phen_bb_doy
! or phen_bb_gdd is set: leaves come out once a year, on a set day or
! after enough spring warmth, and the canopy stays bare through winter.
!
! In the standard phenology (phenol) leaves regrow whenever the daily leaf
! turnover falls below twice its minimum, so a deciduous canopy can regrow
! in a mild winter spell, and spring regrowth uses the same temperature
! threshold as autumn leaf fall (tleaf_of, dgl_dt). With budburst on:
!
!   1. Once the canopy has fallen to its floor (phen = 0.01, the fraction
!      of the balanced LAI) after this year's budburst, the PFT is
!      dormant. phenol grows no leaves while it is dormant, nor before
!      this year's budburst.
!   2. Budburst is on day of year phen_bb_doy, or on the day the growing
!      degree-days reach phen_bb_gdd (degC d). The growing degree-days are
!      summed from the winter solstice over each time step,
!
!        GDD = SUM MAX(T_air - phen_bb_tbase, 0) * dt / 86400,
!
!      with T_air the air temperature (degC), phen_bb_tbase the base
!      temperature (degC) and dt the time step (s).
!   3. Autumn leaf fall is phenol's standard cold leaf drop, held off for
!      phen_bb_min_days after budburst. The drop responds to cold nights,
!      so without the hold a cool spell could stop the spring flush, or
!      shed a summer canopy and start dormancy.
!   4. With vcmax_ontogeny = 1 (jules_vegetation), autumn leaf fall is
!      instead a one-way senescence (Delpierre et al. 2009, Agric. For.
!      Meteorol. 149: 938-948; "Delpierre" below), in three stages:
!      commitment (colouring), leaf fall, dormancy. A senescence sum S
!      ((degC)**x d) grows once a day, on the day's last time step, while
!      the PFT is not dormant (Delpierre Eqs 1.1 and 1.2):
!
!        R = (T_b - T)**x * f(P)**y   if P < P_start, P < P_prev and T < T_b
!        R = 0                        otherwise
!        S = S + R
!
!      T is the day's mean air temperature, (T_min + T_max) / 2 of the time
!      step values (degC), as in Delpierre; P and P_prev the day lengths (h)
!      of the day and the day before; P_start phen_sen_pstart (h); T_b
!      phen_sen_tb (degC); x and y phen_sen_x and phen_sen_y; and
!      f(P) = P / P_start (phen_sen_fp = 1, Delpierre Eq. 2.1) or
!      1 - P / P_start (2, Eq. 2.2). In plain terms: once the days shorten
!      past P_start, each day adds to S, and cooler days add more. The
!      first day on which S reaches Y_crit (phen_sen_ycrit), after
!      phen_bb_min_days from budburst, is the commitment day
!      (phen_sen_day), Delpierre's Y90 colouring date (Eq. 1.3).
!      Commitment cannot be undone until the next budburst, as in
!      Delpierre's one-way model.
!
!      Departures from Delpierre:
!        - Delpierre predict the colouring date only. JULES needs the leaf
!          area, so from commitment phenol lowers the canopy fraction
!          linearly, from its value at commitment (phen_sen_phen0) to the
!          floor in phen_sen_fall_days days, with no regrowth on warm
!          days; reaching the floor makes the PFT dormant. The fall rate
!          is a fixed duration and adds no temperature response of its own.
!        - Delpierre do not say when in the year the photoperiod gate
!          opens. Here the day length must also be falling (P < P_prev),
!          so the sum starts after the longest day, in either hemisphere.
!        - In JULES's standard phenology, cold days also raise the leaf
!          turnover (leaf_lit). For these PFTs leaf_lit leaves that cold
!          amplifier out, so before commitment the leaf litter is the
!          background turnover and the committed fall is the autumn leaf
!          loss, counted once.
!      Budburst clears S, the commitment day and phen_sen_phen0.
!
!      Day length, with the declination of the standalone zenith angle
!      (zenith_mod) and the latitude lat of the land point:
!
!        dec = -23.4 deg * COS(2 * pi * (doy + 10) / days in the year)
!        P   = 24 / pi * ACOS(-TAN(lat) * TAN(dec))   (h)
!
!      The day's air temperature extremes are not in dumps, which are
!      written at the start of a day.
!
! The budburst year starts on the first time step of the local winter
! solstice, the day the declination of the day-length formula above is
! furthest into the other hemisphere: day of year ndays - 10 (about 21
! December) at latitudes >= 0, NINT(ndays / 2) - 10 (about 22 June) south
! of the equator. So the degree-days are summed through each hemisphere's
! own winter and spring, as in CLM's seasonal-deciduous onset, which sums
! them once the days lengthen after the winter solstice. phen_bb_doy is
! still a day of year: budburst is on the first day at least as many days
! after the solstice as phen_bb_doy is. A point that never reaches
! phen_bb_gdd in a year stays leafless that year, as a site too cold for
! the PFT, so set budburst only for deciduous PFTs.
!
! For each land point and PFT the module keeps, in dumps, the growing
! degree-days since the winter solstice (degC d), the day of year of this
! year's
! budburst (-1 until it happens) and whether the PFT is dormant (1) or
! not (0). The budburst day is public so other schemes, such as the
! store's leaf flush, can start at the model's budburst. With
! vcmax_ontogeny = 1 it also keeps S, the commitment day and the canopy
! fraction at commitment, public for later coupling (resorption).
!
! MDK, 19/12/26
!-----------------------------------------------------------------------------

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

PRIVATE
PUBLIC :: phen_gdd, phen_bb_day, phen_dormant, phen_bb_alloc,                  &
          phen_bb_update, phen_bb_on, phen_bb_blocked, phen_bb_in_leaf,       &
          phen_sen_s, phen_sen_day, phen_sen_phen0, phen_sen_on,             &
          phen_sen_committed, phen_sen_set_lat, phen_sen_lat

REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_gdd(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_bb_day(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_dormant(:,:)

! One-way senescence (vcmax_ontogeny = 1), for each land point and PFT:
! the senescence sum S ((degC)**x d); the commitment day of year (-1 = not
! committed); the canopy fraction at commitment (-1 = not yet set; set by
! phenol on the first day of the fall).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_sen_s(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_sen_day(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_sen_phen0(:,:)

! The day's lowest and highest air temperature so far (K), not in dumps.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_sen_tlo(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_sen_thi(:,:)

! Latitude of each land point (radians), from phen_sen_set_lat: the day
! length, the start of the budburst year and the end of the leaf trim
! year (leaf_trim_mod).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_sen_lat(:)

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='PHEN_BUDBURST_MOD'

CONTAINS

!-----------------------------------------------------------------------------
! True when budburst is on for PFT n, that is when phen_bb_doy or
! phen_bb_gdd is set.
!
! MDK, 24/10/26
!-----------------------------------------------------------------------------
LOGICAL FUNCTION phen_bb_on( n )

USE pftparm, ONLY: phen_bb_doy, phen_bb_gdd
USE pftparm, ONLY: is_set

IMPLICIT NONE

INTEGER, INTENT(IN) :: n

phen_bb_on = is_set(phen_bb_doy(n)) .OR. is_set(phen_bb_gdd(n))

END FUNCTION phen_bb_on

!-----------------------------------------------------------------------------
! True when PFT n has budburst and one-way senescence (vcmax_ontogeny = 1,
! l_vcmax_ont_sen, vcmax_ont_pft = 1).
!
! MDK, 09/12/26
!-----------------------------------------------------------------------------
LOGICAL FUNCTION phen_sen_on( n )

USE jules_vegetation_mod, ONLY: vcmax_ontogeny, vcmax_ontogeny_on,            &
                                l_vcmax_ont_sen
USE pftparm, ONLY: vcmax_ont_pft

IMPLICIT NONE

INTEGER, INTENT(IN) :: n

phen_sen_on = vcmax_ontogeny == vcmax_ontogeny_on .AND. l_vcmax_ont_sen      &
              .AND. phen_bb_on(n) .AND. vcmax_ont_pft(n) == 1

END FUNCTION phen_sen_on

!-----------------------------------------------------------------------------
! True when PFT n at land point l has one-way senescence and is committed
! (from the commitment day until the next budburst).
!
! MDK, 07/12/26
!-----------------------------------------------------------------------------
LOGICAL FUNCTION phen_sen_committed( l, n )

IMPLICIT NONE

INTEGER, INTENT(IN) :: l, n

phen_sen_committed = .FALSE.
IF (.NOT. phen_sen_on(n) .OR. .NOT. ALLOCATED(phen_sen_day)) RETURN
phen_sen_committed = phen_sen_day(l,n) >= 0.0

END FUNCTION phen_sen_committed

!-----------------------------------------------------------------------------
! Stores the latitude of each land point (from the model grid, in degrees)
! for the day length of one-way senescence and the start of the budburst
! year. Done once; called by the standalone driver.
!
! MDK, 11/12/26
!-----------------------------------------------------------------------------
SUBROUTINE phen_sen_set_lat( land_pts, row_length, rows, land_index,          &
                             latitude )

USE conversions_mod, ONLY: pi_over_180

IMPLICIT NONE

INTEGER, INTENT(IN) ::                                                         &
  ! Number of land points.
  land_pts,                                                                    &
  ! Size of the model grid.
  row_length, rows,                                                            &
  ! Position of each land point on the grid.
  land_index(land_pts)

REAL, INTENT(IN) ::                                                            &
  ! Latitude of the grid points (degrees).
  latitude(row_length, rows)

INTEGER :: i, j, l

IF (ALLOCATED(phen_sen_lat)) RETURN
ALLOCATE(phen_sen_lat(land_pts))

DO l = 1,land_pts
  j = (land_index(l) - 1) / row_length + 1
  i = land_index(l) - (j - 1) * row_length
  phen_sen_lat(l) = pi_over_180 * latitude(i,j)
END DO

END SUBROUTINE phen_sen_set_lat

!-----------------------------------------------------------------------------
! Allocates the budburst state, if not already allocated, at its values
! for a fresh start: no degree-days, no budburst yet (-1), not dormant; no
! senescence sum, not committed.
!-----------------------------------------------------------------------------
SUBROUTINE phen_bb_alloc( land_pts )

USE jules_surface_types_mod, ONLY: npft

USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle
CHARACTER(LEN=*), PARAMETER :: RoutineName='PHEN_BB_ALLOC'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

IF (.NOT. ALLOCATED(phen_gdd)) THEN
  ALLOCATE(phen_gdd(land_pts, npft))
  phen_gdd(:,:) = 0.0
END IF

IF (.NOT. ALLOCATED(phen_bb_day)) THEN
  ALLOCATE(phen_bb_day(land_pts, npft))
  phen_bb_day(:,:) = -1.0
END IF

IF (.NOT. ALLOCATED(phen_dormant)) THEN
  ALLOCATE(phen_dormant(land_pts, npft))
  phen_dormant(:,:) = 0.0
END IF

! One-way senescence.
! MDK, 07/12/26
IF (.NOT. ALLOCATED(phen_sen_s)) THEN
  ALLOCATE(phen_sen_s(land_pts, npft), phen_sen_day(land_pts, npft),          &
           phen_sen_phen0(land_pts, npft), phen_sen_tlo(land_pts, npft),      &
           phen_sen_thi(land_pts, npft))
  phen_sen_s(:,:)     = 0.0
  phen_sen_day(:,:)   = -1.0
  phen_sen_phen0(:,:) = -1.0
  phen_sen_tlo(:,:)   = HUGE(1.0)
  phen_sen_thi(:,:)   = -HUGE(1.0)
END IF

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

END SUBROUTINE phen_bb_alloc

!-----------------------------------------------------------------------------
! Track spring warming for PFT ft and mark the day its leaves come out,
! so phenol knows when the PFT may grow leaves. Called every time step,
! it adds the step's growing degree-days and marks budburst. It does
! nothing for a PFT without budburst.
!
! On the first time step of the local winter solstice (phen_year_start)
! the degree-days go back to 0 and the budburst day to -1 (not yet).
! Budburst happens on the first step on which the days since the solstice
! reach those of phen_bb_doy, or the degree-days reach phen_bb_gdd. That
! day of year is stored as this year's budburst day, and the PFT is no
! longer dormant.
!
! With one-way senescence (phen_sen_on), budburst also clears the
! senescence sum, the commitment day and the canopy fraction at
! commitment. Each step then updates the day's air temperature extremes,
! and on the day's last step, while the PFT is not dormant, the day's
! senescence rate is added to S and commitment is tested (module header,
! item 4).
!
! MDK, 11/12/26
!-----------------------------------------------------------------------------
SUBROUTINE phen_bb_update( land_pts, veg_pts, veg_index, ft, timestep, tair )

USE pftparm, ONLY: phen_bb_doy, phen_bb_gdd, phen_bb_tbase
USE pftparm, ONLY: is_set
USE model_time_mod, ONLY: current_time
USE datetime_utils_mod, ONLY: day_of_year
USE time_info_mod, ONLY: l_360, l_leap
USE water_constants_mod, ONLY: tm
USE pftparm, ONLY: phen_sen_pstart, phen_sen_tb, phen_sen_x, phen_sen_y,       &
                   phen_sen_fp, phen_sen_ycrit
USE datetime_utils_mod, ONLY: days_in_year
USE conversions_mod, ONLY: rsec_per_day
USE ereport_mod, ONLY: ereport

USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

IMPLICIT NONE

INTEGER, INTENT(IN) ::                                                         &
  ! Number of land points.
  land_pts,                                                                    &
  ! Number of points with this PFT.
  veg_pts,                                                                     &
  ! Index of those points on the land grid.
  veg_index(land_pts),                                                         &
  ! Plant functional type.
  ft

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! Model time step (s).
  timestep,                                                                    &
  ! Air temperature (K).
  tair(land_pts)

INTEGER :: j, l, errcode
! Day of the year; days in the year.
REAL(KIND=real_jlslsm) :: doy, ndays
! Day of year the budburst year starts at the point.
REAL(KIND=real_jlslsm) :: doy_start
! One-way senescence: PFT has it; first and last time step of the day.
LOGICAL :: l_sen, l_day_start, l_day_end
! The day's mean air temperature (degC); day length of the day and the day
! before (h); the day's senescence rate; the photoperiod factor.
REAL(KIND=real_jlslsm) :: t_day, p_day, p_prev, r_sen, f_p

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='PHEN_BB_UPDATE'

IF (.NOT. phen_bb_on(ft)) RETURN
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

CALL phen_bb_alloc( land_pts )

doy   = REAL(day_of_year(current_time%year, current_time%month,                &
                         current_time%day, l_360, l_leap))
ndays = REAL(days_in_year(current_time%year, l_360, l_leap))

! One-way senescence: the day's first and last time step, and the day
! lengths of the day and the day before.
l_sen       = phen_sen_on(ft)
l_day_start = REAL(current_time%time) < timestep
l_day_end   = REAL(current_time%time) + timestep > rsec_per_day - 0.5

IF (.NOT. ALLOCATED(phen_sen_lat)) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'Budburst needs the latitude of the land points ' //            &
               '(phen_sen_set_lat), set by the standalone driver.')
END IF

DO j = 1,veg_pts
  l = veg_index(j)
  doy_start = phen_year_start(phen_sen_lat(l), ndays)

  ! First time step of the budburst year: restart the degree-days and
  ! budburst.
  IF (l_day_start .AND. doy == doy_start) THEN
    phen_gdd(l,ft)    = 0.0
    phen_bb_day(l,ft) = -1.0
  END IF

  IF (is_set(phen_bb_gdd(ft)))                                                 &
    phen_gdd(l,ft) = phen_gdd(l,ft)                                            &
                     + MAX(tair(l) - tm - phen_bb_tbase(ft), 0.0)              &
                       * timestep / rsec_per_day

  IF (phen_bb_day(l,ft) < 0.0) THEN
    IF ((is_set(phen_bb_doy(ft)) .AND.                                        &
         days_since(doy, doy_start, ndays) >=                                  &
         days_since(phen_bb_doy(ft), doy_start, ndays)) .OR.                   &
        (is_set(phen_bb_gdd(ft)) .AND. phen_gdd(l,ft) >= phen_bb_gdd(ft)))     &
    THEN
      phen_bb_day(l,ft)  = doy
      phen_dormant(l,ft) = 0.0

      IF (l_sen) THEN
        phen_sen_s(l,ft)     = 0.0
        phen_sen_day(l,ft)   = -1.0
        phen_sen_phen0(l,ft) = -1.0
      END IF
    END IF
  END IF

  IF (l_sen) THEN
    ! The day's air temperature extremes.
    IF (l_day_start) THEN
      phen_sen_tlo(l,ft) = tair(l)
      phen_sen_thi(l,ft) = tair(l)
    ELSE
      phen_sen_tlo(l,ft) = MIN(phen_sen_tlo(l,ft), tair(l))
      phen_sen_thi(l,ft) = MAX(phen_sen_thi(l,ft), tair(l))
    END IF

    ! The day's last step: add the day's rate and test commitment.
    IF (l_day_end .AND. phen_dormant(l,ft) < 0.5) THEN
      t_day  = 0.5 * (phen_sen_tlo(l,ft) + phen_sen_thi(l,ft)) - tm
      p_day  = day_length(phen_sen_lat(l), doy, ndays)
      p_prev = day_length(phen_sen_lat(l), doy - 1.0, ndays)

      IF (p_day < phen_sen_pstart(ft) .AND. p_day < p_prev .AND.              &
          t_day < phen_sen_tb(ft)) THEN
        r_sen = (phen_sen_tb(ft) - t_day)**phen_sen_x(ft)

        IF (phen_sen_y(ft) > 0.0) THEN
          f_p = p_day / phen_sen_pstart(ft)
          IF (NINT(phen_sen_fp(ft)) == 2) f_p = 1.0 - f_p
          r_sen = r_sen * f_p**phen_sen_y(ft)
        END IF

        phen_sen_s(l,ft) = phen_sen_s(l,ft) + r_sen
      END IF

      IF (phen_sen_day(l,ft) < 0.0 .AND.                                      &
          phen_sen_s(l,ft) >= phen_sen_ycrit(ft) .AND.                        &
          .NOT. phen_bb_in_leaf(l,ft)) phen_sen_day(l,ft) = doy
    END IF

  END IF

END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

END SUBROUTINE phen_bb_update

!-----------------------------------------------------------------------------
! Used by phenol: true when PFT n at land point l may not grow leaves,
! because it is dormant, this year's budburst has not happened yet, or
! (one-way senescence) it is committed to senescence. False for a PFT
! without budburst.
!
! MDK, 07/12/26
!-----------------------------------------------------------------------------
LOGICAL FUNCTION phen_bb_blocked( l, n )

IMPLICIT NONE

INTEGER, INTENT(IN) :: l, n

phen_bb_blocked = .FALSE.
IF (.NOT. phen_bb_on(n) .OR. .NOT. ALLOCATED(phen_bb_day)) RETURN
phen_bb_blocked = phen_bb_day(l,n) < 0.0 .OR. phen_dormant(l,n) > 0.5       &
                  .OR. phen_sen_committed(l,n)

END FUNCTION phen_bb_blocked

!-----------------------------------------------------------------------------
! Used by phenol: true when PFT n at land point l is less than
! phen_bb_min_days after this year's budburst, so the cold leaf drop is
! held off. False without budburst, before this year's budburst, or when
! phen_bb_min_days <= 0. The days since budburst run on across the end of
! the calendar year.
!
! MDK, 11/12/26
!-----------------------------------------------------------------------------
LOGICAL FUNCTION phen_bb_in_leaf( l, n )

USE pftparm, ONLY: phen_bb_min_days
USE model_time_mod, ONLY: current_time
USE datetime_utils_mod, ONLY: day_of_year, days_in_year
USE time_info_mod, ONLY: l_360, l_leap

IMPLICIT NONE

INTEGER, INTENT(IN) :: l, n
REAL(KIND=real_jlslsm) :: doy, ndays

phen_bb_in_leaf = .FALSE.
IF (.NOT. phen_bb_on(n) .OR. .NOT. ALLOCATED(phen_bb_day)) RETURN
IF (phen_bb_day(l,n) < 0.0 .OR. phen_bb_min_days(n) <= 0.0) RETURN
doy   = REAL(day_of_year(current_time%year, current_time%month,                &
                         current_time%day, l_360, l_leap))
ndays = REAL(days_in_year(current_time%year, l_360, l_leap))
phen_bb_in_leaf = days_since(doy, phen_bb_day(l,n), ndays) <                  &
                  phen_bb_min_days(n)

END FUNCTION phen_bb_in_leaf

!-----------------------------------------------------------------------------
! Day length (h) on day of year doy of a year of ndays days at latitude lat
! (radians): the sun's centre above the horizon, with the declination of
! the standalone zenith angle (zenith_mod),
!
!   dec = -23.4 deg * COS(2 * pi * (doy + 10) / ndays)
!   P   = 24 / pi * ACOS(-TAN(lat) * TAN(dec)),
!
! the ACOS argument held in [-1, 1] (polar day and night).
!
! MDK, 07/12/26
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm) FUNCTION day_length( lat, doy, ndays )

USE conversions_mod, ONLY: pi, pi_over_180

IMPLICIT NONE

REAL(KIND=real_jlslsm), INTENT(IN) :: lat, doy, ndays

REAL(KIND=real_jlslsm) :: dec, c

dec = -23.4 * pi_over_180 * COS(2.0 * pi * (doy + 10.0) / ndays)
c   = MAX(-1.0, MIN(1.0, -TAN(lat) * TAN(dec)))
day_length = 24.0 / pi * ACOS(c)

END FUNCTION day_length

!-----------------------------------------------------------------------------
! Day of year on which the budburst year starts at latitude lat (radians)
! in a year of ndays days: the local winter solstice of the day-length
! declination, ndays - 10 at lat >= 0 and NINT(ndays / 2) - 10 south of
! the equator.
!
! MDK, 11/12/26
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm) FUNCTION phen_year_start( lat, ndays )

IMPLICIT NONE

REAL(KIND=real_jlslsm), INTENT(IN) :: lat, ndays

IF (lat >= 0.0) THEN
  phen_year_start = ndays - 10.0
ELSE
  phen_year_start = REAL(NINT(0.5 * ndays)) - 10.0
END IF

END FUNCTION phen_year_start

!-----------------------------------------------------------------------------
! Days from day of year doy0 to day of year doy, counted forward across
! the end of the year (0 to ndays - 1).
!
! MDK, 11/12/26
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm) FUNCTION days_since( doy, doy0, ndays )

IMPLICIT NONE

REAL(KIND=real_jlslsm), INTENT(IN) :: doy, doy0, ndays

days_since = MODULO(doy - doy0, ndays)

END FUNCTION days_since

END MODULE phen_budburst_mod
