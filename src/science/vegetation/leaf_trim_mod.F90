MODULE leaf_trim_mod
!-----------------------------------------------------------------------------
! Do Leaves pay for themselves? Once a year the canopy is trimmed dropping the
! lowest leaves did not deliver enough photosynthate to cover costs
! (respiration). The idea was originally in SDGVM
!
! Every time step, the net photosynthesis of a leaf at the bottom of the
! canopy, per unit leaf area:
!
!   a_b = A_gross - R_d        (mol CO2 m-2 leaf s-1)
!
! is worked out by the canopy code in sf_stom (-R_d in the dark):
!   - two-leaf canopy (can_rad_mod = 7): the mean leaf of the lowest of the
!     radiation scheme's ilayers layers,
!
!       a_b = f_sun * a_sun + (1 - f_sun) * a_shd,
!
!     f_sun the layer's sunlit fraction. Each class's absorbed PAR is the
!     layer's for that class. Their N, and so Vcmax, Jmax and Rd, is the
!     top leaf's times
!
!       exp(-knl * (ilayers - 1) * dL),
!
!     dL the leaf area of a layer: the N at the top of the layer, as
!     can_rad_mod = 6 does. Temperature and ci are each class's.
!   - multilayer canopy (can_rad_mod = 5, 6): the mean leaf of the lowest
!     layer, f_sun * a_sun + (1 - f_sun) * a_shd, its sunlit and shaded
!     leaves as the canopy works them out.
!
! While the canopy is in leaf (LAI >= lai_in_leaf_min) a_b is added up over
! a year:
!
!   G = sum of a_b * dt * 0.012        (kg C m-2 leaf per year)
!
! The year runs from one budburst to the next for PFTs with budburst
! (phen_bb_doy or phen_bb_gdd set), and otherwise ends in the local
! winter: on 31 December at latitudes >= 0 and on 30 June south of the
! equator. With leaf_trim_when = 1 every PFT uses the winter year end.
!
! At the year's end G is compared with what a leaf costs a year,
!
!   C = c_leaf * (1 + r_grow) / life,
!
! with c_leaf the leaf carbon per unit leaf area (lma * cmass with
! l_trait_phys, else sigl) and r_grow the growth respiration. life is the
! leaf's life in years: 1 for PFTs with budburst, and for any PFT whose
! canopy was in leaf for less than 90 % of the year (its leaves were all
! dropped), and otherwise the life from g_leaf_0 (the share of the leaves
! turned over in 360 days), at least one year.
!
! With leaf_trim_model = 2 the share of the full canopy allowed, f, then
! moves. With leaf_trim_step_model = 0 it moves by a fixed step,
! leaf_trim_inc:
!
!   G < C: f = MAX(f - leaf_trim_inc, shed_fmin)
!   G > C: f = MIN(f + leaf_trim_inc, 1)
!
! With leaf_trim_step_model = 1 it moves in proportion to the surplus, as
! in SDGVM: the surplus, limited to one cost either way, buys a change in
! LAI of
!
!   dL = leaf_trim_frac * MAX(MIN(G - C, C), -C) / (c_leaf * (1 + r_grow))
!
! (m2 m-2), and f moves by dL / L_bal, L_bal TRIFFID's balanced LAI, within
! shed_fmin and 1.
!
! f caps the phenological state like the drought caps of leaf_shed_mod:
! leaves above it are shed, and their regrowth is paid from the store. With
! l_leaf_trim_store the store's leaf flush (triffid_nsc_mod) also pays only
! for the share f of the canopy; the rest stays in the store. A thinner
! canopy lets more light reach its lowest leaves, so the trimming stops
! where they pay their way.
!
! A year shorter than days_year_min (the part year after a cold start) is
! not judged. A year with fewer than days_in_leaf_min days in leaf gives no
! test of the lowest leaves, and f moves up by leaf_trim_inc. With
! leaf_trim_model = 1, G is only written out.
!
! This is the bottom-layer test of SDGVM. Woodward et al. (1995, Eq. 52)
! keep LAI only as high as lets the bottom leaf layer n gain carbon over
! the year,
!
!   integral (A_n - R_n) dt > 0.
!
! SDGVM's phenology compares, at budburst, the sum over the last 360 days
! with the yearly cost of a leaf, its carbon times 1.25 for growth
! respiration, spread over its life and at least one year, as C does here
! (SDGVM's "canopy optimisation correction" of 1.5 on the cost makes its
! leaf carbon, held as 1 / (18 SLA) with SLA per gram of carbon, the
! leaf's moles of carbon, 1 / (12 SLA)). SDGVM sets the store carbon spent
! on the next spring's leaves (leaf_trim_step_model = 1 with
! l_leaf_trim_store). Departures from SDGVM:
!   - The default step is fixed, the rule of the canopy trimming of FATES
!     (step 0.03).
!   - The share f caps the canopy the phenology grows; TRIFFID's balanced
!     LAI and leaf carbon are not changed.
!   - Evergreen PFTs are judged at a winter year end.
!   - SDGVM's bottom layer is the last whole unit of LAI, and its sum is
!     reset when LAI <= 1; here it is the lowest layer of the canopy
!     scheme, added up while LAI >= lai_in_leaf_min.
!
! Reference
! ---------
! * Woodward, F. I., Smith, T. M. and Emanuel, W. R. (1995) A global land
!   primary productivity and phytogeography model. Global Biogeochemical
!   Cycles 9: 471-490.
!
! MDK, 19/12/26
!-----------------------------------------------------------------------------

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

PRIVATE
PUBLIC :: leaf_trim_alloc, leaf_trim_leaf_anet, leaf_trim_step, trim_cap,      &
          leaf_trim_cost
PUBLIC :: trim_anet_sum, trim_time_leaf, trim_time, trim_share, trim_anet_yr,  &
          trim_anet

! The states for each land point and PFT, in dumps: the year's sum of the
! bottom leaf's net photosynthesis so far (kg C m-2 leaf), the time in leaf
! so far this year (s), the time since the year started (s), the share of
! the full canopy allowed (0-1), and the last full year's sum (kg C m-2 leaf
! per year; 0 until the first year ends).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: trim_anet_sum(:,:),               &
                                             trim_time_leaf(:,:),              &
                                             trim_time(:,:), trim_share(:,:),  &
                                             trim_anet_yr(:,:)

! The bottom leaf's net photosynthesis at this time step for each land point
! and PFT (kg C m-2 leaf s-1).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: trim_anet(:,:)

! Carbon per mole of CO2 (kg mol-1).
REAL(KIND=real_jlslsm), PARAMETER :: kg_c_per_mol = 0.012

! LAI (m2 m-2) from which the canopy counts as in leaf.
REAL(KIND=real_jlslsm), PARAMETER :: lai_in_leaf_min = 0.1

! Fewest days in leaf for a year to be judged.
REAL(KIND=real_jlslsm), PARAMETER :: days_in_leaf_min = 30.0

! Fewest days in a year for it to be judged. Years between budbursts vary by
! a few weeks; the part year after a cold start is shorter.
REAL(KIND=real_jlslsm), PARAMETER :: days_year_min = 300.0

CONTAINS

!-----------------------------------------------------------------------------
! Allocate the states and the diagnostic, if not yet allocated: nothing
! added up yet, the full canopy allowed.
!-----------------------------------------------------------------------------
SUBROUTINE leaf_trim_alloc( land_pts )

USE jules_surface_types_mod, ONLY: npft

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts

IF ( ALLOCATED(trim_anet_sum) ) RETURN

ALLOCATE( trim_anet_sum(land_pts,npft), trim_time_leaf(land_pts,npft),         &
          trim_time(land_pts,npft), trim_share(land_pts,npft),                 &
          trim_anet_yr(land_pts,npft), trim_anet(land_pts,npft) )
trim_anet_sum(:,:)  = 0.0
trim_time_leaf(:,:) = 0.0
trim_time(:,:)      = 0.0
trim_share(:,:)     = 1.0
trim_anet_yr(:,:)   = 0.0
trim_anet(:,:)      = 0.0

END SUBROUTINE leaf_trim_alloc

!-----------------------------------------------------------------------------
! The net photosynthesis of one class of bottom leaves of PFT ft this time
! step, from its photosynthesis inputs per unit leaf area (as for
! stom_opt_mod), with the model's own leaf_net_photo, into trim_anet (kg C
! m-2 leaf s-1). In the dark, or with ci at or below the compensation
! point, it is -rd. 0 where the canopy is not in leaf.
!-----------------------------------------------------------------------------
SUBROUTINE leaf_trim_leaf_anet( ft, pft_photo_model, land_pts, veg_pts,        &
                                veg_index, lai, vc, je, acr, ci, kc, ko, oi,   &
                                ccp, km, pstar, rd )

USE jules_vegetation_mod, ONLY: photo_farquhar
USE stom_opt_jls_mod, ONLY: leaf_net_photo

IMPLICIT NONE

INTEGER, INTENT(IN) :: ft, pft_photo_model, land_pts, veg_pts,                 &
                       veg_index(land_pts)

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  lai(land_pts), vc(land_pts), je(land_pts), acr(land_pts), ci(land_pts),      &
  kc(land_pts), ko(land_pts), oi(land_pts), ccp(land_pts), km(land_pts),       &
  pstar(land_pts), rd(land_pts)

INTEGER :: l, m

REAL(KIND=real_jlslsm) :: a

LOGICAL :: l_dark

CALL leaf_trim_alloc( land_pts )

DO m = 1,veg_pts
  l = veg_index(m)
  trim_anet(l,ft) = 0.0

  IF ( lai(l) < lai_in_leaf_min ) CYCLE

  ! je is not set on the Collatz path, which does not use it.
  IF ( pft_photo_model == photo_farquhar ) THEN
    l_dark = je(l) <= 0.0
  ELSE
    l_dark = acr(l) <= 0.0
  END IF

  IF ( l_dark .OR. vc(l) <= 0.0 .OR. ci(l) <= ccp(l) ) THEN
    a = -rd(l)
  ELSE
    ! A leaf of the two-leaf canopy or of a layer, not a multilayer layer
    ! as a whole, so apar, fapar_lf, ipar and je_ratio are not used.
    a = leaf_net_photo( ft, pft_photo_model, .FALSE., ci(l), vc(l), kc(l),     &
                        ko(l), oi(l), ccp(l), km(l), je(l), acr(l), 0.0, 0.0,  &
                        0.0, 1.0, pstar(l), rd(l) )
  END IF

  trim_anet(l,ft) = a * kg_c_per_mol
END DO

END SUBROUTINE leaf_trim_leaf_anet

!-----------------------------------------------------------------------------
! One time step for PFT ft: add the bottom leaf's net photosynthesis to the
! year's sum, and at the year's end judge the year and start the next.
!-----------------------------------------------------------------------------
SUBROUTINE leaf_trim_step( ft, land_pts, veg_pts, veg_index, timestep, lai,    &
                           lai_bal )

USE conversions_mod, ONLY: rsec_per_day
USE datetime_utils_mod, ONLY: days_in_month, day_of_year, days_in_year
USE jules_vegetation_mod, ONLY: leaf_trim_model, leaf_trim_off,                &
                                leaf_trim_on, leaf_trim_inc,                   &
                                leaf_trim_step_model, leaf_trim_step_prop,     &
                                leaf_trim_frac, leaf_trim_when,                &
                                leaf_trim_when_pft
USE model_time_mod, ONLY: current_time
USE pftparm, ONLY: shed_fmin
USE phen_budburst_mod, ONLY: phen_sen_lat, phen_bb_on, phen_bb_day
USE time_info_mod, ONLY: l_360, l_leap

IMPLICIT NONE

INTEGER, INTENT(IN) :: ft, land_pts, veg_pts, veg_index(land_pts)

REAL(KIND=real_jlslsm), INTENT(IN) :: timestep, lai(land_pts),                 &
                                      lai_bal(land_pts)

INTEGER :: l, m, mon, doy, d_bb

LOGICAL :: l_bb, l_last_step, l_end_n, l_end_s, l_decid

REAL(KIND=real_jlslsm) :: cost, c_unit, d_lai, f_min

IF ( leaf_trim_model == leaf_trim_off ) RETURN

CALL leaf_trim_alloc( land_pts )

DO m = 1,veg_pts
  l = veg_index(m)
  trim_time(l,ft) = trim_time(l,ft) + timestep

  IF ( lai(l) >= lai_in_leaf_min ) THEN
    trim_anet_sum(l,ft)  = trim_anet_sum(l,ft) + trim_anet(l,ft) * timestep
    trim_time_leaf(l,ft) = trim_time_leaf(l,ft) + timestep
  END IF

END DO

! The year's end. With budburst it is the first step that finds budburst
! (phen_bb_day >= 0) set after the year started: phen_bb_update runs after
! this routine, so that can be the first step of the next day. Otherwise
! it is the year's last time step: the last day of December (latitudes
! >= 0) or of June (south of the equator), and the step that ends at
! midnight (current_time%time is the seconds into the day at the start of
! the step; half a second spare for rounding). Without the latitudes of
! the land points every point ends its year in December.
l_bb = phen_bb_on(ft) .AND. leaf_trim_when == leaf_trim_when_pft
mon  = current_time%month
doy  = day_of_year(current_time%year, mon, current_time%day, l_360, l_leap)
l_last_step = current_time%day == days_in_month(current_time%year, mon,        &
                                                l_360, l_leap) .AND.           &
              REAL(current_time%time) + timestep >= rsec_per_day - 0.5
l_end_n = l_last_step .AND. mon == 12
l_end_s = l_last_step .AND. mon == 6
IF ( .NOT. ( l_bb .OR. l_end_n .OR. l_end_s ) ) RETURN

c_unit = leaf_trim_c_unit( ft )
f_min  = MAX(shed_fmin(ft), 0.01)

DO m = 1,veg_pts
  l = veg_index(m)

  IF ( l_bb ) THEN
    IF ( .NOT. ALLOCATED(phen_bb_day) ) CYCLE
    IF ( phen_bb_day(l,ft) < 0.0 ) CYCLE

    ! Whole days since budburst; the year started before budburst if it is
    ! longer ago than the start of the day after budburst.
    d_bb = doy - NINT(phen_bb_day(l,ft))
    IF ( d_bb < 0 ) d_bb = d_bb + days_in_year(current_time%year - 1,          &
                                               l_360, l_leap)
    IF ( trim_time(l,ft) <= REAL(d_bb + 1) * rsec_per_day ) CYCLE
  ELSE IF ( ALLOCATED(phen_sen_lat) ) THEN
    IF ( phen_sen_lat(l) >= 0.0 .AND. .NOT. l_end_n ) CYCLE
    IF ( phen_sen_lat(l) < 0.0 .AND. .NOT. l_end_s ) CYCLE
  ELSE
    IF ( .NOT. l_end_n ) CYCLE
  END IF

  IF ( trim_time(l,ft) >= days_year_min * rsec_per_day ) THEN
    trim_anet_yr(l,ft) = trim_anet_sum(l,ft)

    ! Leaves that were out for less than 90 % of the year were all dropped
    ! and live one year.
    l_decid = trim_time_leaf(l,ft) < 0.9 * trim_time(l,ft)
    cost    = leaf_trim_cost( ft, l_decid )

    IF ( leaf_trim_model == leaf_trim_on ) THEN
      IF ( trim_time_leaf(l,ft) < days_in_leaf_min * rsec_per_day ) THEN
        ! Too little time in leaf to test the lowest leaves.
        trim_share(l,ft) = MIN(trim_share(l,ft) + leaf_trim_inc, 1.0)
      ELSE IF ( leaf_trim_step_model == leaf_trim_step_prop .AND.              &
                c_unit > 0.0 ) THEN
        d_lai = leaf_trim_frac                                                 &
                * MAX(MIN(trim_anet_sum(l,ft) - cost, cost), -cost) / c_unit
        trim_share(l,ft) = trim_share(l,ft)                                    &
                           + d_lai / MAX(lai_bal(l), lai_in_leaf_min)
        trim_share(l,ft) = MIN(MAX(trim_share(l,ft), f_min), 1.0)
      ELSE IF ( trim_anet_sum(l,ft) < cost ) THEN
        trim_share(l,ft) = MAX(trim_share(l,ft) - leaf_trim_inc, f_min)
      ELSE
        trim_share(l,ft) = MIN(trim_share(l,ft) + leaf_trim_inc, 1.0)
      END IF
    END IF
  END IF

  trim_anet_sum(l,ft)  = 0.0
  trim_time_leaf(l,ft) = 0.0
  trim_time(l,ft)      = 0.0
END DO

END SUBROUTINE leaf_trim_step

!-----------------------------------------------------------------------------
! The share of the full canopy allowed at point l for PFT n (0.01-1): 1
! unless leaf_trim_model = 2.
!-----------------------------------------------------------------------------
FUNCTION trim_cap( l, n ) RESULT( f_cap )

USE jules_vegetation_mod, ONLY: leaf_trim_model, leaf_trim_on

IMPLICIT NONE

INTEGER, INTENT(IN) :: l, n

REAL(KIND=real_jlslsm) :: f_cap

f_cap = 1.0
IF ( leaf_trim_model /= leaf_trim_on .OR. .NOT. ALLOCATED(trim_share) ) RETURN
f_cap = MAX(trim_share(l,n), 0.01)

END FUNCTION trim_cap

!-----------------------------------------------------------------------------
! What a leaf of PFT n costs a year (kg C m-2 leaf per year): its carbon
! and the growth respiration to make it, spread over its life.
!-----------------------------------------------------------------------------
FUNCTION leaf_trim_cost( n, l_decid ) RESULT( cost )

USE phen_budburst_mod, ONLY: phen_bb_on
USE pftparm, ONLY: g_leaf_0
USE time_info_mod, ONLY: l_360, l_leap

IMPLICIT NONE

INTEGER, INTENT(IN) :: n

! .TRUE.: the leaves were all dropped this year.
LOGICAL, INTENT(IN) :: l_decid

REAL(KIND=real_jlslsm) :: cost

REAL(KIND=real_jlslsm) :: days_year, life

! g_leaf_0 is the share of the leaves turned over in 360 days.
days_year = 365.0
IF ( l_leap ) days_year = 365.25
IF ( l_360 ) days_year = 360.0
life = MAX(360.0 / ( days_year * MAX(g_leaf_0(n), 1.0e-3) ), 1.0)
IF ( phen_bb_on(n) .OR. l_decid ) life = 1.0

cost = leaf_trim_c_unit( n ) / life

END FUNCTION leaf_trim_cost

!-----------------------------------------------------------------------------
! The carbon and growth respiration of a unit of leaf area of PFT n (kg C
! m-2 leaf).
!-----------------------------------------------------------------------------
FUNCTION leaf_trim_c_unit( n ) RESULT( c_unit )

USE jules_surface_mod, ONLY: cmass
USE jules_vegetation_mod, ONLY: l_trait_phys
USE pftparm, ONLY: lma, sigl, r_grow

IMPLICIT NONE

INTEGER, INTENT(IN) :: n

REAL(KIND=real_jlslsm) :: c_unit

IF ( l_trait_phys ) THEN
  c_unit = lma(n) * cmass * (1.0 + r_grow(n))
ELSE
  c_unit = sigl(n) * (1.0 + r_grow(n))
END IF

END FUNCTION leaf_trim_c_unit

END MODULE leaf_trim_mod
