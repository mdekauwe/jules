! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************

! Leaf shedding: the canopy caps of the leaf turnover options.
!
! Each option caps the phenological state (LAI over the balanced LAI) that
! phenol allows; leaves above the cap are shed at the phenological leaf-drop
! rate and go to litter, and the canopy regrows when the cap rises. The
! options, each off by default:
!
!   l_phen_psi           drought: the predawn (root-zone) water potential
!                        below the turgor loss point for days in a row (Xu
!                        et al. 2016)
!   l_phen_fuse          leaves as hydraulic fuses: the canopy falls with
!                        the plant's daily water status (Wolfe et al. 2016)
!   l_phen_heat          leaf heat damage, the thermal load of Arnold et al.
!                        (2025); l_heat_acclim lets its thresholds follow
!                        the growth temperature
!   nsc_damage_response  1 (Trugman): the canopy follows the share of the
!                        sapwood's conductance that still works (Trugman
!                        et al. 2018)
!   leaf_trim_model      2: the canopy is trimmed once a year where its
!                        lowest leaves do not pay for themselves (SDGVM;
!                        leaf_trim_mod)
!
! The trimming cap joins the drought caps. The regrowth of leaves shed by
! the drought, trimming and heat caps is paid from the TRIFFID store
! (phen_shed_debt holds the share still owed); the regrowth under the damage
! cap is free, as the canopy recovers with the wood.
! leaf_shed_combine sets how the heat cap joins the others. TRIFFID's own
! drought and cold turnover (dgl_dm, fsmc_of, dgl_dt, tleaf_of in leaf_lit)
! acts on the turnover rate instead and stays there.
!
! The daily updates are called from sf_stom every time step; phenol calls
! leaf_shed_caps. The states are in dumps.
!
! How the pieces fit together:
!
!   sf_stom (every step)  -> phen_psi_update     updates phen_fbleaf  (S2)
!                         -> phen_fuse_update    updates shed_f_psi   (S3)
!                         -> heat_damage_update  updates heat_dam_pft and
!                                                heat_live           (S5)
!   phenol (TRIFFID step) -> leaf_shed_caps      turns the states into a
!                                                cap on phen, sheds above
!                                                it and books the debt
!                         -> leaf_shed_heat_fall  takes the fallen leaves
!                                                off heat_live
!   triffid_nsc_mod       -> leaf_shed_climate_cap  the climate's cap for
!                                                the pipe-model target
!
! Every cap is a share of the full canopy (0-1, 1 = no cap). Each is kept
! at shed_fmin or more (a PFT parameter, the same for every cap), and at
! 0.01 or more, the floor of phenol's leaf drop, so the canopy never falls
! to zero and can always regrow. phenol's drought leaf drop (dgl_dm,
! fsmc_of) also stops at shed_fmin; its cold leaf drop does not, so
! deciduous PFTs still lose all their leaves in autumn. leaf_lit counts the
! time steps of cold leaf drop for phenol (shed_cold_steps).
!
! References
!
!   Arnold, P. A. et al. (2025) A framework for modelling thermal load
!     sensitivity across life. Global Change Biology 31: e70315.
!     doi:10.1111/gcb.70315
!   Schoolfield, R. M., Sharpe, P. J. H. and Magnuson, C. E. (1981)
!     Non-linear regression of biological temperature-dependent rate
!     models based on absolute reaction-rate theory. Journal of
!     Theoretical Biology 88: 719-731.
!   Trugman, A. T. et al. (2018) Tree carbon allocation explains forest
!     drought-kill and recovery patterns. Ecology Letters 21: 1552-1560.
!   Wolfe, B. T., Sperry, J. S. and Kursar, T. A. (2016) Does leaf shedding
!     protect stems from cavitation during seasonal droughts? A test of
!     the hydraulic fuse hypothesis. New Phytologist 212: 1007-1018.
!   Xu, X., Medvigy, D., Powers, J. S., Becknell, J. M. and Guan, K. (2016)
!     Diversity in plant hydraulic traits explains seasonal and
!     inter-annual variations of vegetation dynamics in seasonally dry
!     tropical forests. New Phytologist 212: 80-95.
!
! MDK, 19/12/26

MODULE leaf_shed_mod

USE um_types, ONLY: real_jlslsm
USE leaf_trim_mod, ONLY: trim_cap

IMPLICIT NONE

! Only the routines phenol, sf_stom and the store need, and the states
! the dumps and the output need, are public; drought_cap, heat_cap,
! repair_rate and root_zone_frozen are helpers used only here.
PRIVATE
PUBLIC :: leaf_shed_alloc, leaf_shed_caps, leaf_shed_climate_cap,             &
          leaf_shed_heat_fall, leaf_shed_season_end, phen_psi_update,         &
          phen_fuse_update, heat_damage_update
PUBLIC :: phen_nlow, phen_nhigh, phen_fbleaf, shed_f_psi, shed_nup,           &
          shed_psi_pd, shed_psi_md, shed_psi_plant, heat_dam_pft, heat_live,  &
          phen_shed_debt, phen_max_pft, phen_regrow_c, shed_cold_steps

! All the states are (land points, PFTs), allocated by leaf_shed_alloc on
! first use (phenol calls it every time, the updates and the dump reading
! when needed). With every option off they stay at their starting values.

! Drought (l_phen_psi), in dumps: consecutive dry and wet days, and the
! leaf biomass factor (0-1, the share of the full canopy allowed).
! The day counts are REAL so they go through the dumps like the other
! states.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_nlow(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_nhigh(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_fbleaf(:,:)

! Fuse (l_phen_fuse), in dumps: the share of the full canopy allowed (0-1),
! days in a row on which the day's share was above it, and the day so far's
! highest root-zone psi and lowest leaf psi (Pa; -1e30 and 1e30 = none yet).
! The two running extremes are dumped so a run restarted mid-day carries
! on with the same day.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: shed_f_psi(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: shed_nup(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: shed_psi_pd(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: shed_psi_md(:,:)

! Fuse diagnostic: the last day's plant water status (MPa; 0 = not yet).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: shed_psi_plant(:,:)

! Heat (l_phen_heat), in dumps: the canopy's accumulated heat damage, as a
! dose (>= 0): 1 is the dose at which half the leaf area is lost; and the
! share of the canopy present that is alive (0-1), the rest being leaves
! killed by heat that have still to drop.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: heat_dam_pft(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: heat_live(:,:)

! Share of the full canopy shed by the drought and heat caps and not yet
! regrown (0-1); its regrowth is paid from the store. In dumps.
! phenol adds to it when it sheds below the free (damage) cap and takes
! from it as the canopy regrows; it never exceeds 1 - phen.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_shed_debt(:,:)

! Diagnostics of the last phenology call: the cap all options together put
! on the phenological state (0-1; 1 = no cap), and the leaf carbon of the
! regrowth charged to the store (kg C m-2 per 360 days).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_max_pft(:,:)
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: phen_regrow_c(:,:)

! Time steps since the last phenology call on which leaf_lit applied the
! cold leaf drop (dgl_dt, tleaf_of); phenol reads it and sets it back to 0.
! Not in dumps: with phenol_period = 1 a dump is written between two
! phenology calls, when it is 0.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: shed_cold_steps(:,:)

! A share of dead leaves below this is left on the tree: it keeps rounding in
! single precision from holding back the canopy's regrowth.
REAL(KIND=real_jlslsm), PARAMETER :: dead_tol = 1.0e-5

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='LEAF_SHED_MOD'

CONTAINS

! ---------------------------------------------------------------------
! Allocate the shedding states (full canopy, nothing owed, no damage) if
! they are not yet allocated.
!
! It is safe to call every time step: it returns at once after the first
! call. Values read from a dump overwrite these starting values.
! ---------------------------------------------------------------------
SUBROUTINE leaf_shed_alloc( n_land_pts )

USE jules_surface_types_mod, ONLY: npft

INTEGER, INTENT(IN) :: n_land_pts

! All the states are allocated together, so one of them tells.
IF (ALLOCATED(phen_fbleaf)) RETURN

ALLOCATE(phen_nlow(n_land_pts, npft), phen_nhigh(n_land_pts, npft),           &
         phen_fbleaf(n_land_pts, npft))
ALLOCATE(shed_f_psi(n_land_pts, npft), shed_nup(n_land_pts, npft),            &
         shed_psi_pd(n_land_pts, npft), shed_psi_md(n_land_pts, npft),        &
         shed_psi_plant(n_land_pts, npft))
ALLOCATE(heat_dam_pft(n_land_pts, npft), heat_live(n_land_pts, npft),         &
         phen_shed_debt(n_land_pts, npft))
ALLOCATE(phen_max_pft(n_land_pts, npft), phen_regrow_c(n_land_pts, npft))
ALLOCATE(shed_cold_steps(n_land_pts, npft))

! Start with no dry or wet days counted, the full canopy allowed (1), the
! day's psi extremes empty (the sentinels -1e30 and 1e30, so the first
! step of the day replaces them), no heat damage, all leaves alive and
! nothing owed.
phen_nlow(:,:)      = 0.0
phen_nhigh(:,:)     = 0.0
phen_fbleaf(:,:)    = 1.0
shed_f_psi(:,:)     = 1.0
shed_nup(:,:)       = 0.0
shed_psi_pd(:,:)    = -1.0e30
shed_psi_md(:,:)    = 1.0e30
shed_psi_plant(:,:) = 0.0
heat_dam_pft(:,:)   = 0.0
heat_live(:,:)      = 1.0
phen_shed_debt(:,:) = 0.0
phen_max_pft(:,:)   = 1.0
phen_regrow_c(:,:)  = 0.0
shed_cold_steps(:,:) = 0.0

END SUBROUTINE leaf_shed_alloc

! ---------------------------------------------------------------------
! The caps on the phenological state of PFT n, for phenol.
!
! phen_max_free is the cap whose regrowth is free (the damage cap,
! nsc_damage_response = 1); phen_max adds the caps whose regrowth the store
! pays for (drought, the trim of leaf_trim_mod, and heat):
!
!   phen_max = MIN(free, drought, trim, heat),
!
! where leaf_shed_combine sets which canopy the heat acts on (heat_cap).
! Each cap is at least shed_fmin and 0.01. lai_sap_cap is the canopy the
! damage cap allows (m2 m-2; < 0 = no cap), for output. No damage cap in
! spin-up or before the sapwood rings are set.
!
! phenol uses the two caps to split what it sheds: leaves shed down to
! phen_max_free were lost to damage and regrow free; leaves shed below it
! were lost to drought, the trim or heat and go to phen_shed_debt.
! ---------------------------------------------------------------------
SUBROUTINE leaf_shed_caps( land_pts, veg_pts, veg_index, n, lai_bal, phen,    &
                           phen_max, phen_max_free, lai_sap_cap )

USE jules_vegetation_mod, ONLY: nsc_damage_response, nsc_damage_trugman
USE xylem_impairment_memory_mod, ONLY: ximpair_ring_working
USE model_time_mod, ONLY: is_spinup
USE pftparm, ONLY: shed_fmin

INTEGER, INTENT(IN) ::                                                         &
  ! Total number of land points.
  land_pts,                                                                    &
  ! Number of vegetated points.
  veg_pts,                                                                     &
  ! Index of vegetated points on the land grid.
  veg_index(land_pts),                                                         &
  ! Plant functional type.
  n

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! Balanced growth LAI.
  lai_bal(land_pts),                                                           &
  ! Phenological state.
  phen(land_pts)

REAL(KIND=real_jlslsm), INTENT(OUT) ::                                         &
  ! Largest phenological state all the caps allow.
  phen_max(land_pts),                                                          &
  ! The same from the free cap only.
  phen_max_free(land_pts),                                                     &
  ! Canopy the damage cap allows (m2 m-2; < 0 = no cap).
  lai_sap_cap(land_pts)

INTEGER :: j, l

! Working share of the sapwood's conductance (< 0 = not set), and the
! damage and drought caps together.
REAL(KIND=real_jlslsm) :: f_work, f_water

! No cap anywhere until an option sets one, including at land points that
! are not vegetated (not in veg_index).
phen_max(:)      = 1.0
phen_max_free(:) = 1.0
lai_sap_cap(:)   = -1.0

DO j = 1,veg_pts
  l = veg_index(j)

  ! The damage cap: the canopy follows the share of the sapwood's
  ! conductance that still works (the Trugman response; Trugman et al.
  ! 2018).
  ! In spin-up the xylem damage is held, so the cap is left off; before
  ! the first ring year ends ximpair_ring_working is < 0 and there is no
  ! cap either.
  IF (nsc_damage_response == nsc_damage_trugman .AND. .NOT. is_spinup) THEN
    f_work = ximpair_ring_working(l, n)
    IF (f_work >= 0.0) THEN
      phen_max_free(l) = MAX(f_work, shed_fmin(n), 0.01)
      lai_sap_cap(l)   = MAX(f_work, shed_fmin(n)) * lai_bal(l)
    END IF
  END IF

  ! The paid caps (drought, trimming, heat; 1 where off), joined with the
  ! damage cap.
  f_water     = MIN(phen_max_free(l), drought_cap(l, n), trim_cap(l, n))
  phen_max(l) = MIN(f_water, heat_cap(l, n, phen(l), f_water))

  ! Keep the joint cap for output (allocated by leaf_shed_alloc, which
  ! phenol calls first).
  IF (ALLOCATED(phen_max_pft)) phen_max_pft(l,n) = phen_max(l)
END DO

END SUBROUTINE leaf_shed_caps

! ---------------------------------------------------------------------
! The share of the full canopy the climate allows at point l for PFT n:
! the drought, trimming and heat caps together (as in leaf_shed_caps),
! without the damage cap; 1 with no option on. The store uses it for the
! leaf area the sapwood serves, so leaves shed for damage do not lower that
! target.
!
! (Were the damage cap included, damage would shed leaves, the smaller
! canopy would lower the sapwood target, and the damage would then look
! smaller than it is.)
! ---------------------------------------------------------------------
FUNCTION leaf_shed_climate_cap( l, n ) RESULT( f_cap )

INTEGER, INTENT(IN) :: l, n

REAL(KIND=real_jlslsm) :: f_cap

REAL(KIND=real_jlslsm) :: f_dry

! As in leaf_shed_caps, for a full canopy and with the damage cap set to 1.
f_dry = MIN(drought_cap( l, n ), trim_cap( l, n ))
f_cap = MIN(f_dry, heat_cap( l, n, 1.0_real_jlslsm, f_dry ))

END FUNCTION leaf_shed_climate_cap

! ---------------------------------------------------------------------
! The heat cap of PFT n at point l: the share of the full canopy left once
! the leaves killed by heat have dropped.
!
!   cap = base * heat_live,
!
! with heat_live the share of the canopy present that is alive
! (heat_damage_update) and base the canopy the heat acts on, set by
! leaf_shed_combine:
!
!   0: base = phen                 leaves shed for drought or xylem damage
!                                  are the dead ones first;
!   1: base = MIN(phen, f_water)   heat takes its share of the canopy the
!                                  other caps leave.
!
! The heat acts on the leaves present, so a hot day takes the same share of
! a full and of a thin canopy, and hot days in a row add up. The cap is at
! least shed_fmin (of a canopy above it) and 0.01; 1 with the option
! off or no dead leaves.
! ---------------------------------------------------------------------
FUNCTION heat_cap( l, n, phen, f_water ) RESULT( f_cap )

USE jules_vegetation_mod, ONLY: l_phen_heat, leaf_shed_combine
USE pftparm, ONLY: is_set, ctmax_1h, shed_fmin

INTEGER, INTENT(IN) :: l, n

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! Phenological state.
  phen,                                                                        &
  ! The smaller of the damage and drought caps (0-1).
  f_water

REAL(KIND=real_jlslsm) :: f_cap

! Canopy the heat acts on (share of the full canopy).
REAL(KIND=real_jlslsm) :: base

f_cap = 1.0
IF (.NOT. l_phen_heat .OR. .NOT. ALLOCATED(heat_live)) RETURN
IF (.NOT. is_set(ctmax_1h(n))) RETURN
IF (heat_live(l,n) >= 1.0 - dead_tol) RETURN

base = phen
IF (leaf_shed_combine == 1) base = MIN(phen, f_water)

f_cap = MAX(base * heat_live(l,n), MIN(shed_fmin(n), base), 0.01)

END FUNCTION heat_cap

! ---------------------------------------------------------------------
! Bring the heat states of PFT n at point l up to date with the change in
! the canopy from phen_old to phen_new. Called by phenol once the canopy is
! updated. phen_max_free is the damage cap of this call.
!
! Canopy fallen: the dead leaves take days to drop where there are more than
! the daily leaf drop (g_grow), so the share still alive is reset to keep
! the heat cap where it was,
!
!   heat_live = cap / base,
!
! which is 1 (no dead leaves left) when the canopy reaches the cap.
!
! Canopy grown: the new leaves have had no heat, so the damage is shared
! out over the larger canopy.
! ---------------------------------------------------------------------
SUBROUTINE leaf_shed_heat_fall( l, n, phen_max_free, phen_old, phen_new )

USE jules_vegetation_mod, ONLY: l_phen_heat, leaf_shed_combine
USE pftparm, ONLY: is_set, ctmax_1h

INTEGER, INTENT(IN) :: l, n

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! The damage cap of this call (0-1).
  phen_max_free,                                                               &
  ! Phenological state before and after this call.
  phen_old, phen_new

! Damage and drought caps together, the heat cap, and the canopy the heat
! acts on (shares of the full canopy).
REAL(KIND=real_jlslsm) :: f_water, f_heat, base

IF (.NOT. l_phen_heat .OR. .NOT. ALLOCATED(heat_live)) RETURN
IF (.NOT. is_set(ctmax_1h(n))) RETURN

IF (phen_new > phen_old) THEN
  heat_dam_pft(l,n) = heat_dam_pft(l,n) * phen_old / phen_new
  RETURN
END IF

! No dead leaves to drop.
IF (heat_live(l,n) >= 1.0 - dead_tol) RETURN

f_water = MIN(phen_max_free, drought_cap(l, n))
f_heat  = heat_cap( l, n, phen_old, f_water )

base = phen_new
IF (leaf_shed_combine == 1) base = MIN(phen_new, f_water)

heat_live(l,n) = MIN(f_heat / base, 1.0)

END SUBROUTINE leaf_shed_heat_fall

! ---------------------------------------------------------------------
! End of the leaf season at point l for PFT n: the seasonal leaf drop has
! taken the canopy to its floor, so the next canopy is all new leaves. It
! starts with no heat damage and with no regrowth owed to the store: the
! leaves shed earlier in the season would have fallen by now anyway.
! ---------------------------------------------------------------------
SUBROUTINE leaf_shed_season_end( l, n )

INTEGER, INTENT(IN) :: l, n

IF (.NOT. ALLOCATED(heat_dam_pft)) RETURN

heat_dam_pft(l,n)   = 0.0
heat_live(l,n)      = 1.0
phen_shed_debt(l,n) = 0.0

END SUBROUTINE leaf_shed_season_end

! ---------------------------------------------------------------------
! The drought cap (the smaller of l_phen_psi and l_phen_fuse) at point l for
! PFT n, at least 0.01; 1 where the options are off.
!
! An option counts only when both its switch is on and its main PFT
! parameter is set (phen_psi_tlp, shed_la50), so in a run with several PFTs
! it can act on some PFTs and not others.
! ---------------------------------------------------------------------
FUNCTION drought_cap( l, n ) RESULT( f_dry )

USE jules_vegetation_mod, ONLY: l_phen_psi, l_phen_fuse
USE pftparm, ONLY: is_set, phen_psi_tlp, shed_la50

INTEGER, INTENT(IN) :: l, n

REAL(KIND=real_jlslsm) :: f_dry

f_dry = 1.0
! The states are not there yet (no update has run): no cap.
IF (.NOT. ALLOCATED(phen_fbleaf)) RETURN

! Both drought options can be on at once; the tighter one wins.
IF (l_phen_psi .AND. is_set(phen_psi_tlp(n)))                                 &
  f_dry = MIN(f_dry, MAX(phen_fbleaf(l,n), 0.01))
IF (l_phen_fuse .AND. is_set(shed_la50(n)))                                   &
  f_dry = MIN(f_dry, MAX(shed_f_psi(l,n), 0.01))

END FUNCTION drought_cap

! ---------------------------------------------------------------------
! Drought (l_phen_psi; Xu et al. 2016, Notes S1 Eqn S7), so a
! droughted plant loses water through less leaf area. Called from sf_stom
! every time step for PFT ft; acts at the day's last time step for PFTs
! with phen_psi_tlp set.
!
! The root-zone water potential (MPa), a soil value and so the predawn
! water potential, is compared with the turgor loss point phen_psi_tlp
! (MPa, negative). A day below phen_psi_tlp is dry, and a day above
! 0.5 * phen_psi_tlp is wet; each count of days in a row goes back to 0 when
! the run breaks. After phen_ndays dry days in a row, the leaf biomass
! factor phen_fbleaf falls by phen_dfbleaf a day; after phen_ndays wet days
! in a row it rises by phen_dfbleaf a day. It stays between shed_fmin and
! 1.
!
! A day whose root zone is frozen at that step (frozen share of its soil
! water above ximpair_frozen_frac, as for the xylem impairment) changes
! neither count: JULES sets the soil water potential from the unfrozen
! water, so frozen soil would read as drought.
!
! Days between 0.5 * phen_psi_tlp and phen_psi_tlp are neither dry nor wet:
! they break both runs, so the canopy holds where it is. Once a run has
! reached phen_ndays, every further day of it moves phen_fbleaf again, so
! a long drought keeps shedding down to shed_fmin.
! ---------------------------------------------------------------------
SUBROUTINE phen_psi_update( land_pts, veg_pts, veg_index, ft, timestep,        &
                            psi_rz )

USE model_time_mod, ONLY: current_time
USE pftparm, ONLY: is_set, phen_psi_tlp, phen_dfbleaf, phen_ndays,            &
                   shed_fmin

USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

INTEGER, INTENT(IN) ::                                                         &
  ! Total number of land points.
  land_pts,                                                                    &
  ! Number of points of this PFT.
  veg_pts,                                                                     &
  ! Land points of this PFT.
  veg_index(land_pts),                                                         &
  ! Plant functional type.
  ft

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! Model time step (s).
  timestep,                                                                    &
  ! Root-zone water potential (Pa).
  psi_rz(land_pts)

INTEGER :: j, l

! The day's root-zone (predawn) water potential (MPa).
REAL(KIND=real_jlslsm) :: psi_d

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle
CHARACTER(LEN=*), PARAMETER :: RoutineName='PHEN_PSI_UPDATE'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Only at the day's last time step, for PFTs with phen_psi_tlp set.
! current_time%time is the seconds into the day at the start of this
! step, so the step that ends at midnight passes (half a second spare for
! rounding). This works for any time step that divides the day.
IF (.NOT. is_set(phen_psi_tlp(ft)) .OR.                                        &
    REAL(current_time%time) + timestep < 86400.0 - 0.5) THEN
  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
  RETURN
END IF
CALL leaf_shed_alloc( land_pts )

DO j = 1,veg_pts
  l = veg_index(j)
  ! A frozen root zone leaves both counts as they are.
  IF (root_zone_frozen(l)) CYCLE
  ! Pa to MPa, the units of phen_psi_tlp.
  psi_d = 1.0e-6 * psi_rz(l)

  ! Count the dry and wet days in a row; a day that is not dry (or not
  ! wet) starts that count again.
  IF (psi_d < phen_psi_tlp(ft)) THEN
    phen_nlow(l,ft) = phen_nlow(l,ft) + 1.0
  ELSE
    phen_nlow(l,ft) = 0.0
  END IF
  IF (psi_d > 0.5 * phen_psi_tlp(ft)) THEN
    phen_nhigh(l,ft) = phen_nhigh(l,ft) + 1.0
  ELSE
    phen_nhigh(l,ft) = 0.0
  END IF

  ! Shed or regrow a step once a run is long enough. A day cannot be both
  ! dry and wet, so at most one of the two counts is above 0.
  IF (phen_nlow(l,ft) >= phen_ndays(ft)) THEN
    phen_fbleaf(l,ft) = phen_fbleaf(l,ft) - phen_dfbleaf(ft)
  ELSE IF (phen_nhigh(l,ft) >= phen_ndays(ft)) THEN
    phen_fbleaf(l,ft) = phen_fbleaf(l,ft) + phen_dfbleaf(ft)
  END IF
  phen_fbleaf(l,ft) = MIN(MAX(phen_fbleaf(l,ft), shed_fmin(ft)), 1.0)
END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

END SUBROUTINE phen_psi_update

! ---------------------------------------------------------------------
! Leaves as hydraulic fuses (l_phen_fuse; Wolfe et al. 2016). Called from
! sf_stom every time step for PFT ft; does nothing unless shed_la50 is set.
!
! Through the day it keeps the highest root-zone psi (the predawn value)
! and the lowest leaf psi (midday). At the day's last time step the plant
! water status is their mean,
!
!   psi_plant = 0.5 * (psi_predawn + psi_midday)   (MPa),
!
! as Wolfe et al. took the mean of predawn and midday leaf psi. The share
! of the full canopy for the day falls linearly with it, at 0.5 at
! shed_la50 (their LA50):
!
!   f_day = 0.5 + (psi_plant - shed_la50) / shed_la_width,
!
! held between shed_fmin and 1. The allowed share shed_f_psi drops to f_day
! at once, and rises to it only after phen_ndays days in a row with f_day
! above it, so one wet day does not refill the canopy. Steps with a frozen
! root zone are left out (as in phen_psi_update), and a day with none left
! changes nothing. Leaf psi of 0 (a step without a leaf water potential)
! is not used; the midday value is then the predawn value.
!
! shed_la_width is the psi range (MPa) over which f_day goes from 0 to 1,
! so f_day is 1 at shed_la50 + 0.5 * shed_la_width and 0 at
! shed_la50 - 0.5 * shed_la_width. Shedding acts fast and regrowth slowly,
! as leaves are lost in days but take weeks to grow.
! ---------------------------------------------------------------------
SUBROUTINE phen_fuse_update( land_pts, veg_pts, veg_index, ft, timestep,       &
                             psi_rz, psi_leaf )

USE model_time_mod, ONLY: current_time
USE pftparm, ONLY: is_set, shed_la50, shed_la_width, shed_fmin, phen_ndays

USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

INTEGER, INTENT(IN) ::                                                         &
  ! Total number of land points.
  land_pts,                                                                    &
  ! Number of points of this PFT.
  veg_pts,                                                                     &
  ! Land points of this PFT.
  veg_index(land_pts),                                                         &
  ! Plant functional type.
  ft

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! Model time step (s).
  timestep,                                                                    &
  ! Root-zone water potential (Pa).
  psi_rz(land_pts),                                                            &
  ! Leaf water potential (Pa).
  psi_leaf(land_pts)

INTEGER :: j, l

! Predawn and midday values and the plant water status (MPa).
REAL(KIND=real_jlslsm) :: psi_pd, psi_md, psi_p

! The day's share of the full canopy (0-1).
REAL(KIND=real_jlslsm) :: f_day

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle
CHARACTER(LEN=*), PARAMETER :: RoutineName='PHEN_FUSE_UPDATE'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

IF (.NOT. is_set(shed_la50(ft))) THEN
  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
  RETURN
END IF
CALL leaf_shed_alloc( land_pts )

! Every step: keep the day's wettest root zone (predawn) and driest leaf
! (midday) so far, in Pa. Leaf psi is negative whenever it has been
! solved; 0 means no value this step.
DO j = 1,veg_pts
  l = veg_index(j)
  IF (.NOT. root_zone_frozen(l)) THEN
    shed_psi_pd(l,ft) = MAX(shed_psi_pd(l,ft), psi_rz(l))
    IF (psi_leaf(l) < 0.0) shed_psi_md(l,ft) = MIN(shed_psi_md(l,ft),         &
                                                   psi_leaf(l))
  END IF
END DO

! The day's update at its last time step (as in phen_psi_update).
IF (REAL(current_time%time) + timestep < 86400.0 - 0.5) THEN
  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
  RETURN
END IF

DO j = 1,veg_pts
  l = veg_index(j)
  ! Still at its sentinel: every step of the day was frozen, so skip it.
  IF (shed_psi_pd(l,ft) > -1.0e29) THEN
    ! Pa to MPa. The midday value cannot be wetter than predawn; with no
    ! leaf psi all day it is taken as the predawn value.
    psi_pd = 1.0e-6 * shed_psi_pd(l,ft)
    psi_md = psi_pd
    IF (shed_psi_md(l,ft) < 1.0e29)                                            &
      psi_md = MIN(1.0e-6 * shed_psi_md(l,ft), psi_pd)
    psi_p  = 0.5 * (psi_pd + psi_md)
    shed_psi_plant(l,ft) = psi_p

    ! The day's canopy share, linear in psi_plant.
    f_day = 0.5 + (psi_p - shed_la50(ft)) / shed_la_width(ft)
    f_day = MIN(MAX(f_day, shed_fmin(ft)), 1.0)

    ! Drier than the allowed share: drop to it now and restart the count.
    ! Wetter: count the day, and rise to it after phen_ndays such days (to
    ! that day's value, not the highest of the run), then start the count
    ! again, so each rise needs its own run of wetter days. The same: the
    ! run is broken.
    IF (f_day < shed_f_psi(l,ft)) THEN
      shed_f_psi(l,ft) = f_day
      shed_nup(l,ft)   = 0.0
    ELSE IF (f_day > shed_f_psi(l,ft)) THEN
      shed_nup(l,ft) = shed_nup(l,ft) + 1.0
      IF (shed_nup(l,ft) >= phen_ndays(ft)) THEN
        shed_f_psi(l,ft) = f_day
        shed_nup(l,ft)   = 0.0
      END IF
    ELSE
      shed_nup(l,ft) = 0.0
    END IF
  END IF
  ! Empty the day's extremes for the next day.
  shed_psi_pd(l,ft) = -1.0e30
  shed_psi_md(l,ft) = 1.0e30
END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

END SUBROUTINE phen_fuse_update

! ---------------------------------------------------------------------
! Leaf heat damage (l_phen_heat) of PFT ft over one time step, after the
! thermal load sensitivity framework of Arnold et al. (2025). Called from
! sf_stom every time step; does nothing for a PFT without ctmax_1h set.
!
! Damage accrues above tcrit_heat at the reciprocal of the time to reach
! a damage of 1 (half the leaf area lost), from the thermal death time curve
!
!   log10(t_h) = (ctmax_1h - T) / z_tdt   (t_h in hours, T in degC),
!
! so t_h = 1 h at T = ctmax_1h and ten times longer for each z_tdt degrees
! cooler. Repair follows a Sharpe-Schoolfield Arrhenius function of
! temperature (repair_rate), slowed as the damage builds. The damage is
! then diluted by the leaf turnover g_leaf_0 (new leaves are undamaged).
! The temperature is chosen by heat_phen_temp.
!
! With l_heat_acclim, ctmax_1h and tcrit_heat both move with the growth
! temperature T_G (a running mean of the air temperature),
!
!   shift = heat_acclim_slope * (T_G - heat_acclim_tref),
!
! with heat_acclim_tref the growth temperature they were measured at.
!
! The damage is a dose: each step adds timestep / t_h of it, so a leaf held
! at ctmax_1h reaches 1 in an hour. A canopy that has had the dose D has
! lost the share of its leaf area
!
!   lost = D**heat_loss_slope / (1 + D**heat_loss_slope),
!
! half at D = 1, the loss at which ctmax_1h and z_tdt are measured (T50).
! When the dose rises from D1 to D2, the leaves alive at D1 fall by the
! factor
!
!   (1 + D1**heat_loss_slope) / (1 + D2**heat_loss_slope).
!
! The canopy drops the share shed_heat_sens of the leaves killed: heat_live
! falls by that much, and phenol sheds the rest of the canopy (heat_cap).
! The leaves left keep their dose, so hot days in a row add up.
! ---------------------------------------------------------------------
SUBROUTINE heat_damage_update( land_pts, veg_pts, veg_index, ft, timestep,     &
                               tstar, t_can, t_leaf_sun, t_growth )

USE pftparm, ONLY: is_set, g_leaf_0, ctmax_1h, z_tdt, tcrit_heat, krep_ref,    &
                   krep_dec, krep_t_hi, heat_loss_slope, shed_heat_sens,       &
                   heat_acclim_slope, heat_acclim_tref
USE jules_vegetation_mod, ONLY: heat_phen_temp, heat_temp_tstar,               &
                                heat_temp_sun, l_heat_acclim
USE conversions_mod, ONLY: zerodegc, rsec_per_hour

USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

INTEGER, INTENT(IN) ::                                                         &
  ! Total number of land points.
  land_pts,                                                                    &
  ! Number of points of this PFT.
  veg_pts,                                                                     &
  ! Land points of this PFT.
  veg_index(land_pts),                                                         &
  ! Plant functional type.
  ft

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! Model time step (s).
  timestep,                                                                    &
  ! Surface temperature (K).
  tstar(land_pts),                                                             &
  ! Canopy leaf temperature (K).
  t_can(land_pts),                                                             &
  ! Sunlit leaf temperature (K).
  t_leaf_sun(land_pts),                                                        &
  ! Growth temperature (K; < 0 = not yet set). Used with l_heat_acclim only;
  ! without an acclimation option the array is not full size.
  t_growth(:)

INTEGER :: j, l

! Temperature driving the damage (K, degC).
REAL(KIND=real_jlslsm) :: t_dam, tc

! Acclimation of the heat thresholds (degC).
REAL(KIND=real_jlslsm) :: shift

! Damage added and repaired this step, and the damage with this step's
! addition (dose).
REAL(KIND=real_jlslsm) :: d_dam, d_rep, dam_new

! 1 + damage**heat_loss_slope, the inverse of the share not lost, before and
! after this step's damage.
REAL(KIND=real_jlslsm) :: inv_old, inv_new

! Fraction of the damage cleared by turnover this step.
REAL(KIND=real_jlslsm) :: f_clear

! Largest damage kept (dose; nearly all the leaves are lost well before it,
! and its power stays within single precision).
REAL(KIND=real_jlslsm), PARAMETER :: dam_max = 100.0

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle
CHARACTER(LEN=*), PARAMETER :: RoutineName='HEAT_DAMAGE_UPDATE'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

IF (.NOT. is_set(ctmax_1h(ft))) THEN
  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
  RETURN
END IF
CALL leaf_shed_alloc( land_pts )

DO j = 1,veg_pts
  l = veg_index(j)

  ! The leaf temperature that drives the damage: the surface (tstar), the
  ! sunlit leaves (two-leaf canopy) or, by default, the canopy leaves.
  IF (heat_phen_temp == heat_temp_tstar) THEN
    t_dam = tstar(l)
  ELSE IF (heat_phen_temp == heat_temp_sun) THEN
    t_dam = t_leaf_sun(l)
  ELSE
    t_dam = t_can(l)
  END IF
  ! A leaf temperature below 150 K was never solved (a configuration
  ! without leaf temperatures leaves it at 0): use the surface
  ! temperature, as sf_stom does.
  IF (t_dam < 150.0) t_dam = tstar(l)
  tc = t_dam - zerodegc

  ! The shift of the thresholds with the growth temperature.
  shift = 0.0
  IF (l_heat_acclim) THEN
    IF (t_growth(l) > 0.0)                                                     &
      shift = heat_acclim_slope(ft)                                            &
              * (t_growth(l) - zerodegc - heat_acclim_tref(ft))
  END IF

  ! Damage this step: the step's length (h) over the time to the
  ! threshold at this temperature, t_h = 10**((ctmax_1h - T) / z_tdt).
  ! None below tcrit_heat.
  d_dam = 0.0
  IF (tc > tcrit_heat(ft) + shift)                                             &
    d_dam = (timestep / rsec_per_hour)                                         &
            / 10.0**((ctmax_1h(ft) + shift - tc) / z_tdt(ft))

  ! No damage held and none added (most steps): nothing to repair or
  ! clear, so skip the repair rate's exponentials.
  IF (heat_dam_pft(l,ft) <= 0.0 .AND. d_dam <= 0.0) CYCLE

  ! The leaves killed by this step's damage.
  inv_old = 1.0 + heat_dam_pft(l,ft)**heat_loss_slope(ft)
  dam_new = MIN(heat_dam_pft(l,ft) + d_dam, dam_max)

  IF (d_dam > 0.0) THEN
    inv_new = 1.0 + dam_new**heat_loss_slope(ft)
    heat_live(l,ft) = heat_live(l,ft)                                          &
                      * (1.0 - shed_heat_sens(ft) * (1.0 - inv_old / inv_new))
  END IF

  ! Repair this step. repair_rate is in % of a damage of 1 per minute:
  ! 0.01 turns % into a fraction, timestep / 60 the step into minutes.
  d_rep = 0.01 * (timestep / 60.0)                                             &
          * repair_rate(t_dam, krep_ref(ft), krep_dec(ft), krep_t_hi(ft),      &
                        100.0 / inv_old)

  heat_dam_pft(l,ft) = MAX(0.0, dam_new - d_rep)

  ! Clear part of the damage: the share of the leaves replaced by the
  ! background turnover this step (g_leaf_0 is per 360 days).
  f_clear = g_leaf_0(ft) * timestep / (360.0 * 86400.0)
  heat_dam_pft(l,ft) = heat_dam_pft(l,ft) * (1.0 - MIN(f_clear, 1.0))
END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

END SUBROUTINE heat_damage_update

! ---------------------------------------------------------------------
! Repair rate (% of a damage of 1 per minute) as a function of
! temperature: the Sharpe-Schoolfield Arrhenius model (Schoolfield et al.
! 1981) scaled by the repair rate coefficient k_ref, as in Arnold et al.
! (2025). The coefficient falls as damage builds (their Eqn S6, with alive
! the share of the leaf area not lost, in percent: 50 at a damage of 1).
! Above t_hi repair is deactivated.
!
!   k_rep = k_ref' * exp(T_A * (1/T_ref - 1/T))
!           / (1 + exp(T_AL * (1/T - 1/T_L)) + exp(T_AH * (1/T_H - 1/T))),
!
! with k_ref' = k_ref * k_ref^(k_dec / alive). The numerator is the
! Arrhenius rise with temperature (k_rep = k_ref' at T_ref with no
! deactivation); the two terms below switch repair off below T_L and above
! T_H. As k_ref < 1, k_ref^(k_dec / alive) falls towards 0 as alive falls.
! ---------------------------------------------------------------------
FUNCTION repair_rate( t_k, k_ref, k_dec, t_hi, alive ) RESULT( k_rep )

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  ! Leaf temperature (K).
  t_k,                                                                         &
  ! Repair rate at t_ref (% of a damage of 1 per minute).
  k_ref,                                                                       &
  ! Steepness of the fall in repair with accumulated damage.
  k_dec,                                                                       &
  ! High temperature threshold of repair (K).
  t_hi,                                                                        &
  ! Share of the leaf area not lost at the accumulated damage (%).
  alive

REAL(KIND=real_jlslsm) :: k_rep

! Coefficient after the damage.
REAL(KIND=real_jlslsm) :: k_ref_now

! Arrhenius shape (Arnold et al. 2025, Box 1): temperature, low and high
! deactivation temperatures, low threshold and reference temperature (K).
REAL(KIND=real_jlslsm), PARAMETER :: t_arr    = 3516.25
REAL(KIND=real_jlslsm), PARAMETER :: t_arr_lo = 50000.0
REAL(KIND=real_jlslsm), PARAMETER :: t_arr_hi = 83333.0
REAL(KIND=real_jlslsm), PARAMETER :: t_lo     = 283.65
REAL(KIND=real_jlslsm), PARAMETER :: t_ref    = 293.15

! The coefficient after the damage, from Eqn S6 at every damage level so
! it is continuous (an undamaged leaf repairs at
! k_ref * k_ref**(k_dec / 100)).
k_ref_now = k_ref * k_ref**(k_dec / alive)

! Arrhenius rise over the low- and high-temperature deactivation.
k_rep = k_ref_now * EXP(t_arr * (1.0 / t_ref - 1.0 / t_k))                     &
        / (1.0 + EXP(t_arr_lo * (1.0 / t_k - 1.0 / t_lo))                      &
               + EXP(t_arr_hi * (1.0 / t_hi - 1.0 / t_k)))

END FUNCTION repair_rate

! ---------------------------------------------------------------------
! Whether the root zone at point l is frozen this step: the frozen share of
! its soil water (worked out in physiol for the PFT whose stomata are being
! solved) above ximpair_frozen_frac.
!
! The same test stops xylem impairment damage in frozen soil (d7805aa), so
! the drought options and the impairment agree on what counts as frozen.
! Before physiol first sets ximpair_root_frozen, nothing is frozen.
! ---------------------------------------------------------------------
LOGICAL FUNCTION root_zone_frozen( l )

USE jules_vegetation_mod, ONLY: ximpair_frozen_frac
USE xylem_impairment_memory_mod, ONLY: ximpair_root_frozen

INTEGER, INTENT(IN) :: l

root_zone_frozen = .FALSE.
IF (ALLOCATED(ximpair_root_frozen))                                            &
  root_zone_frozen = ximpair_root_frozen(l) > ximpair_frozen_frac

END FUNCTION root_zone_frozen

END MODULE leaf_shed_mod
