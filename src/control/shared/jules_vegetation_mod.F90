! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************

MODULE jules_vegetation_mod

USE max_dimensions, ONLY: npft_max, nsurft_max
USE missing_data_mod, ONLY: rmdi, imdi

!-----------------------------------------------------------------------------
! Description:
!   Contains vegetation options and a namelist for setting them
!
! Code Owner: Please refer to ModuleLeaders.txt
! This file belongs in TECHNICAL
!
! Code Description:
!   Language: Fortran 90.
!   This code is written to JULES coding standards v1.
!-----------------------------------------------------------------------------

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Module constants
!-----------------------------------------------------------------------------
INTEGER, PARAMETER ::                                                          &
  i_veg_vn_1b = 1,                                                             &
      ! Constant indicating fixed vegetation scheme
  i_veg_vn_2b = 2
      ! Constant indicating interactive vegetation scheme

! Parameters identifying alternative models of leaf photosynthesis.
! These should have unique values.
! In all cases photosynthesis of C4 plants uses the model of Collatz et
! al., 1992, Aust.J.Plant Physiol., 19, 519-538.
INTEGER, PARAMETER ::                                                          &
  photo_collatz = 1,                                                           &
    ! C3 plants use the model of Collatz et al., 1991, Agricultural and
    ! Forest Meteorology, 54, 107-136.
  photo_farquhar = 2,                                                          &
    ! C3 plants use the model of Farquhar et al. ,1980, Planta, 149: 78-90.
  photo_sox_collatz = 3,                                                       &
    ! C3 plants use the model of Collatz et al.as derived for use with the
    ! SOX stomata model.
  photo_johnson = 4
    ! C3 plants use the Farquhar et al. (1980) model with the electron
    ! transport of Johnson & Berry (2021), Photosynth. Res., 148: 101-136,
    ! through Cyt b6f. Uses the Farquhar parameters; see jb_photo_mod.

! Parameters identifying alternative models for the thermal response of
! photosynthetic capacity.
! These should have unique, non-zero values. A value of zero is used to
! indicate fixed parameters (effectively that no model is used).
INTEGER, PARAMETER ::                                                          &
  photo_adapt  = 1,                                                            &
    ! Thermal adaptation of photosynthesis only. Plant response to
    ! long-term mean "home" temperature varies geographically.
  photo_acclim = 2,                                                            &
    ! Thermal acclimation of photosynthesis only. Plant response to
    ! short-term mean "growth" temperature varies geographically and
    ! temporally.
  photo_adapt_acclim = 3
    ! Thermal adaptation and acclimation are both used.

INTEGER, PARAMETER ::                                                          &
  n_photo_coef = 3
    ! Number of coefficients in each of the thermal acclimation equations.

! Parameters identifying alternative ways for specifying the activation energies
! of Jmax and Vcmax when acclimation is switched on.  These must have unique
! values.
INTEGER, PARAMETER ::                                                          &
  photo_act_pft = 1,                                                           &
    ! Activation energies vary by PFT but not by land point or time. Values are
    ! taken from act_jmax_io and act_vcmax_io in the PFT parameter namelist.
  photo_act_gb = 2
    ! Activation energies vary by land point and/or time but not by PFT. Values
    ! are subject to acclimation as specified by photo_acclim_model.

! Parameters identifying alternative ways for using the ratio J25:V25 (the
! ratio of the maximum rate of carboxylation of Rubisco to the potential rate
! of electron transport, at 25degC).
! These should have unique values.
INTEGER, PARAMETER ::                                                          &
  jv_scale = 1,                                                                &
    ! J25 is found by scaling V25 by the given ratio J25/V25, that is, all
    ! the variation in the ratio comes from varying J25 (while V25 remains
    ! fixed).
  jv_ntotal = 2
    ! J25 and V25 are calculated assuming that the total amount of nitrogen
    ! allocated to photosynthesis remains constant, thus any change in J25
    ! requires a compensatory change in V25.

! Parameters identifying alternative stomatal conductance models.
! These should have unique values.
INTEGER, PARAMETER ::                                                          &
  stomata_jacobs = 1,                                                          &
    ! Use the original JULES model, including the Jacobs closure
    !   - see Eqn.9 of Best et al. (2011), doi:10.5194/gmd-4-677-2011.
  stomata_medlyn = 2,                                                          &
    ! Use the model of Medlyn et al. (2011, Global Change Biology) - see
    !   Eqn.11, doi: 10.1111/j.1365-2486.2010.02375.x.
  stomata_sox_analytical = 3,                                                  &
    ! Use the semi-analytical version of the SOX model (Eller et al 2020)
    ! doi: 10.1111/nph.16419 - Eqns. 4 & 5
  stomata_profit_max = 4,                                                      &
    ! Stomatal optimisation, profit maximisation (Sperry et al. 2017; De
    ! Kauwe et al. 2022, New Phytologist; Baguley et al. 2026,
    ! Biogeosciences); see stom_opt_jls_mod.
  stomata_sox_opt = 5,                                                         &
    ! SOX_opt: the SOX optimisation of Eller et al. (2018) solved as Sabot
    ! et al. (2022) do (their SOXopt), maximising
    !
    !   A_n * (k(psi_bar) - kcrit) / (k_ref - kcrit),
    !
    ! k of the whole path at psi_bar, the mean of the root zone and leaf
    ! water potentials; see stom_opt_jls_mod. The halfway point is Eller et
    ! al.'s (2018, Eqs 2.7-2.8: f(psi_c,mid), psi_c,mid = (psi_c,pd +
    ! psi_c)/2, their approximation of the path-averaged conductance of
    ! Sperry et al.); Sabot et al. (2022, Eq. 16) write k at psi_leaf
    ! instead, which is not followed here. The kcrit subtraction is Sabot
    ! et al.'s (Eller: f/k_max); Eller's cost is also xylem-only, with
    ! the soil acting through the root psi, whereas k here includes the
    ! soil-to-root link. Not the semi-analytical SOX of Eller et al. (2020)
    ! (stomata_sox_analytical = 3).
  stomata_cmax = 6,                                                            &
    ! Carbon maximisation (CMax) of Wolf et al. (2016, PNAS 113: E7222) in
    ! the form of Anderegg et al. (2018): maximise net carbon gain
    !
    !   A_n - Theta(psi_leaf),   Theta = a/2 * psi_leaf^2 + b * |psi_leaf|,
    !
    ! a carbon cost of low leaf water potential in absolute units (no
    ! normalisation), on the profit-max hydraulics; see stom_opt_jls_mod.
  stomata_cgain = 7,                                                           &
    ! CGain of Lu et al. (2020) (Sabot et al. 2022, Eq. 15): maximise
    !
    !   A_n - varpi * (k_max - k(psi_leaf)) / k_max,
    !
    ! the profit max's hydraulic cost in absolute carbon units (varpi,
    ! cgain_varpi_io) instead of the gain normalised by the instantaneous
    ! A_max; see stom_opt_jls_mod.
  stomata_supply_loss = 9,                                                     &
    ! Carbon-coupled demand (ci = sl_cica_well_watered * ca: Medlyn with D
    ! fixed, so VPD acts only through the hydraulics, not twice) regulated
    ! by the supply-loss rule of Sperry et al. (2016, Eqn 5) on the
    ! profit-max hydraulics; see stom_opt_supply_loss in stom_opt_jls_mod.
  stomata_cap = 10,                                                            &
    ! CAP of Dewar et al. (2018, New Phytol 217: 571; Sabot et al. 2022,
    ! Eqs 19-21): no stomatal cost; photosynthesis is limited
    ! nonstomatally by the leaf water potential, gross A x
    !
    !   f = 1 - psi_leaf / psi_nsl0   (psi_nsl_onset = 0; clipped to [0, 1])
    !
    ! (Dewar et al. scale Vcmax and J, i.e. gross A), and the stomata
    ! maximise this A_n on the profit-max hydraulics (k > kcrit still
    ! bounds it). Uses the l_som_nsl machinery, which it switches on;
    ! psi_nsl0_io is the parameter (psi_phi,lim of Sabot et al.). See
    ! stom_opt_bounded_search.
  stomata_pm2 = 11
    ! ProfitMax2, the "new model" of Wang et al. (2020, New Phytol 227:
    ! 311, Eqn 11): maximise
    !
    !   A_n * (1 - E / E_crit),   i.e. Theta = A_n * E / E_crit,
    !
    ! with E_crit the transpiration at which the soil-to-leaf conductance
    ! falls to kcrit (the edge of the supply function), on the same path
    ! and basis as the profit max. No cost parameter: the marginal water
    ! cost A_n / (E_crit - E) is > 0 at any E, without new cavitation (the
    ! profit max's cost is ~0 in wet soil), scales with the current A_n and
    ! rises as drought (or drought damage) shrinks E_crit. On the bounded
    ! Ci search; see stom_opt_bounded_search.
    !
    ! MDK, 22/10/26
!
! stomata_model is the one switch for the stomatal scheme. leaf_flux_mod
! (fsmc leaf path or stomatal optimisation) and som_profit_model (which
! profit) are derived from it in check_jules_vegetation. Setting
! leaf_flux_mod = 2 in the namelist stops the run unless stomata_model
! selects the optimisation.

! Parameters identifying alternate models for determaning the net carbon
! uptake and stomatal conductance within plants.
! These should have unique values. JBaguley
INTEGER, PARAMETER ::                                                          &
  leaf_flux_fsmc = 1,                                                          &
    ! Use the fsmc factor to down regulate net photosynthesis based on
    ! the soil moisture stress factor fsmc.
  leaf_flux_stom_opt = 2
    ! Use the stomatal optimisation model to determin the optimal net
    ! photosynthesis and stomatal conductance.

! Parameters identifying alternate physical properties that can be uniformly
! itterated over when determaning the optimal stomatal conductance.
! These should be unique values. JBaguley
INTEGER, PARAMETER ::                                                          &
  som_base_parm_ci = 1,                                                        &
    ! Itterate uniformly over intercellular carbon.
  som_base_parm_psi = 2
    ! Iterate uniformly over leaf water potential.

! Parameters identifying different xylem conductance models.
! These should have unique values. JBaguley
INTEGER, PARAMETER ::                                                          &
  CW_conductance = 1,                                                          &
    ! Use the cumulative weibull function to calculate the xylem conductance.
    !   k(psi) = kmax * (1 - exp(-b * psi^c))
  SOX_conductance = 2
    ! Use the SOX conductance model when calculating xylem conductance.
    !   k(psi) = kmax / (1 + (psi / b)^c)

! Paramiters identifying different xylem imparement models.
! These should have unique values. JBaguley
INTEGER, PARAMETER ::                                                          &
  xylem_impairment_none = 0,                                                   &
    ! No xylem imparement model is used.
  xylem_impairment_kmax = 1,                                                   &
    ! kmax-impaired: the plant's kmax falls with the conductance at the leaf
    ! and in the root zone, and b and c are refitted to the lowered kmax (the
    ! corrected refit c' = c * (b' / b)^c). Damage is not recovered.
  xylem_impairment_whole_trunk = 2,                                            &
    ! Trunk-impaired: conductance along the xylem limited by the historic
    ! minimum water potential profile.
  xylem_impairment_memory = 3
    ! Memory-impaired: embolism memory with recovery: the vulnerability
    ! curve is capped at kmax * (1 - PLC_mem), where PLC_mem is the loss of
    ! conductivity at the most negative damage-driving water potential
    ! experienced, relaxing back when the plant rehydrates.

! Water potential driving embolism in the memory impairment model
! (ximpair_psi_driver).
INTEGER, PARAMETER ::                                                          &
  ximpair_driver_leaf = 1,                                                     &
    ! Leaf water potential.
  ximpair_driver_mean = 2,                                                     &
    ! Mean of the leaf and root zone water potentials.
  ximpair_driver_root = 3,                                                     &
    ! Root zone water potential (~ predawn; Mackay et al. 2015).
  ximpair_driver_stem = 4
    ! Stem water potential: the leaf-side end of the stem segment
    ! (l_som_plant_segments), i.e. the root zone potential less the drop
    ! through the root and stem segments at the chosen transpiration.

! Solvers for the leaf water potential given the transpiration rate
! (som_psi_solver). These should have unique values. JBaguley
! 1, a zeroth-order Taylor expansion of the conductance about the mid-path
! psi, stops the run: it overstates k near E_crit.
!
! MDK, 25/10/26
INTEGER, PARAMETER ::                                                          &
  psi_solver_newton = 2,                                                       &
    ! Use the Newton-Raphson method to approximate leaf water potential
     ! from transpiration rate.
  psi_solver_lut = 3
    ! Invert a per-PFT lookup table of the supply function (the integral
    ! of the vulnerability curve) to get leaf water potential directly
    ! from transpiration rate (cumulative Weibull or SOX conductance).

! Diagnostic leaf 13C discrimination (discrimination_model), computed from
! the ci of whichever stomatal model is in use. Diagnostic only: it does not
! feed back on any flux.
INTEGER, PARAMETER ::                                                          &
  discrimination_off = 0,                                                      &
    ! No 13C discrimination diagnostic.
  discrimination_simple = 1,                                                   &
    ! Farquhar et al. (1982) simple form, a + (b - a) ci/ca, b = 27 permil.
  discrimination_photoresp = 2
    ! As 1 with b = 28 permil and the photorespiratory term -f Gamma*/ca
    ! (Ubierna & Farquhar 2014), as in Lavergne et al. (2022) and
    ! Palmer et al. (2022) without the mesophyll term.

! Ci searches of the stomatal optimisation (som_ci_search).
INTEGER, PARAMETER ::                                                          &
  som_ci_flat = 1,                                                             &
    ! Evaluate a flat grid of som_n_sample Ci values and take the best.
  som_ci_bounded = 2
    ! Root find for the upper edge ci_b of the feasible Ci range (gl, E and
    ! the loss of k all rise with Ci, so the feasible range is [ccp, ci_b]),
    ! which gives the CG/HC normalisation of the flat grid in the limit of a
    ! fine grid, then golden-section on [ccp, ci_b] (som_n_ci_golden_iter).
    ! See stom_opt_bounded_search. Fastest with som_psi_solver = 3, which
    ! gives the edge directly. sox_opt_profit_model uses it too (A_n * (k - kcrit)
    ! is unimodal in Ci); SOX_opt has no xylem impairment (rejected at
    ! start-up).
    !
    ! MDK, 24/10/26

! Parameters identifying different profit models for determaning the optimal
! stomatal conductance.
! These should have unique values. JBaguley
INTEGER, PARAMETER ::                                                          &
  profit_max_profit_model = 1,                                                 &
    ! Use the profit max profit model to determan the optimal
    !  stomatal conductance.
    !      Profit(psi) = CarbonGain(psi) - HydraulicCost(psi)
    !
    !      CarbonGain(psi) = Anet(psi) / max(Anet(psi))
    !
    !      HydraulicCost(psi) =   (max(k(psi)) - k(psi))
    !                           / (max(k(psi)) - kcrit))
  sox_opt_profit_model = 2,                                                    &
    ! SOX_opt (set from stomata_model = 5) to determine the optimal stomatal
    ! conductance.
  supply_loss_model = 3,                                                       &
    ! Not a profit: the supply-loss regulation of Sperry et al. (2016) (set
    ! from stomata_model = 9, see stomata_supply_loss).
    !
    !      Profit(psi) = CarbonGain(psi) * (1 - HydraulicCost(psi))
    !
    !      CarbonGain(psi) = Anet(psi)
    !
    !      HydraulicCost(psi) = 1 - (k(psi) / kmax)
  cmax_profit_model = 4,                                                       &
    ! CMax (Wolf et al. 2016; set from stomata_model = 6), in absolute
    ! carbon units (mol CO2 m-2 s-1):
    !
    !      Profit(psi) = Anet(psi) - Theta(psi_leaf)
    !      Theta(psi)  = cmax_a/2 * psi^2 + cmax_b * |psi|   (psi in MPa)
  cgain_profit_model = 5,                                                      &
    ! CGain (Lu et al. 2020; set from stomata_model = 7), mol CO2 m-2 s-1:
    !
    !      Profit(psi) = Anet(psi) - varpi * (k_max - k(psi_leaf)) / k_max
    !
    ! with k the whole-path conductance -dE/dpsi_leaf (soil link included)
    ! and k_max the plant's unstressed conductance (psi = 0, without the
    ! soil link, so that drying soil adds to the cost rather than shrinking
    ! the reference; Lu et al. 2020: the plant's k_max).
  cap_profit_model = 6,                                                        &
    ! CAP (Dewar et al. 2018; set from stomata_model = 10):
    !
    !      Profit(psi) = Anet(psi) with gross A * f(psi_leaf)
  pm2_profit_model = 7
    ! ProfitMax2 (Wang et al. 2020, Eqn 11; set from stomata_model = 11),
    ! mol CO2 m-2 s-1:
    !
    !      Profit(E) = Anet(E) * (1 - E / E_crit)
    !
    ! MDK, 22/10/26

!-----------------------------------------------------------------------------
! Items set in namelist
!-----------------------------------------------------------------------------
LOGICAL ::                                                                     &
  l_nrun_mid_trif = .FALSE.,                                                   &
      ! Switch for starting NRUN mid-way through a TRIFFID period
  l_trif_init_accum = .FALSE.,                                                 &
      ! Switch so that an NRUN will bit-compare with a CRUN when FALSE
  l_phenol = .FALSE.,                                                          &
      ! Switch for leaf phenology
  l_triffid = .FALSE.,                                                         &
      ! Switch for interactive veg model
  l_trif_eq = .FALSE.,                                                         &
      ! Switch for running TRIFFID in equilibrium mode
  l_veg_compete  = .FALSE.,                                                    &
      ! Switch for competing vegetation
      ! Setting l_triffid = .TRUE. and this as .FALSE. means that the carbon
      ! pools evolve but the PFT distribution does not change
  l_trait_phys  = .FALSE.,                                                     &
      ! .TRUE. for new trait-based PFTs (uses nmass & lma)
      ! .FALSE. for pre-new PFT configuration (nl0, sigl, and neff)
  l_ht_compete  = .FALSE.,                                                     &
      ! Switch for TRIFFID competition
      ! (T for height F for lotka)
      ! Must be true if npft > 5!
  l_landuse = .FALSE.,                                                         &
      ! Switch for landuse change that invokes wood product pools
  l_nitrogen = .FALSE.,                                                        &
      ! Switch for Nitrogen limiting NPP
  l_bvoc_emis = .FALSE.,                                                       &
      ! Switch to enable calculation of BVOC emissions
  l_o3_damage    = .FALSE.,                                                    &
      ! Switch for ozone damage
  l_prescsow = .FALSE.,                                                        &
      ! Only used if crop model is on ( ncpft > 0 )
      !   T => read in the sowing dates for each crop
      !   F => let the model determine sowing date
  l_croprotate = .FALSE.,                                                      &
      ! Only used if crop model is on ( ncpft > 0 )
      ! and l_prescsow is T
  l_recon = .TRUE.,                                                            &
      ! Used to switch on reconfiguration of veg fractions for TRIFFID
  l_trif_crop = .FALSE.,                                                       &
      ! switch to prevent crop and natural PFTs competing
  l_trif_biocrop = .FALSE.,                                                    &
      ! Switch to enable periodic harvesting of bioenergy crop PFTs
  l_inferno = .FALSE.,                                                         &
      ! Switch used to control whether the Interactive fire scheme is used
  l_trif_fire = .FALSE.,                                                       &
      ! Switch used to control whether interactive fire is used
      !   T => if l_inferno is also true, g_burn is calculated in INFERNO
!   and passed to TRIFFID to calculate emissions and vegetation
       !   dynamics
       !   T => if l_inferno is false, interactive fire is calculated via
!   ancillary if provided, and is 0 if not provided
       !   F => g_burn is calculated via ancillary if provided, and is 0 if
!   not provided
   l_use_pft_psi = .FALSE.,                                                    &
       ! Switch used to control what parameters are used in the calculation
       ! of the soil moisture stress factor
       !   T => use psi_close and psi_open
       !   F => use sm_wilt, sm_crit and fsmc_p0
   l_spec_veg_z0 = .FALSE.,                                                    &
       ! Switch used to specify the roughness length for vegetation rather
       ! than calculate it from the vegetation canopy height
   l_limit_canhc = .FALSE.,                                                    &
       ! Switch to limit the value of vegetation canopy heat capacity to
       ! the value specified in the subroutine CANCAP
  l_ag_expand = .FALSE.,                                                       &
       ! T => New crop and biocrop areas are automatically "planted" with
       !      appropriate PFTs.
       ! F => Expansion of new PFTs into new crop and biocrop areas depends on
       !      available NPP.
   l_sugar = .FALSE.,                                                          &
       ! Switch fo the non-structural carbohydrate model
   l_triffid_nsc = .FALSE.,                                                    &
       ! TRIFFID storage pool (Trugman et al. 2018, Ecol. Lett. 21: 1552):
       ! NPP enters a non-structural carbon store and TRIFFID grows from the
       ! carbon the store releases (Michaelis-Menten loading),
       !
       !   W = W_max * C_a / (k_c * C_max + C_a),
       !
       ! not from the NPP of the step. The store buffers carbon deficits (it
       ! pays for negative NPP) and paces the stem's ring renewal
       ! (l_ximpair_rec_nsc) through the growth it releases. Not with l_sugar
       ! or l_trif_eq. Without l_triffid it runs daily with the prescribed
       ! LAI and height (store only). See triffid_nsc_mod.
       !
       ! MDK, 26/10/26
   l_trif_hydmort = .FALSE.,                                                   &
       ! Hydraulic (drought) mortality in TRIFFID: the stand's lethal losses
       ! of conductance are spread logistically about hydmort_mu (width
       ! hydmort_width), so the fraction of the stand dead is S(p), with p
       ! the lasting loss of conductance of the memory impairment model
       ! (ximpair_lock). A ratchet: each TRIFFID step kills only the part of
       ! S the stand has not already lost, at the period's peak damage. The
       ! killed area goes to litter (lotka with l_veg_compete; otherwise it
       ! becomes bare soil). See triffid_hydmort_mod.
       !
       ! MDK, 21/10/26

! Switches for bug fixes.
    l_leaf_n_resp_fix = .FALSE.,                                               &
        ! Switch to use correct forms for canopy-average leaf nitrogen.
        ! This affects can_rad_mod = 1, 4 and 5, not 6 (which is correct).
    l_stem_resp_fix = .FALSE.,                                                 &
        ! Switch used to control whether LAI or LAI_BAL is used in stem
        ! resp calculation. Only affects non-crop PFTs with l_trait_phys=F.
    l_vegcan_soilfx = .FALSE.,                                                 &
        ! Switch to modify the canopy model to allow for conduction through
        ! the soil below vegetation.
    l_gleaf_fix = .FALSE.,                                                     &
        ! Used to fix a bug accumulating g_leaf_phen_ac in standalone JULES
        !
        ! This bug occurs in standalone JULES because veg2 is called on TRIFFID
        ! timesteps and veg1 is called on phenol timesteps
        !
        ! In the UM, veg2 (where the accumulation is working) is called on
        ! TRIFFID AND phenol timesteps if l_triffid = TRUE and veg1 is called
        ! on phenol timesteps if l_triffid = FALSE, hence this bug doesn't arise
        !
        ! This means we don't bother adding it to the UM namelist transfer
        ! between PEs
    l_scale_resp_pm = .FALSE.,                                                 &
        ! Switch for scaling whole plant maintenance respiraiton by the soil
        ! moisture stress factor. FALSE = Only scale leaf respiration;
        ! TRUE = scale whole plant respiration.
    l_vegdrag_surft(nsurft_max),                                               &
        ! Switch for using vegetation canopy drag scheme on each tile.
        ! Must be false for non-PFT tiles
    l_vegdrag_pft(npft_max),                                                   &
        ! Switch for using vegetation canopy drag scheme.
        ! This is what appears in the namelist, to ensure that true
        ! values can only given for pfts
    l_rsl_scalar = .FALSE.,                                                    &
        ! Switch for using roughness sublayer correction scheme in scalar
        ! variables. This is only valid when l_vegdrag_surft = .true.
    l_red = .FALSE.
        ! Switch for using the Robust Ecosystem Demography (RED).

DATA l_vegdrag_surft / nsurft_max * .FALSE. /
DATA l_vegdrag_pft / npft_max * .FALSE. /

INTEGER ::                                                                     &
  can_model = 4,                                                               &
      ! Switch for thermal vegetation
  can_rad_mod = 4,                                                             &
      ! Canopy radiation model
  ilayers = imdi,                                                              &
      ! Number of layers for canopy radiation model
  leaf_flux_mod = 1
      ! Leaf flux path (1: fsmc, 2: stomatal optimisation). Derived from
      ! stomata_model; as a namelist input it is deprecated (see above).
      ! JBaguley

! Stomatal optimisation model (som) integers
INTEGER ::                                                                     &
  som_base_parm = 1,                                                           &
      ! Switch used to determin the physical property that is uniformly
      ! itterated over when determaning the optimal stomatal conductance.
      ! JBaguley
  som_n_sample = 100,                                                          &
      ! Number of sample points used by the stomatal optimisation model.
      ! JBaguley
  som_n_ci_golden_iter = 16,                                                   &
      ! Maximum golden-section iterations of the bounded Ci search, on
      ! top of the initial two-point bracket setup.
  som_psi_solver = psi_solver_newton,                                          &
      ! Leaf water potential from transpiration rate: 2 Newton-Raphson,
      ! 3 lookup table of the supply function. 1 (the Taylor series) stops
      ! the run: it holds k at the mid-path psi, so near failure it
      ! overstates k several-fold and can diverge.
      !
      ! MDK, 25/10/26
  som_ci_search = som_ci_bounded,                                              &
      ! Ci search of the stomatal optimisation: 1 flat grid, 2 bounded.
      ! Default 2: the bounded search is faster, not limited to the grid,
      ! and the only one coded for ximpair_damage_lowers_e, the plant store,
      ! the two-leaf leaf temperature (l_leaf_temp, can_rad_mod = 7),
      ! l_som_nsl and models 6, 7, 10 and 11. The flat grid
      ! is kept as a check where the profit may not have a single peak.
      !
      ! MDK, 25/10/26
  discrimination_model = discrimination_off,                                   &
      ! Leaf 13C discrimination diagnostic: 0 off, 1 simple,
      ! 2 with photorespiration.
  som_psi_aprox_method = imdi,                                                 &
      ! RETIRED input: setting it stops the run; use som_psi_solver (same
      ! values). Still read so namelists that leave it unset run.
      !
      ! MDK, 24/10/26
  som_profit_model = imdi
      ! Profit used by the stomatal optimisation (1: profit max, 2: SOX).
      ! Derived from stomata_model; a namelist value is ignored, with a
      ! warning. Unset (imdi) in the namelist, and 1 for models without the
      ! optimisation.
      !
      ! JBaguley; MDK, 25/10/26

INTEGER, PARAMETER ::                                                          &
  som_gain_net   = 0,                                                          &
  som_gain_rd0   = 1,                                                          &
  som_gain_gross = 2
      ! Values of som_gain_model.

INTEGER ::                                                                     &
  som_gain_model = som_gain_net
      ! The carbon gain of profit max in the bounded search
      ! (som_ci_search = 2), each over its value at the hydraulic edge of
      ! the search unless stated:
      !
      ! 0 (som_gain_net, default): net photosynthesis, A, over the larger
      !   of its value at the edge, A_max, and the leaf's dark respiration,
      !
      !     gain = A / MAX(A_max, Rd)
      !
      !   Where the most the leaf can earn is less than it respires, the
      !   gain is below 1 at the edge and falls with the carbon on offer,
      !   so the stomata close gradually as A_max nears 0 (heat). They are
      !   closed where A_max is 0 or less.
      ! 1 (som_gain_rd0): the photosynthesis of the leaf with no dark
      !   respiration at the candidate's stomatal conductance (Sperry et
      !   al. 2017). It is above 0 and rises with the conductance whenever
      !   there is light. The net photosynthesis and internal CO2 of the
      !   leaf are those of the leaf with its dark respiration at the
      !   chosen conductance, and can be below 0 and above the air's CO2.
      !   With the nonstomatal limitation the gain is that of option 0.
      ! 2 (som_gain_gross): net photosynthesis plus dark respiration,
      !   A + Rd, of the leaf with its dark respiration.
      !
      ! MDK, 15/11/26

LOGICAL ::                                                                     &
  l_som_gain_gross = .FALSE.
      ! Retired: read so that namelists that set it still run. When .TRUE.
      ! and som_gain_model is 0, som_gain_model is set to 2.
      !
      ! MDK, 15/11/26

LOGICAL ::                                                                     &
  l_som_hydraulic_redistribution = .FALSE.
      ! Hydraulic redistribution: at night, when the plant draws little
      ! water, roots in wet soil layers keep taking water up and roots in
      ! dry layers let it out, so the roots move water from wet layers into
      ! dry ones. With the stomatal optimisation (and its soil-to-root link,
      ! l_som_rhizo_series).
      !
      ! MDK, 15/11/26

INTEGER ::                                                                     &
  som_cuticular_leak = 0
      ! Cuticular water loss under the stomatal optimisation (profit max):
      !   0 no leak (the default);
      !   1 the leak in daylight only, at lit points with absorbed PAR of
      !     at least 2 W m-2 (about 5 W m-2 of shortwave); at night and in
      !     dim light the closed canopy keeps min_gl_pft;
      !   2 the leak day and night.
      ! The leak keeps the leaf's water loss from falling below
      ! gcuticular_io * LAI times the leaf-to-air humidity deficit. It is
      ! uncontrolled, so it is not part of the optimisation and adds no
      ! carbon. It turns on the plant capacitance store, which pays it with
      ! the soil (the soil-supply cap applies) through the store's balance,
      ! and it is cut where the leaf would end below the psi of the critical
      ! loss of conductance (kcrit_fractional_loss). The xylem impairment
      ! update is made after the leak, at the leak's points as well as the
      ! lit ones, so it drives the loss of conductance.
      !
      ! MDK, 04/11/26

LOGICAL ::                                                                     &
  l_som_cuticular_loss = .FALSE.,                                              &
      ! Derived (not in the namelist): som_cuticular_leak > 0.
  l_som_cuticular_day_only = .FALSE.
      ! Derived (not in the namelist): som_cuticular_leak = 1.
      !
      ! MDK, 04/11/26

LOGICAL ::                                                                     &
  l_som_shared_stem = .FALSE.
      ! When .TRUE., the sunlit and shaded leaves of the two-leaf canopy
      ! (can_rad_mod = 7) under the stomatal optimisation share one root and
      ! one stem, so one stem water potential. Each class's search sees the
      ! whole plant's root and stem conductance carrying the whole canopy's
      ! flow (its own E, the other class's latest E and, with the
      ! capacitance store, less the store's flow out), and its own leaf
      ! segment carrying its own E. The canopy is capped by the soil supply
      ! (plus the store's flow) as a whole. .FALSE.: each class has its own
      ! root, stem and leaf path, with its share of the plant conductance.
      ! The hydraulic cost of either class is the whole plant's (shared
      ! root and stem, both classes' leaves together) at the whole
      ! canopy's flow, so the passes seek the joint optimum of the two
      ! classes. The carbon gain of either class is on the whole plant's
      ! basis too, A over the sum of both classes' A at their hydraulic edges
      ! (the other class's from its last search), so a unit of water earns
      ! the same in either class. Needs l_som_plant_segments,
      ! som_psi_solver = 2 or 3 and som_ci_search = 2.
      !
      ! MDK, 12/12/26

LOGICAL ::                                                                     &
  l_som_closed_refix = .TRUE.
      ! Retired: a leaf the stomatal optimisation closes in daylight is
      ! always at its CO2 compensation point, where the respired CO2 is
      ! refixed and the net photosynthesis is 0 (below 0 only where
      ! photosynthesis cannot reach the dark respiration at any internal
      ! CO2). Still read, so older namelists run; .FALSE. is ignored with a
      ! warning.
      !
      ! MDK, 15/11/26

LOGICAL ::                                                                     &
  l_som_edge_bound = .FALSE.
      ! The bounded search (som_ci_search = 2), the search for the upper
      ! edge of the feasible internal CO2 range: when .TRUE., the margin by
      ! which a candidate misses a limit is no lower than -1, so the search
      ! reaches the edge within its iterations. When .FALSE., the margin of
      ! a stomatal conductance that the leaf boundary layer cannot supply
      ! is very large, and the search can stop below the edge.
      !
      ! MDK, 15/11/26

INTEGER, PARAMETER ::                                                          &
  leaf_resp_jules    = 0,                                                      &
  leaf_resp_heskel   = 1,                                                      &
  leaf_resp_globresp = 2
      ! Values of leaf_resp_model.

INTEGER ::                                                                     &
  leaf_resp_model = leaf_resp_jules
      ! Leaf dark respiration, Rd (before any light inhibition). Options 1
      ! and 2 change the leaves only: root and wood maintenance respiration
      ! stay as option 0.
      !
      ! 0 (leaf_resp_jules, default): Rd = fd * Vcmax(T), with T the leaf
      !   temperature, so Rd follows the Vcmax temperature curve and falls
      !   above its optimum.
      ! 1 (leaf_resp_heskel): Rd = fd * Vcmax25 * f(T), with Vcmax25 the
      !   Vcmax at 25 degC and the temperature response of Heskel et al.
      !   (2016, PNAS 113: 3832),
      !
      !     f(T) = exp( b * (T - 25) + c * (T^2 - 25^2) )
      !
      !   with T the leaf temperature (degC) and b, c = rd_heskel_b,
      !   rd_heskel_c. f rises with T over the range of leaf temperatures.
      ! 2 (leaf_resp_globresp): Rd at 25 degC from the GlobResp data of
      !   Atkin et al. (2015), with acclimation to the growth temperature,
      !   times f(T), as Huntingford et al. (2017, Nat. Commun. 8: 1602,
      !   Eqn 1),
      !
      !     Rd = (r0 + r1 * N_a - r2 * T_G) * f(T)
      !
      !   for the top leaf, with N_a its nitrogen (g N m-2), T_G the growth
      !   temperature (degC; t_growth_gb, a running mean of the air
      !   temperature over rd_globresp_days) and r0 = rd_r0_io (per PFT),
      !   r1 = rd_globresp_r1, r2 = rd_globresp_r2. Lower leaves have Rd in
      !   proportion to their nitrogen. C3 leaves only; C4 leaves keep
      !   option 0.
      !
      ! MDK, 16/11/26

REAL(KIND=real_jlslsm) ::                                                      &
  rd_heskel_b = 0.1012,                                                        &
      ! leaf_resp_model 1 and 2: the linear coefficient of f (degC-1). The
      ! default is the global value of Heskel et al. (2016).
  rd_heskel_c = -0.0005,                                                       &
      ! leaf_resp_model 1 and 2: the quadratic coefficient of f (degC-2).
  rd_globresp_r1 = 0.2061,                                                     &
      ! leaf_resp_model 2: Rd at 25 degC per unit leaf nitrogen
      ! (umol CO2 m-2 s-1 (g N m-2)-1; Atkin et al. 2015, all PFTs).
  rd_globresp_r2 = 0.0402,                                                     &
      ! leaf_resp_model 2: the fall of Rd at 25 degC per degC of growth
      ! temperature (umol CO2 m-2 s-1 degC-1; Atkin et al. 2015).
  rd_globresp_days = 10.0
      ! leaf_resp_model 2 and l_heat_acclim: the time scale of the growth
      ! temperature T_G (days), unless the acclimation of photosynthesis
      ! uses it, which then sets it (n_day_photo_acclim).
      !
      ! MDK, 17/12/26

LOGICAL ::                                                                     &
  l_som_shared_gain = .TRUE.
      ! Retired: read so that namelists that set it still run. The
      ! whole-plant gain is part of l_som_shared_stem; .FALSE. is ignored
      ! with a warning.
      !
      ! MDK, 12/12/26

LOGICAL ::                                                                     &
  l_som_capacitance = .FALSE.
      ! Plant capacitance. When .TRUE., the stomatal optimisation (profit
      ! max) has a plant water store at the stem node of the root, stem
      ! and leaf segments, of capacitance C = cap_stem times the reference
      ! leaf area of the plant conductance, carried and dumped. The
      ! optimiser sees it: the store's flow out at the stem node, q_store, is
      ! held fixed while it searches, so the soil, root and stem carry
      ! E - q_store and the leaf E. A full store (morning) leaves the stem and
      ! leaf wetter at the same E, the hydraulic cost lower and the stomata
      ! more open; a refilling store (afternoon, night) the reverse. q_store
      ! is updated between the passes of the leaf-temperature (or humidity)
      ! iteration by the store's balance at the stem node over the step
      ! (backward Euler), committed at the final E, so the water is
      ! conserved; sf_evap takes the store's flow off the soil extraction.
      ! The store drives the leaf and stem psi, and so the embolism. Needs
      ! the plant segments with the Newton or lookup-table solver
      ! (som_psi_solver = 2 or 3), the bounded Ci search, at least two
      ! passes, and the big-leaf, multilayer or two-leaf canopy. On with
      ! som_cuticular_leak > 0 whatever its value (the leak drains the
      ! store). The mechanism is described in plant_water_store_mod.
      !
      ! MDK, 05/11/26

LOGICAL ::                                                                     &
  l_som_capacitance_on = .FALSE.
      ! Derived (not in the namelist): the stomatal optimisation's plant
      ! capacitance is on (l_som_capacitance or som_cuticular_leak > 0, with
      ! the stomatal optimisation).
      !
      ! MDK, 23/10/26

LOGICAL ::                                                                     &
  l_som_gravity = .FALSE.
      ! When .TRUE., the stomatal optimisation (stomata_model = 4 to 7) takes
      ! the gravitational drop rho_water * g * h to the canopy height h off the
      ! root zone water potential, so the plant path starts from
      ! psi_root_zone - rho_water * g * h (0.01 MPa per m), as psi_h of Xu et
      ! al. (2016, Eqn S2a).

LOGICAL ::                                                                     &
  l_som_coupled_e = .TRUE.
      ! Not a namelist input: always on where it is supported, and
      ! check_jules_vegetation turns it off elsewhere (see the restrictions
      ! below). When .TRUE., the stomatal optimisation (stomata_model = 4 to
      ! 7, 10, 11; can_rad_mod = 1 or 7) evaluates the transpiration of
      ! each trial stomatal conductance g with the resistances it passes
      ! through,
      !
      !   E = D * g' / (1 + r_ca * (g' + g'_other)),   g' = g / (1 + g * r_bl),
      !
      ! instead of E = g * D_c at a humidity deficit D_c held fixed from the
      ! last pass. D is from the leaf (two-leaf with l_leaf_temp: each
      ! class's leaf temperature; otherwise tstar) to the level-1 air q1;
      ! r_bl the leaf boundary layer (two-leaf with l_leaf_temp, from the
      ! leaf energy balance's gb; 0 otherwise); r_ca the canopy air to
      ! level 1 (JULES's ra; 0 with l_leaf_temp, the leaves being in the
      ! level-1 air); g'_other the other leaf class and the soil
      ! evaporation beneath the canopy (soil_evap's conductance, which
      ! shares the same path; with l_leaf_temp at qs(tstar), which adds
      ! r_ca * g_soil (qs(T_leaf) - qs(tstar)) to D). The fixed-D_c
      ! form makes E rise linearly with g, which overstates the marginal
      ! water cost of opening by about (1 + r * g) (cf. Sabot et al. 2022,
      ! Eqs 1 and 10; Wolf et al. 2016, Eq. 6). With xylem impairment the
      ! hydraulics of each trial E are those of the impaired curve. It also
      ! carries the CO2 path through the leaf boundary layer.
      !
      ! MDK, 26/11/26

LOGICAL ::                                                                     &
  l_som_plant_segments = .FALSE.
      ! When .TRUE., the plant hydraulics are three segments in series
      ! (root, stem, leaf; as in GDAY gs_opt) instead of one: the segments
      ! share the whole-plant resistance by seg_frac_*_io (pft_params) and
      ! each has its own vulnerability curve (p50/p88_root/stem/leaf_io,
      ! default the PFT's p50_io/p88_io). Leaf psi comes from solving the
      ! segments downstream, and the hydraulic cost uses the whole-plant
      ! conductance k = -dE/dpsi_leaf (Sperry et al. 2017). With .FALSE.
      ! (default) the hydraulics are a single segment.

INTEGER, PARAMETER ::                                                          &
  kplant_model_param  = 0,                                                     &
  kplant_model_ground = 1
      ! Values of kplant_model.
      !
      ! MDK, 21/10/26
REAL(KIND=real_jlslsm), PARAMETER :: k_ground_ratio_max = 10.0
      ! Cap on LAI_ref / LAI (kplant_model = 1), also used as LAI -> 0.
      !
      ! MDK, 23/10/26
INTEGER, PARAMETER ::                                                          &
  heat_temp_tstar = 0,                                                         &
  heat_temp_can   = 1,                                                         &
  heat_temp_sun   = 2
      ! Values of heat_phen_temp.
      !
      ! MDK, 09/11/26
INTEGER ::                                                                     &
  leaf_shed_combine = 0
      ! How the heat cap (l_phen_heat) joins the drought and damage caps
      ! (leaf_shed_mod): 0 (default) the smallest cap (one trigger for one
      ! pool of leaves), 1 the heat cap times the smallest of the others
      ! (heat and drought kill leaves independently).
      !
      ! MDK, 09/11/26
INTEGER ::                                                                     &
  heat_phen_temp = heat_temp_can
      ! Temperature that drives the leaf heat damage (l_phen_heat):
      ! 0 the surface temperature tstar, 1 (default) the canopy leaf
      ! temperature, 2 the sunlit leaf temperature. Without l_leaf_temp the
      ! leaf temperatures are tstar.
      !
      ! MDK, 09/11/26
INTEGER, PARAMETER ::                                                          &
  leaf_trim_off  = 0,                                                          &
  leaf_trim_diag = 1,                                                          &
  leaf_trim_on   = 2
      ! Values of leaf_trim_model.
      !
      ! MDK, 19/12/26
INTEGER, PARAMETER ::                                                          &
  leaf_trim_step_fixed = 0,                                                    &
  leaf_trim_step_prop  = 1
      ! Values of leaf_trim_step_model.
      !
      ! MDK, 19/12/26
INTEGER, PARAMETER ::                                                          &
  leaf_trim_when_pft  = 0,                                                     &
  leaf_trim_when_year = 1
      ! Values of leaf_trim_when.
      !
      ! MDK, 19/12/26
INTEGER ::                                                                     &
  leaf_trim_model = leaf_trim_off
      ! Leaves that do not pay for themselves (leaf_trim_mod; the bottom
      ! layer test of SDGVM): 0 (default) off; 1 the yearly net
      ! photosynthesis of the canopy's lowest leaves is worked out and written
      ! out; 2 the canopy is also trimmed once a year when it is below what a
      ! leaf costs a year, and grows back when it is above. Needs
      ! can_rad_mod = 5, 6 or 7, and l_phenol for 2.
      !
      ! MDK, 19/12/26
INTEGER ::                                                                     &
  leaf_trim_step_model = leaf_trim_step_fixed
      ! How far the share of the full canopy allowed moves each year
      ! (leaf_trim_model = 2): 0 (default) a fixed step, leaf_trim_inc; 1 in
      ! proportion to how far the lowest leaves' yearly net photosynthesis is
      ! above or below their cost (SDGVM), scaled by leaf_trim_frac.
      !
      ! MDK, 19/12/26
INTEGER ::                                                                     &
  leaf_trim_when = leaf_trim_when_pft
      ! When the year ends for leaf_trim_model: 0 (default) at budburst for
      ! PFTs with budburst (phen_bb_doy or phen_bb_gdd set), and in the local
      ! winter (31 December north of the equator, 30 June south of it) for the
      ! others; 1 in the local winter for every PFT.
      !
      ! MDK, 19/12/26
REAL(KIND=real_jlslsm) ::                                                      &
  leaf_trim_inc = 0.03
      ! Change in the share of the full canopy allowed each year
      ! (leaf_trim_model = 2, leaf_trim_step_model = 0), and the regrowth
      ! after a year with too little time in leaf to judge. The least share
      ! allowed is the PFT's shed_fmin, as for the other shedding caps.
      !
      ! MDK, 19/12/26
REAL(KIND=real_jlslsm) ::                                                      &
  leaf_trim_frac = 0.5
      ! The share of the lowest leaves' yearly surplus over their cost (or of
      ! their shortfall), up to one cost, that goes to new leaves (or is taken
      ! from them) each year with leaf_trim_step_model = 1; SDGVM's LAI
      ! memory.
      !
      ! MDK, 19/12/26
LOGICAL ::                                                                     &
  l_leaf_trim_store = .FALSE.
      ! .TRUE.: the store's leaf flush (l_triffid_nsc) pays only for the share
      ! of the full canopy allowed by leaf_trim_model = 2; the rest stays in
      ! the store.
      !
      ! MDK, 19/12/26
INTEGER ::                                                                     &
  kplant_model = kplant_model_param
      ! Whole-plant hydraulic conductance (needs l_som_plant_segments for 1):
      ! 0 (kplant_model_param, default): kmax_pft, per unit leaf area, at
      !   every LAI, so all three segments scale with leaf area.
      ! 1 (kplant_model_ground): the root and stem segments are held per
      !   unit ground area at their kmax_pft value for a reference LAI
      !   (lai_ref_k_io in pft_params; unset or <= 0: the TRIFFID balanced
      !   LAI from canopy height), while the leaf segment scales with LAI.
      !   Segment s in {root, stem} has kmax_pft * seg_kfac_s * LAI_ref / LAI
      !   (ratio capped at k_ground_ratio_max), so losing leaves raises the
      !   supply per remaining leaf and adding leaves lowers it (as in
      !   SurEau, where trunk, branch and root conductances are Ks x area /
      !   length). Xylem impairment stays a fraction of each segment's
      !   intact conductance, so a change in LAI neither repairs nor adds
      !   damage. kmax_pft keeps its meaning at LAI = LAI_ref.
      !
      ! MDK, 21/10/26

INTEGER, PARAMETER ::                                                          &
  nsc_heartwood_fixed = 0,                                                     &
  nsc_heartwood_pipe  = 1
      ! Values of nsc_heartwood_model.
      !
      ! MDK, 04/11/26
INTEGER, PARAMETER ::                                                          &
  nsc_damage_none     = 0,                                                     &
  nsc_damage_trugman  = 1
      ! Values of nsc_damage_response.
      !
      ! MDK, 04/11/26
INTEGER ::                                                                     &
  nsc_heartwood_model = nsc_heartwood_pipe,                                    &
      ! How the sapwood pool (l_nsc_sapwood_pool) turns to heartwood, with
      ! the pipe-model target (l_nsc_pipe_target; without it heartwood
      ! always forms at the fixed rate):
      ! 1 (nsc_heartwood_pipe, default): the pipe model is kept, as in LPJ
      !   (Sitch et al. 2003): sapwood above the target X_t becomes
      !   heartwood at once, oldest rings first, and below it heartwood
      !   forms at nsc_heartwood_rate * k_h (per 360 days); over a TRIFFID
      !   step of dt (360-day years) the heartwood formed is
      !     dH = MAX(X_s * (1 - EXP(-k_h * dt)), X_s - X_t).
      ! 0 (nsc_heartwood_fixed): heartwood at nsc_heartwood_rate whatever
      !   the target, which then sets only the pool's start, the cap at the
      !   wood and the sapwood-area factor.
      ! With nsc_heartwood_pipe or nsc_damage_trugman the target is set on
      ! the leaf area the climate allows (the balanced LAI, less leaf
      ! shedding by drought and heat, leaf_shed_mod), so leaves shed for
      ! drought damage do not lower the target.
      !
      ! MDK, 09/11/26
  nsc_damage_response = nsc_damage_none
      ! How a tree with lasting stem damage responds:
      ! 0 (nsc_damage_none, default): no response; the damage is cleared
      !   only as new rings dilute it.
      ! 1 (nsc_damage_trugman): as in the optimal allocation of Trugman et
      !   al. (2018), the tree matches its leaves to its working xylem and
      !   rebuilds the xylem first. Needs the ring cohorts, the pipe-model
      !   target, l_phenol, fixed cover (l_veg_compete off: the repair
      !   claim enters TRIFFID's carbon check with the cover before
      !   competition and the litter with the cover after, so a changing
      !   cover would break the carbon balance), the sapwood-area factor
      !   (l_nsc_k_sapwood) and kplant_model = 1:
      !   - the canopy sheds the share of its leaves that matches the
      !     share of the sapwood's conductance lost: the phenological LAI
      !     is at most the balanced LAI times SUM_i f_i * c_i * (1 - L_i) /
      !     SUM_i f_i * c_i, so an undamaged stem never caps it; leaves above
      !     the cap are shed as leaf litter at the rate of phenological
      !     leaf drop and regrow as the xylem recovers (output
      !     nsc_lai_sap_cap);
      !   - the stem's conductance per unit ground area follows its
      !     sapwood, kmax * L_A with L_A on the whole sapwood, so per unit
      !     leaf area it is kmax * L_A / LAI and shedding leaves raises the
      !     supply per remaining leaf (at most k_ground_ratio_max times);
      !   - repairing damaged xylem has first call on the store's
      !     release for growth, under the same growth limits, costed by the
      !     conductance it restores as new wood: at most
      !     SUM_i X_i * c_i * MAX(L_i - L_p, 0), with L_p the highest loss
      !     imposed since the last TRIFFID step, and at most the stem's
      !     ring production at the last TRIFFID step (nsc_xylem_prod), so
      !     repair goes no faster than the stem grows new wood; each ring's
      !     loss falls in place, so no ring conducts better than it did
      !     undamaged; TRIFFID grows from the rest of the release, so the
      !     claim comes out of growth by lambda_g and out of the spreading
      !     carbon by the rest (outputs nsc_repair_claim and
      !     nsc_xylem_repair).
      !
      ! MDK, 09/11/26


LOGICAL ::                                                                     &
  l_som_seg_whole = .FALSE.
      ! Derived (not in the namelist): .TRUE. when l_som_plant_segments is
      ! .FALSE. but the plant capacitance is on (l_som_capacitance or
      ! som_cuticular_leak > 0, with the stomatal optimisation). The store
      ! sits at the stem node, so check_jules_vegetation then turns
      ! l_som_plant_segments on, with the root, stem and leaf segments all
      ! on the PFT curve (p50_io, p88_io) and the usual resistance shares:
      ! hydraulically the single-segment plant. The xylem damage is the
      ! memory model's whole-plant loss, applied to all three segments
      ! (root included), not per segment.
      !
      ! MDK, 26/10/26
LOGICAL ::                                                                     &
  l_som_supply_limit = .FALSE.
      ! When .TRUE., the stomatal optimisation can only choose transpiration
      ! the soil can supply this timestep: smc (the available water that
      ! sf_evap already caps esoil at) per timestep. It enters the Ci search
      ! as a cap on gl (with gl_max), so on steps where the soil can't meet
      ! the demand gs and A are re-derived by the optimiser and stay
      ! consistent with the water actually used; other steps are unchanged.
LOGICAL ::                                                                     &
  l_som_root_supply = .FALSE.
      ! RETIRED: the soil-to-root resistance is always in series in the
      ! profit-max path (l_som_rhizo_series). Still read so old namelists
      ! run; .TRUE. gives a warning and is ignored.
LOGICAL ::                                                                     &
  l_som_rhizo_series = .FALSE.
      ! Not a namelist switch: set .TRUE. in check_jules_vegetation for the
      ! profit max. The plant hydraulic path then includes the
      ! soil-to-root (rhizosphere) conductance ksr in series with the plant,
      ! as in SPA, MAESPA (KTOT = 1/(TOTSOILRES + 1/PLANTK)) and Bonan et al.
      ! (2014): ksr is soil_to_root_k summed over the layers (parallel; soil
      ! part only, Bonan eq. A23), kept apart from the xylem kmax (the
      ! vulnerability curve, and any impairment, act on kmax only). Profit max:
      ! the root water potential falls with the flux,
      ! psi_root = psi_src - E/ksr, with ksr shared between the leaf paths by
      ! their share of the undamaged plant conductance (set_ksr_path); the
      ! marginal conductance used by the hydraulic cost and kcrit is that of the
      ! whole soil-to-leaf path (with l_som_plant_segments the soil link comes
      ! ahead of the root segment). Root (radial), stem and leaf resistance
      ! stay in kmax, so
      ! nothing is counted twice. psi_root_zone is the conductance-weighted soil
      ! psi (smc_ext), and the layer extraction weights are k_i (psi_i -
      ! psi_root) at the actual root potential (physiol). Applied for PFTs with
      ! fsmc_mod = 2 only (smc_ext computes soil_to_root_k only there).
LOGICAL ::                                                                     &
  l_som_rhizo_mfp = .FALSE.
      ! RETIRED: the nonlinear (matric flux potential) soil-to-root link.
      ! Still read so old namelists run; .TRUE. gives a warning and is
      ! ignored, and the linear link psi_root = psi_src - E / ksr is used.
      !
      ! MDK, 23/10/26
LOGICAL ::                                                                     &
  l_root_mass_fixed = .FALSE.
      ! Root mass in the soil-to-root conductance (soil_to_root_k, Bonan et
      ! al. 2014 eq. A23; used by the soil-to-root link ksr and the root
      ! zone psi weights). .FALSE. (default): the vegetation's own root
      ! carbon, the one root respiration uses in sf_stom - lma*lai_bal with
      ! l_trait_phys, else sigl*lai_bal/rmass, rootc_cpft/rmass for crops -
      ! with lai_bal from the canopy height (so dynamic with TRIFFID, fixed
      ! with prescribed height) or from RED, floored at root_mass_min.
      ! .TRUE.: the fixed min_rootc_pft (kg m-2).

REAL(KIND=real_jlslsm) ::                                                      &
  root_mass_min = 0.05
      ! Floor on the vegetation root dry mass (kg m-2; not used with
      ! l_root_mass_fixed), so a
      ! vanishing root carbon cannot drive the soil-to-root conductance to
      ! zero (or its LOG term to a division by zero).

LOGICAL ::                                                                     &
  l_leaf_temp = .FALSE.
      ! When .TRUE., the two-leaf canopy (can_rad_mod = 7) solves a leaf
      ! energy balance for the sunlit and the shaded leaf (Penman-Monteith;
      ! Leuning et al., 1995; Wang & Leuning, 1998) and runs photosynthesis
      ! and the stomatal optimisation of each at its own leaf temperature,
      ! instead of both at the surface temperature tstar. The tile energy
      ! balance is unchanged (it still solves one tstar from gc).
      ! The multilayer canopy (can_rad_mod = 5, 6) solves the same leaf
      ! energy balance for the sunlit and the shaded leaf of every layer,
      ! as MAESPA, each from its own absorbed radiation, stomatal
      ! conductance and boundary layer (the wind falling with depth, see
      ! leaf_wind_ext); its passes are leaf_temp_iter, as two-leaf.
      !
      ! MDK, 04/11/26
REAL(KIND=real_jlslsm) ::                                                      &
  leaf_width = 0.05
      ! Characteristic leaf width (m), for the leaf boundary layer
      ! conductance (l_leaf_temp).
INTEGER, PARAMETER ::                                                          &
  leaf_temp_iter = 3
      ! Number of passes of the two-leaf stomatal optimisation with
      ! l_leaf_temp (each pass is one stom_opt_mod call per leaf, then a
      ! leaf temperature update). iter (3) without l_leaf_temp. Not in the
      ! namelist: with 1 pass the leaf temperature is never updated and
      ! stays at the first step's value for the whole run.
      !
      ! MDK, 25/10/26
REAL(KIND=real_jlslsm) ::                                                      &
  leaf_shelter = 1.0
      ! With l_leaf_temp, sheltering factor dividing the forced-convection
      ! leaf boundary-layer conductance (CABLE shelrb; 2 in CABLE).
REAL(KIND=real_jlslsm) ::                                                      &
  leaf_wind_ext = 0.0
      ! With l_leaf_temp, the extinction
      ! coefficient of the wind in the canopy per unit cumulative leaf area
      ! above (dimensionless): u(L) = u_top * exp(-leaf_wind_ext * L), so the
      ! forced-convection boundary-layer conductance falls as
      ! exp(-leaf_wind_ext L / 2) (MAESPA's EXTWIND, default 1 there;
      ! Wang & Leuning, 1998), u_top being the level-1 wind. 0 (default):
      ! no attenuation, every leaf at the level-1 wind. Applies to the
      ! two-leaf (can_rad_mod 7, through the wind-weighted class leaf area)
      ! and the multilayer (5, 6, layer by layer) leaf energy balance.
      !
      ! MDK, 04/11/26
LOGICAL ::                                                                     &
  l_leaf_temp_gc_eq = .TRUE.
      ! With l_leaf_temp, return to the surface energy balance the canopy
      ! conductance that gives the transpiration chosen by the stomatal
      ! optimisation (at the leaf temperatures) at the surface temperature,
      ! rather than the sum of the leaf stomatal conductances. Keeps the
      ! water used consistent with the hydraulics and the supply limits.
LOGICAL ::                                                                     &
  l_som_nsl = .FALSE.
      ! When .TRUE., a water-potential driven nonstomatal limitation (NSL)
      ! of photosynthesis in the profit-max optimisation (stomata_model = 4,
      ! som_ci_search = 2): gross photosynthesis is scaled by
      !
      !   f = 1 - (psi_leaf - psi_nsl_onset) / (psi_nsl0 - psi_nsl_onset),
      !   clipped to [0, 1]
      !
      ! (pft_params psi_nsl_onset_io, psi_nsl0_io). With psi_nsl_onset = 0
      ! (default) this is Dewar et al. (2022, New Phytol 233: 639) Eqn 3(b),
      !
      !   A = (1 - psi_leaf / psi_0) * A0,
      !
      ! which acts at every psi_leaf; an onset at the turgor loss point is
      ! an optional variant (no limitation, and so no marginal cost, above
      ! it). f and psi_leaf are solved together for each Ci, and the
      ! limitation reduces both the optimiser's gain and the actual
      ! photosynthesis.
LOGICAL ::                                                                     &
  l_som_vcmax_psi = .FALSE.
      ! When .TRUE., photosynthetic capacity (Vcmax and Jmax) is down-
      ! regulated as the soil dries, by the root-zone water potential (the
      ! predawn proxy), with the Zhou et al. (2013, Agric. For. Meteorol.
      ! 182-183: 204) form
      !
      !   f = (1 + exp(sf * psi_f)) / (1 + exp(sf * (psi_f - psi_rz)))
      !
      ! (pft_params psi_vcmax_f_io, sf_vcmax_io; psi in MPa), as applied in
      ! a land surface model by De Kauwe et al. (2015, Biogeosciences 12:
      ! 7503-7518, Eq. 4). Two adjustments to that formulation here: an
      ! optional floor (psi_vcmax_fmin_io) and a fixed 5-day recovery after
      ! rewetting (see vcmax_psi_factor in sf_stom). vcmax_psi_model sets
      ! the shape: this logistic curve, or a straight line to the turgor
      ! loss point. Unlike l_som_nsl it does not depend on the leaf psi of
      ! the stomatal choice; the logistic curve is close to 1 in wet soil.
      ! Stomatal optimisation models 4-7 and 9-11 with photo_model = 1, 2
      ! or 4. On the Farquhar path (photo_model 2 and 4) it scales Vcmax and
      ! Jmax; on the Collatz path (photo_model 1, and C4 PFTs) Vcmax. Dark
      ! respiration is not scaled (it is set from Vcmax before the factor),
      ! so neither is the stem and root maintenance respiration scaled from
      ! it.
      !
      ! MDK, 19/12/26

INTEGER, PARAMETER ::                                                          &
  vcmax_psi_logistic = 1,                                                      &
  vcmax_psi_linear   = 2
      ! Values of vcmax_psi_model.
      !
      ! MDK, 19/12/26

INTEGER ::                                                                     &
  vcmax_psi_model = vcmax_psi_logistic
      ! The shape of the nonstomatal limitation of l_som_vcmax_psi, the
      ! capacity factor f (0-1) on the root-zone water potential psi_rz
      ! (MPa). Both shapes have the floor (psi_vcmax_fmin_io) and the 5-day
      ! recovery.
      !
      ! 1 (vcmax_psi_logistic, default): the logistic curve of Zhou et al.
      !   (2013) above, with psi_vcmax_f_io and sf_vcmax_io.
      ! 2 (vcmax_psi_linear): f falls in a straight line from 1 in saturated
      !   soil to 0 at the leaf turgor loss point psi_tlp (psi_vcmax_tlp_io),
      !
      !     f = 1 - psi_rz / psi_tlp,   clipped to 0-1,
      !
      !   the linear shape of Dewar et al. (2022) Eqn 3(b), with the
      !   root-zone (predawn) psi in place of the leaf psi and the turgor
      !   loss point as psi_0. It acts at any psi_rz below 0, so Vcmax25 is
      !   the capacity at psi_rz = 0. The parameters are psi_vcmax_tlp_io
      !   and the floor; psi_vcmax_f_io and sf_vcmax_io are not used.
      !
      ! MDK, 19/12/26

! How the stomata respond to xylem impairment (ximpair_stomatal_response).
! In both, the stomata decide on the intact (undamaged) path; they differ in
! where the damage shows when the damaged path cannot do what the intact one
! would.
INTEGER, PARAMETER ::                                                          &
  ximpair_damage_lowers_psi_leaf = 0,                                          &
    ! The damage lowers the leaf water potential: the stomata open as on the
    ! intact plant, so gs and E are about those of an undamaged plant and
    ! psi_leaf falls. The hydraulic cost is the intact path's conductance at
    ! the (impaired) leaf psi, relative to the intact zero-flow
    ! conductance; E, psi and A are on the impaired path at the chosen Ci.
  ximpair_damage_lowers_e = 1
    ! The damage lowers transpiration (Sperry et al. 2016, Plant Cell
    ! Environ 39: 2155, Fig. 3 and their C++ code): the optimisation runs on
    ! the intact path and sets the target psi_leaf; E is what the impaired
    ! path supplies at that psi_leaf, and gs and A follow. The target does
    ! not change with past damage. (Stomata optimising on the impaired path
    ! open after damage, so that is not an option.)
    !
    ! MDK, 15/11/26
INTEGER ::                                                                     &
  ximpair_stomatal_response = ximpair_damage_lowers_psi_leaf
      ! See ximpair_damage_lowers_*. ximpair_damage_lowers_e needs
      ! som_ci_search = 2.
LOGICAL ::                                                                     &
  l_ximpair_leaf_loss = .FALSE.
      ! Retired: the canopy cap on the locked-in xylem loss, replaced by the
      ! Trugman response (nsc_damage_response = 1, leaf_shed_mod). Read
      ! only so that old namelists still work; .TRUE. stops the run.
      !
      ! MDK, 09/11/26
LOGICAL ::                                                                     &
  l_ximpair_cav_water = .FALSE.
      ! Water released by cavitation: when the stem's locked-in loss of
      ! conductance rises by dL in a timestep, the water held in that share
      ! of the sapwood's conduits goes to the plant store (the capacitance
      ! store of the stomatal optimisation), so a failing xylem feeds the
      ! leaves for a while (as SurEau, Cochard et al. 2021). The water in the
      ! conduits is the sapwood's volume times the share of it in the
      ! conduits' lumens, from the TRIFFID sapwood pool X_s (kg C m-2), the
      ! wood density rho (wood_density) and that share f (xyl_lumen_frac),
      !
      !   V_w = rho_w * (X_s / (c_w * rho)) * f   (kg m-2),
      !
      ! with c_w = 0.46 the carbon fraction of wood dry mass (Doraisami et
      ! al. 2022); f unset is all the wood's lumens, 1 - rho / rho_cw, with
      ! rho_cw = 1500 kg m-3 the density of the wood substance in water
      ! (Kellogg & Wangaard 1969). The conduits' water is part of the
      ! plant's water: new xylem draws it from the soil, and embolised
      ! conduits are not refilled. Needs the plant store, l_triffid_nsc (the
      ! sapwood pool), the per-segment memory and wood_density_io.
      !
      ! MDK, 12/11/26
LOGICAL ::                                                                     &
  l_ximpair_seg_memory = .FALSE.,                                              &
      ! Memory model (pft_xylem_impairment_model = 3) with segments
      ! (l_som_plant_segments): a separate cap for the stem and the leaf
      ! segment, each damaged by the water potential at its own leaf-side end
      ! (psi_stem, psi_leaf) on its own vulnerability curve
      ! (conductance_b/c_seg). The leaf segment recovers with leaf turnover
      ! (ximpair_tau_leaf), the stem by ring renewal (l_ximpair_rec_nsc).
      ! ximpair_psi_driver is then not used. .FALSE.: one cap on both
      ! segments.
      !
      ! MDK, 30/10/26
  l_ximpair_rec_nsc = .FALSE.,                                                 &
      ! Stem recovery by ring renewal, with the memory model
      ! (pft_xylem_impairment_model = 3), the TRIFFID storage pool
      ! (l_triffid_nsc) and dynamic TRIFFID (l_triffid, not l_trif_eq). The
      ! wood TRIFFID grows from the store's release, counted as net wood
      ! growth (wood lost is regrown first), is the new xylem ring. It
      ! renews the share
      !
      !   rho = nsc_xylem_cond_ratio * G * dt / X
      !
      ! of the stem's conductance (X the conducting sapwood, the sapwood
      ! pool by default). The stem's loss falls by that share,
      ! L -> MAX(L - rho, 0), with l_nsc_ring_additive (the default), or is
      ! diluted, L -> L * (1 - rho), without it; with the ring cohorts
      ! (l_nsc_sapwood_rings) each ring keeps its own loss instead. No
      ! store carbon is spent on it. See triffid_nsc_mod. Use with
      ! nsc_damage_response = 1 for leaf area in proportion to the
      ! functional xylem.
      !
      ! MDK, 09/11/26
  l_ximpair_rec_leaf_turn = .FALSE.,                                           &
      ! Per-segment memory (l_ximpair_seg_memory) with the TRIFFID store
      ! (l_triffid_nsc): the leaf segment recovers by leaf renewal, not by
      ! the fixed e-folding time ximpair_tau_leaf. New leaves arrive intact,
      ! so the leaf segment's loss falls by the fraction of the canopy that
      ! is new: leaf production at the turnover rate g_leaf_0, made only when
      ! the store's growth limits allow (turgor, cold, season) and
      ! normalised by the running annual mean of the growth factor so a
      ! year's production still matches the turnover, plus, with phenology,
      ! the regrowth after shedding. No extra carbon: the store already pays
      ! for the leaves.
      !
      ! MDK, 30/10/26
  l_ximpair_frozen_hold = .TRUE.,                                              &
      ! Xylem impairment, memory model: no new damage while the root zone
      ! is frozen. On by default (an exception to new switches being off):
      ! it removes an artefact, and it changes answers only for PFTs on
      ! the memory model whose root zone freezes. JULES sets the soil water potential from the unfrozen
      ! water, so freezing alone drives the root-zone psi, and with no
      ! flow the leaf psi with it, far down (to -4 MPa in a cold spell)
      ! when the trees are dormant and their xylem is cut off from the
      ! frozen soil. A point takes no damage on a step when more than
      ! ximpair_frozen_frac of the soil water in its root zone (root
      ! fraction weighted) is frozen; recovery goes on as usual.
      !
      ! MDK, 06/11/26
  l_phen_psi = .FALSE.,                                                        &
      ! Drought leaf shedding from water potential (Xu et al. 2016, New
      ! Phytol, Notes S1 Eqn S7), with phenology (l_phenol): a leaf biomass
      ! factor f_bleaf (0-1) falls by phen_dfbleaf a day once the predawn
      ! water potential (the root-zone psi at the day's last step) has been
      ! below the turgor loss point phen_psi_tlp on phen_ndays consecutive
      ! days, rises by phen_dfbleaf a day once it has been above
      ! 0.5 * phen_psi_tlp on phen_ndays days, and is held otherwise; the
      ! canopy is capped at f_bleaf, shed leaves go to litter, and their
      ! regrowth is paid from the TRIFFID store (leaf_shed_mod).
      !
      ! MDK, 09/11/26
  l_phen_fuse = .FALSE.,                                                       &
      ! Leaves as hydraulic fuses (Wolfe et al. 2016, New Phytol 212: 1007),
      ! with phenology (l_phenol): the canopy is capped at a share of the
      ! full canopy that falls linearly with the plant's daily water status
      ! (mean of the predawn value, the daily highest root-zone psi, and the
      ! daily lowest leaf psi), at 0.5 when it reaches shed_la50; shed
      ! leaves go to litter and their regrowth is paid from the TRIFFID
      ! store (leaf_shed_mod). For PFTs with shed_la50 set.
      !
      ! MDK, 09/11/26
  l_phen_heat = .FALSE.,                                                       &
      ! Leaf heat damage (Arnold et al. 2025 thermal load), with phenology
      ! (l_phenol): the canopy drops the share shed_heat_sens of the leaves
      ! killed, with damage**heat_loss_slope / (1 + damage**heat_loss_slope)
      ! the share of the leaf area lost;
      ! shed leaves go to litter and their regrowth is paid from the TRIFFID
      ! store (leaf_shed_mod). For PFTs with ctmax_1h set.
      !
      ! MDK, 17/12/26
  l_heat_acclim = .FALSE.,                                                     &
      ! The leaf heat thresholds of l_phen_heat (ctmax_1h, tcrit_heat) rise
      ! and fall with the growth temperature T_G (t_growth_gb, a running
      ! mean of the air temperature over rd_globresp_days):
      !
      !   shift = heat_acclim_slope * (T_G - heat_acclim_tref)
      !
      ! MDK, 17/12/26
  l_shed_regrow_flush = .FALSE.,                                               &
      ! Leaves shed by the drought and heat caps (l_phen_psi, l_phen_fuse,
      ! l_phen_heat) regrow only inside the leaf-flush window
      ! (nsc_flush_start_doy, nsc_flush_days), not as soon as the cap rises.
      ! For PFTs without the window it has no effect.
      !
      ! MDK, 09/11/26
  l_shed_regrow_reserve = .FALSE.,                                             &
      ! Leaves shed by the drought and heat caps (l_phen_psi, l_phen_fuse,
      ! l_phen_heat) may also regrow from the store's reserve
      ! (nsc_reserve_frac), the more so the barer the canopy: the regrowth
      ! leaves the share phen of the reserve, with phen the canopy present
      ! over the full canopy. Without it a canopy shed to a few leaves can
      ! stay bare, as they earn too little carbon to refill the store.
      !
      ! MDK, 17/12/26
  l_nsc_wmax_norm = .FALSE.,                                                   &
      ! TRIFFID store with the turgor / cold limits: W_max (the running mean
      ! NPP) is divided by the running annual mean of the growth factor
      ! (nsc_ft_mean), so release is concentrated in the periods when growth
      ! is allowed (spring flush drawn from the store) while the annual
      ! release still matches NPP. .FALSE.: W_max = running mean NPP.
      !
      ! MDK, 18/10/26
  l_nsc_sapwood_pool = .TRUE.,                                                 &
      ! Ring renewal (l_ximpair_rec_nsc): the conducting sapwood the rings
      ! renew is a pool of its own (nsc_sapwood, in dumps), as in MEDFATE,
      ! instead of the pipe model on the balanced leaf area. It gains
      ! TRIFFID's new wood, loses nsc_heartwood_rate of itself a (360-day)
      ! year to heartwood, and its share of TRIFFID's wood turnover and of
      ! the wood lost in a ring year with a net loss. It starts at
      ! its steady state for the current wood (at the target with
      ! l_nsc_pipe_target). On by default; without ring renewal
      ! check_jules_vegetation switches it off. .FALSE.: the pipe model.
      !
      ! MDK, 05/11/26
  l_nsc_ring_additive = .TRUE.,                                                &
      ! Ring renewal (l_ximpair_rec_nsc) replaces damaged xylem first, as in
      ! MEDFATE: the stem's loss of conductance falls by the ring's share,
      !
      !   L -> MAX(L - rho, 0),
      !
      ! instead of being diluted, L -> L * (1 - rho) (.FALSE.: the sapwood
      ! retired to heartwood has the mean loss). On by default; without
      ! ring renewal or with the ring cohorts (l_nsc_sapwood_rings)
      ! check_jules_vegetation switches it off.
      !
      ! MDK, 30/10/26
  l_nsc_sink_feedback = .FALSE.,                                               &
      ! Sink feedback on photosynthesis (TRIFFID store, l_triffid_nsc):
      ! when drought shuts growth (the turgor limit, nsc_psi_turg_zero set)
      ! the release the store would give growth stays in it, and Vcmax and
      ! Jmax fall as that carbon would fill the room left in the store, in
      ! the form of QUINCY (Thum et al. 2019; Mahmud et al. 2018 measured a
      ! 20-35 % cut in photosynthesis under sink limitation). With W_pot
      ! that release, f_turg the turgor factor of growth (0-1), R the room
      ! left (C_max less the store) and t = nsc_sink_days,
      !
      !   X    = W_pot * (1 - f_turg) * t / R,
      !   beta = beta_min + (1 - beta_min) * EXP(-X^2),
      !
      ! so wet soil costs nothing whatever the store holds. beta multiplies
      ! the capacity factor of l_som_vcmax_psi (the direct response to
      ! drought; or is the factor when that is off), so the feedback is a
      ! further limit when carbon backs up in the store. .FALSE.: no
      ! feedback.
      !
      ! MDK, 31/10/26
  l_nsc_sapwood_rings = .FALSE.,                                               &
      ! Sapwood pool (l_nsc_sapwood_pool) followed ring by ring: each
      ! annual ring of the conducting sapwood keeps its share and its
      ! loss of conductance (in dumps). New wood joins the youngest
      ! ring intact, heartwood takes the oldest rings first, a drought
      ! raises the loss of every ring's wood to at least the loss it
      ! imposes (each ring in two parts, so wood grown intact since the
      ! last drought takes the new loss in full), and the stem's loss is
      ! the rings' mean weighted by sapwood and conductivity
      ! (nsc_ring_cond_efold). Recovery then follows from the rings, so
      ! l_nsc_ring_additive is ignored. At most nsc_n_ring rings. Needs
      ! the per-segment memory (l_ximpair_seg_memory), so the rings carry
      ! the stem's damage only. See triffid_nsc_mod.
      !
      ! MDK, 05/11/26
  l_nsc_ring_earlywood = .FALSE.,                                              &
      ! Ring cohorts (l_nsc_sapwood_rings) with earlywood and latewood, for
      ! each PFT with nsc_earlywood_carbon_frac_io set (the others keep plain
      ! rings): each ring's first nsc_earlywood_carbon_frac of its expected
      ! carbon is earlywood, which carries nsc_earlywood_cond_frac of a full
      ! ring's conductance once its vessels have matured
      ! (nsc_earlywood_mature_days; nsc_ring_func_doy must be unset), keeps
      ! nsc_earlywood_winter_frac of it after its first winter, and with
      ! l_nsc_k_sapwood the reference stand has a new ring from the start of
      ! the growing season. Needs at least three rings and the TRIFFID store
      ! (l_triffid_nsc).
      !
      ! From the start of the growing season the store pays the youngest
      ! ring's earlywood ahead of TRIFFID's wood growth, up to its
      ! accessible store, so the earlywood can conduct early in spring. The
      ! carbon is lent: TRIFFID's later wood growth repays it, so the ring
      ! and the store end the ring year as without the loan (no new carbon
      ! sink). A low store gives a small or late earlywood. Output
      ! nsc_earlywood_loan (the earlywood paid and not yet repaid). See
      ! triffid_nsc_mod.
      !
      ! MDK, 17/11/26
  l_ximpair_leafless_root_psi = .FALSE.,                                       &
      ! Xylem impairment of a dormant PFT: while a PFT with the budburst
      ! gate (phen_bb_doy or phen_bb_gdd set) is dormant (phen_dormant: from
      ! the step the cold leaf drop takes its canopy to the phenology floor
      ! after budburst to the next budburst), the root water potential
      ! drives the impairment in place of the leaf and stem. PFTs without the
      ! gate, and PFTs whose canopy never falls to the floor, are never
      ! dormant, and leaves shed by drought or heat do not make a PFT
      ! dormant. See update_xylem_impairment.
      !
      ! MDK, 16/11/26
  l_nsc_pipe_target = .FALSE.,                                                 &
      ! Sapwood pool (l_nsc_sapwood_pool) with a pipe-model target: the
      ! target sapwood X_t is the pipe model on last ring year's peak LAI
      ! (the balanced LAI until a ring year has ended) and the height,
      ! X_t = eta_sl * h * L_pk (TRIFFID's live stemwood; eta_sl from LA:SA,
      ! form factor and wood density), at most TRIFFID's wood C_W;
      ! heartwood forms by nsc_heartwood_model. The pool starts at the
      ! target and is at most C_W; the heartwood is the rest of the wood
      ! (nsc_heartwood, an output). With or without the ring cohorts. See
      ! triffid_nsc_mod.
      !
      ! MDK, 04/11/26
  l_nsc_k_sapwood = .FALSE.,                                                   &
      ! Pipe-model target (l_nsc_pipe_target) with the plant's conductance
      ! from its conducting sapwood area: kmax is scaled by
      !   f_A = MIN(1, SUM_i X_i * c_i / (X_t * c_ref))
      ! (c_i the rings' conductivity by age and season, c_ref its mean over
      ! the rings in equilibrium; without the rings f_A = MIN(1, X_s / X_t)),
      ! on the stem segment with the plant segments, otherwise on the whole
      ! plant. The damage (the impairment memory) is not in f_A. Output as
      ! nsc_sapwood_area_factor_pft.
      !
      ! MDK, 31/10/26
  l_nsc_sapwood_n = .FALSE.,                                                   &
      ! Sapwood pool (l_nsc_sapwood_pool) with the trait physiology
      ! (l_trait_phys): the stem's live part is the sapwood pool X_s
      ! instead of TRIFFID's live stemwood eta_sl * h * lai_bal. Stem
      ! respiration takes its N as X_s nsw, and TRIFFID's stem N (with
      ! l_nitrogen) as C * (s * nsw + (1 - s) * nsw * hw_sw), with s = X_s / C_W
      ! the sapwood's share of the wood C. Off: the live stemwood, as
      ! TRIFFID's pipe model gives it.
      !
      ! MDK, 04/11/26
  l_som_fast = .FALSE.
      ! RETIRED input: .TRUE. stops the run; use som_ci_search = 2 (bounded)
      ! and som_psi_solver = 3 (lookup table). Still read so namelists that
      ! set it .FALSE. run.
      !
      ! MDK, 24/10/26
REAL(KIND=real_jlslsm) ::                                                      &
  som_gl_max = 0.02
      ! Maximum leaf stomatal conductance for H2O (m/s, per unit leaf area)
      ! allowed by the stomatal optimisation; Ci samples whose gl exceeds it
      ! are treated as infeasible, like those failing the hydraulic tests.
      ! When transpiration is (nearly) free - VPD ~ 0 - profit(ci) keeps
      ! rising towards ci = ca, where gl = An/(ca - ci) diverges, so without
      ! a cap gl is set only by where the Ci search happens to stop
      ! (som_n_sample, the golden bracket, the 1e-2 Pa floor). 0.02 m/s is
      ! ~0.8 mol m-2 s-1, generous for most C3 leaves, so it only binds in
      ! that degenerate regime. Set <= 0 to disable. Every canopy scheme
      ! applies it per unit leaf area, so the canopy cap is som_gl_max * LAI
      ! (big leaf; two-leaf per class leaf area; multilayer per leaf).

REAL(KIND=real_jlslsm) ::                                                      &
  ximpair_frozen_frac = 0.1
      ! With l_ximpair_frozen_hold: the share of the root zone's soil water
      ! (root fraction weighted) above which a point is frozen and takes no
      ! xylem damage. A low value holds damage as soon as the topsoil, which
      ! holds most of the roots, freezes: a frozen top layer alone pulls the
      ! root-zone psi far down while the deeper unfrozen layers keep the
      ! weighted share below a half. Drought damage needs a thawed root
      ! zone, so a low value takes nothing from the growing season.
      !
      ! MDK, 06/11/26

REAL(KIND=real_jlslsm) ::                                                      &
  light_curvature_fvcb = 0.90
      ! Curvature (theta) of the light response of electron transport in the
      ! Farquhar model (Eq.4 of Medlyn et al. 2002, who used 0.9). Most
      ! models use 0.7 (e.g. von Caemmerer 2009, CLM5, FATES, MAESPA). With
      ! photo_johnson it only enters the conversion of Jmax to Vqmax (see
      ! jb_photo_mod), and should match the theta Jmax was derived with.

INTEGER ::                                                                     &
  nsc_n_ring = 100
      ! Ring cohorts (l_nsc_sapwood_rings): the most rings followed in the
      ! conducting sapwood (2-200; the size of the ring dimension of
      ! the ring outputs and dumps). The oldest two rings merge when a new
      ! ring starts, so it should exceed the years of wood in the sapwood,
      ! 1 / (nsc_heartwood_rate + g_wood). With fewer rings the last ring
      ! holds all the older wood and conducts as a ring nsc_n_ring - 1
      ! years old.
      !
      ! MDK, 04/11/26

INTEGER ::                                                                     &
  ignition_method = 1,                                                         &
      ! Switch for the calculation method of INFERNO fire ignitions
      ! IGNITION_METHOD=1:Constant (1.67 per km2 per s)
      ! IGNITION_METHOD=2:Constant (Human - 1.5 per km2 per s)
      !                   Varying  (Lightning - see Pechony and Shindell,2009)
      ! IGNITION_METHOD=3:Vary Human and Lightning (Pechony and Shindell,2009)
  fsmc_shape = 0,                                                              &
      ! shape of the soil moisture stress function fsmc
      ! 0: piece-wise linear in vol. soil moisture.
      ! 1: piece-wise linear in soil potential.
  photo_acclim_model = imdi,                                                   &
      ! Chosen model for thermal response of photosynthetic capacity.
  photo_act_model = imdi,                                                      &
      ! Chosen model for activation energies of Jmax and Vcmax.
  photo_jv_model = imdi,                                                       &
      ! Chosen model for the variation of J25:V25 (the ratio of the maximum
      ! rate of carboxylation of Rubisco to the potential rate of electron
      ! transport, at 25degC).
  photo_model = imdi,                                                          &
      ! Chosen model of leaf photosynthesis.
  stomata_model = imdi
      ! Chosen model of stomatal conductance.

INTEGER, PARAMETER :: ignition_constant = 1
INTEGER, PARAMETER :: ignition_vary_natural = 2
INTEGER, PARAMETER :: ignition_vary_natural_human = 3

INTEGER ::                                                                     &
  phenol_period = imdi,                                                        &
      ! Update frequency for leaf phenology (days)
  triffid_period = imdi
      ! Update frequency for TRIFFID (days)

INTEGER :: errcode   ! error code to pass to ereport.

INTEGER :: n ! Loop counter

REAL(KIND=real_jlslsm) ::                                                      &
  frac_min  = rmdi,                                                            &
      ! Minimum areal fraction for PFTs.
  frac_seed = rmdi,                                                            &
      ! "Seed" fraction for PFTs.
  pow = rmdi,                                                                  &
      ! Power in sigmoidal function.
  cd_leaf = rmdi,                                                              &
      ! Leaf level drag coefficient
  c1_usuh = rmdi,                                                              &
      ! u*/U(h) at the top of dense canopy
  c2_usuh = rmdi,                                                              &
      ! u*/U(h) above bare soil
  c3_usuh = rmdi,                                                              &
      ! Used in the exponent of equation weighting dense and sparse
      ! vegetation to get u*/U(h) in neutral condition
  stanton_leaf = rmdi,                                                         &
      ! Leaf-level Stanton number
  !---------------------------------------------------------------------------
  ! Parameters used when the variation of J25:V25 (the ratio of the maximum
  ! rate of carboxylation of Rubisco to the potential rate of electron
  ! transport, at 25degC) is modelled assuming a constant allocation of
  ! nitrogen to photosynthetic components.
  ! Reference: Mercado et al., 2018, New Phytologist,
  ! https://doi.org/10.1111/nph.15100.
  !---------------------------------------------------------------------------
  n_alloc_jmax = rmdi,                                                         &
      ! Constant relating nitrogen allocation to Jmax
      ! (mol CO2 m-2 s-1 [kg m-2]-1).
      ! This is 5.3 in Eq.5 of Mercado et al. (2018).
  n_alloc_vcmax = rmdi,                                                        &
      ! Constant relating nitrogen allocation to Vcmax
      ! (mol CO2 m-2 s-1 [kg m-2]-1).
      ! This is 3.8 in Eq.5 of Mercado et al. (2018).
  !---------------------------------------------------------------------------
  ! Parameters used with temperature adaptation or acclimation of
  ! photosynthesis. Variables suffixed _coef contain coefficients for the
  ! adaptation/acclimation equations of the form,
  !
  ! Q = Q_coef(1) + Q_coef(2)*t_home + Q_coef(3)*t_growth
  !
  ! Jmax is the potential rate of electron transport.
  ! Vcmax is the maximum rate of carboxylation of Rubisco.
  !---------------------------------------------------------------------------
  dsj_coef(n_photo_coef) = rmdi,                                               &
      ! Rate of change with leaf temperature of the entropy factor for Jmax
      ! (J mol-1 K-1).
  dsv_coef(n_photo_coef) = rmdi,                                               &
      ! Rate of change with leaf temperature of the entropy factor for Vcmax
      ! (J mol-1 K-1).
  jv25_coef(n_photo_coef) = rmdi,                                              &
      ! The ratio Jmax:Vcmax at 25 degC (mol electrons mol-1 CO2).
  act_j_coef(n_photo_coef) = rmdi,                                             &
      ! Activation energy of Jmax (J mol-1).
  act_v_coef(n_photo_coef) = rmdi,                                             &
      ! Activation energy of Vcmax (J mol-1).
  n_day_photo_acclim = rmdi
      ! Time constant for exponential moving average of temperature used with
      ! thermal acclimation of photosynthesis (days).
      ! Given a step (down) function as input, the smoothed output has fallen
      ! to 1/e (37%) of the initial value after this number of days.

! Vcmax dynamics during ontogeny (vcmax_ontogeny_mod): the photosynthetic
! capacity of the canopy builds up after leaf-out and declines when the
! leaves no longer pay their way, from the optimal synthesis of
! photosynthetic protein (Detto & Xu 2020). With l_vcmax_ont_sen, autumn
! leaf fall of PFTs with budburst is a one-way senescence (Delpierre et al.
! 2009; phenol); without it, leaf fall is the standard cold leaf drop.
! Any photosynthesis model; can_rad_mod = 1, 5, 6 or 7.
!
! MDK, 09/12/26
INTEGER, PARAMETER ::                                                          &
  ! Photosynthetic capacity from the PFT parameters from leaf-out, and the
  ! standard cold leaf drop of leaf_lit and phenol.
  vcmax_ontogeny_off = 0,                                                      &
  ! Vcmax dynamics during ontogeny.
  vcmax_ontogeny_on = 1

INTEGER ::                                                                     &
  ! Chosen option (values above).
  vcmax_ontogeny = vcmax_ontogeny_off

LOGICAL ::                                                                     &
  ! .TRUE.: with vcmax_ontogeny = 1, autumn leaf fall of PFTs with budburst
  ! is the one-way senescence of phen_budburst_mod.
  l_vcmax_ont_sen = .FALSE.

REAL(KIND=real_jlslsm) ::                                                      &
  ! Time constant of the antecedent marginal photosynthesis per unit
  ! photosynthetic N (days).
  vcmax_ont_an_days = 7.0,                                                     &
  ! Ageing rate, the loss of leaf function (d-1; m in Detto & Xu 2020).
  vcmax_ont_m = 0.005,                                                         &
  ! Carbon cost of a unit of N delivered to the leaf (g C g-1 N; c_N in
  ! Detto & Xu 2020).
  vcmax_ont_cn = 5.0,                                                          &
  ! Share of the photosynthetic N resorbed at leaf fall.
  vcmax_ont_resorb = 0.5,                                                      &
  ! Reference marginal photosynthesis per unit photosynthetic N (g C g-1 N
  ! d-1), about a mature canopy's in early summer: a PFT reaches 90 % of
  ! its mature photosynthetic N in vcmax_ont_t90 days at this gain, which
  ! sets its synthesis cost curvature a0. Sites and years with a higher
  ! gain mature faster.
  vcmax_ont_an_ref = 3.5

! Leaf turnover in proportion to growth (leaf_turnover_growth_mod, phenol):
! the background leaf turnover phen * g_leaf is spread through the year in
! proportion to a growth signal over its running yearly mean, so the
! yearly turnover stays near g_leaf_0. Needs l_phenol and dynamic TRIFFID.
!
! MDK, 18/12/26
INTEGER, PARAMETER ::                                                          &
  ! The background turnover at the rate phenol sets (g_leaf).
  leaf_turnover_fixed = 0,                                                     &
  ! In proportion to the PFT's GPP.
  leaf_turnover_gpp = 1,                                                       &
  ! In proportion to the NSC store's release for growth (l_triffid_nsc).
  leaf_turnover_store = 2

INTEGER ::                                                                     &
  ! Chosen option (values above).
  leaf_turnover_model = leaf_turnover_fixed

!-----------------------------------------------------------------------------
! Single namelist definition for UM and standalone
!-----------------------------------------------------------------------------
NAMELIST  / jules_vegetation/                                                  &
! UM only
    l_nrun_mid_trif, l_trif_init_accum,                                        &
! Shared
    l_phenol, l_triffid, l_trif_eq, l_veg_compete,                             &
    phenol_period, triffid_period, l_trait_phys, l_ht_compete,                 &
    l_bvoc_emis, l_o3_damage, can_model, can_rad_mod, ilayers, leaf_flux_mod,  &
    som_base_parm, som_n_sample, som_n_ci_golden_iter,                         &
    l_som_fast,                                                                &
    l_ximpair_seg_memory, l_ximpair_leaf_loss, l_ximpair_cav_water,            &
    l_ximpair_rec_nsc, l_triffid_nsc, l_ximpair_rec_leaf_turn, l_phen_psi,     &
    l_phen_fuse, l_phen_heat, l_shed_regrow_flush, leaf_shed_combine,          &
    heat_phen_temp, l_heat_acclim, l_shed_regrow_reserve,                      &
    leaf_trim_model, leaf_trim_inc, leaf_trim_step_model, leaf_trim_when,      &
    leaf_trim_frac, l_leaf_trim_store,                                         &
    l_ximpair_frozen_hold,                                                     &
    l_nsc_wmax_norm, l_trif_hydmort,                                           &
    l_nsc_sapwood_pool, l_nsc_ring_additive, l_nsc_sapwood_rings,              &
    l_nsc_pipe_target, l_nsc_k_sapwood, l_nsc_sapwood_n,                       &
    l_nsc_ring_earlywood, l_ximpair_leafless_root_psi,                         &
    nsc_heartwood_model, nsc_damage_response,                                  &
    nsc_n_ring,                                                                &
    l_nsc_sink_feedback,                                                       &
    ximpair_stomatal_response,                                                 &
    l_som_supply_limit, l_som_root_supply, l_som_nsl, l_som_plant_segments,    &
    l_som_vcmax_psi, vcmax_psi_model, l_root_mass_fixed, root_mass_min,        &
    l_leaf_temp, leaf_width, l_leaf_temp_gc_eq,                                &
    leaf_shelter, leaf_wind_ext,                                               &
    kplant_model,                                                              &
    l_som_gain_gross,                                                          &
    som_cuticular_leak, l_som_hydraulic_redistribution,                        &
    l_som_shared_stem, l_som_shared_gain,                                      &
    l_som_closed_refix, l_som_edge_bound, som_gain_model,                      &
    rd_heskel_b, rd_heskel_c,                                                  &
    leaf_resp_model, rd_globresp_r1, rd_globresp_r2, rd_globresp_days,         &
    l_som_capacitance,                                                         &
    l_som_gravity,                                                             &
    l_som_rhizo_mfp,                                                           &
    som_gl_max, light_curvature_fvcb, ximpair_frozen_frac,                     &
    som_psi_aprox_method, som_profit_model, som_psi_solver, som_ci_search,     &
    discrimination_model,                                                      &
    frac_min, frac_seed, pow, l_landuse, l_leaf_n_resp_fix, l_stem_resp_fix,   &
    l_nitrogen, l_vegcan_soilfx, l_trif_crop, l_trif_fire,                     &
    l_inferno, ignition_method, l_vegdrag_pft, l_rsl_scalar,                   &
    cd_leaf, c1_usuh, c2_usuh, c3_usuh, dsj_coef, dsv_coef, jv25_coef,         &
    act_j_coef, act_v_coef,                                                    &
    n_alloc_jmax, n_alloc_vcmax, n_day_photo_acclim,                           &
    vcmax_ontogeny, vcmax_ont_an_days, vcmax_ont_m, vcmax_ont_cn,              &
    vcmax_ont_resorb, vcmax_ont_an_ref, l_vcmax_ont_sen, leaf_turnover_model,  &
    stanton_leaf, photo_acclim_model, photo_act_model, photo_jv_model,         &
    photo_model, stomata_model, l_spec_veg_z0, l_limit_canhc,                  &
! Not used in the UM yet
    l_prescsow, l_recon,l_gleaf_fix,                                           &
    l_scale_resp_pm, l_use_pft_psi, fsmc_shape, l_croprotate,                  &
    l_trif_biocrop, l_ag_expand, l_sugar,                                      &
    ! RED variables
    l_red

!-----------------------------------------------------------------------------
! Items derived from namelist inputs
!-----------------------------------------------------------------------------
INTEGER :: i_veg_vn = imdi
    ! Switch to determine version of vegetation scheme
    ! Must be one of i_veg_vn_1b or i_veg_vn_2b

LOGICAL :: l_acclim = .FALSE.
    ! Indicates that both Farquhar photosynthesis and adaptation/acclimation
    ! are selected.  Used to make flow control in the UM simpler and safer.

LOGICAL :: l_crop = .FALSE.
    ! Indicates if the crop model is on
    ! This is derived from the value of ncpft

LOGICAL :: l_fapar_diag = .FALSE.
    ! Only true if fapar or apar is in one of the output profiles

LOGICAL :: l_fao_ref_evapotranspiration = .FALSE.
    ! Only true if fao_et0 is in one of the output profiles

LOGICAL :: l_photo_diag = .FALSE.
    ! Only true if vcmax, jmax, anetc, anetl_top or anetl_bot is in one of
    ! the output profiles (canopy_diag_mod)
    !
    ! MDK, 30/10/26

LOGICAL :: l_lambda_diag = .FALSE.
    ! Only true if lambda_eff_pft is in one of the output profiles: the
    ! stomatal optimiser then works out the marginal water price dA/dE at
    ! its optimum (two more evaluations per point)
    !
    ! MDK, 05/11/26

LOGICAL :: l_tleaf_dt_diag = .FALSE.
    ! Only true if t_leaf_dt_pft is in one of the output profiles: sf_stom
    ! then does one more leaf energy balance update after the last pass to
    ! measure how far the leaf temperatures are from converged
    !
    ! MDK, 11/12/26

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='JULES_VEGETATION_MOD'

CONTAINS


#if !defined(RIVERS_ONLY)
SUBROUTINE check_jules_vegetation()

USE ereport_mod, ONLY: ereport

USE jules_surface_types_mod, ONLY: npft, ncpft, nnpft

USE jules_surface_mod, ONLY: l_aggregate

USE jules_print_mgr, ONLY: jules_message, jules_print

!-----------------------------------------------------------------------------
! Description:
!   Checks JULES_VEGETATION namelist for consistency and calculates some
!   derived values.
!
! Code Owner: Please refer to ModuleLeaders.txt
! This file belongs in TECHNICAL
!
! Code Description:
!   Language: Fortran 90.
!   This code is written to JULES coding standards v1.
!-----------------------------------------------------------------------------

IMPLICIT NONE


!-----------------------------------------------------------------------------
! The cuticular leak: 0 none, 1 daylight only, 2 day and night. The two
! logicals the code tests are derived from it.
!
! MDK, 04/11/26
!-----------------------------------------------------------------------------
IF ( som_cuticular_leak < 0 .OR. som_cuticular_leak > 2 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_cuticular_leak should be 0 (no leak), 1 (daylight) '   //  &
               'or 2 (day and night)')
END IF
l_som_cuticular_loss     = som_cuticular_leak > 0
l_som_cuticular_day_only = som_cuticular_leak == 1

!-----------------------------------------------------------------------------
! The stomatal scheme: stomata_model is the switch; derive the internal
! leaf_flux_mod and som_profit_model from it. The namelist form
! leaf_flux_mod = 2 with som_profit_model stops the run.
!-----------------------------------------------------------------------------
IF ( som_profit_model /= imdi ) THEN
  ! MDK, 25/10/26
  errcode = -101 ! warning
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_profit_model is set from stomata_model; the namelist ' //  &
               'value is ignored.')
END IF
som_profit_model = profit_max_profit_model
SELECT CASE ( stomata_model )
CASE ( stomata_profit_max, stomata_sox_opt, stomata_cmax, stomata_cgain,       &
       stomata_supply_loss, stomata_cap, stomata_pm2 )
  leaf_flux_mod = leaf_flux_stom_opt
  IF ( stomata_model == stomata_pm2 ) THEN
    ! MDK, 22/10/26
    som_profit_model = pm2_profit_model
  ELSE IF ( stomata_model == stomata_cap ) THEN
    ! CAP is the nonstomatal limitation without a stomatal cost.
    som_profit_model = cap_profit_model
    l_som_nsl = .TRUE.
  ELSE IF ( stomata_model == stomata_profit_max ) THEN
    som_profit_model = profit_max_profit_model
  ELSE IF ( stomata_model == stomata_cmax ) THEN
    som_profit_model = cmax_profit_model
  ELSE IF ( stomata_model == stomata_cgain ) THEN
    som_profit_model = cgain_profit_model
  ELSE IF ( stomata_model == stomata_supply_loss ) THEN
    som_profit_model = supply_loss_model
  ELSE
    som_profit_model = sox_opt_profit_model
  END IF
CASE ( stomata_jacobs, stomata_medlyn, stomata_sox_analytical )
  IF ( leaf_flux_mod == leaf_flux_stom_opt ) THEN
    ! The form leaf_flux_mod = 2 with som_profit_model is retired.
    !
    ! MDK, 24/10/26
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 "leaf_flux_mod = 2 is retired: set stomata_model " //         &
                 "instead (som_profit_model 1 -> 4 profit max, 2 -> 5 " //     &
                 "SOX_opt, 4 -> 6 CMax, 5 -> 7 CGain, 6 -> 10 CAP, " //        &
                 "7 -> 11 ProfitMax2)")
  ELSE
    leaf_flux_mod = leaf_flux_fsmc
  END IF
CASE DEFAULT
  ! Reported below.
END SELECT

! som_gl_max is in m/s (0.02 m/s is about 0.8 mol m-2 s-1). A value above
! 0.1 m/s is most likely in mol m-2 s-1, which in m/s turns the cap off.
!
! MDK, 25/10/26
IF ( leaf_flux_mod == leaf_flux_stom_opt .AND. som_gl_max > 0.1 ) THEN
  errcode = -101 ! warning
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_gl_max is in m/s (default 0.02, ~0.8 mol m-2 s-1); ' //    &
               'the value set looks like mol m-2 s-1.')
END IF

! Phenology or TRIFFID cannot be used with the aggregate surface scheme
IF ( l_aggregate .AND. (l_phenol .OR. l_triffid) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Phenology or TRIFFID cannot be used with the ' //              &
               'aggregated surface scheme (i.e. l_aggregate = true)')
END IF

! Check that phenol_period is specified if phenology is on
IF ( l_phenol .AND. phenol_period < 0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Phenology is on but phenol_period is not given')
END IF

! Same for triffid_period if TRIFFID is on
IF ( l_triffid .AND. triffid_period < 0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'TRIFFID is on but triffid_period is not given')
END IF

! Check options that depend on TRIFFID if it is not enabled
IF ( .NOT. l_triffid .AND. ANY( [ l_veg_compete, l_trif_eq, l_landuse,         &
   l_ht_compete, l_nitrogen, l_trif_crop, l_trif_fire, l_trif_biocrop,         &
   l_ag_expand ] ) ) THEN
  errcode = 101
  WRITE(jules_message,'(A,8(1x,L1))')                                          &
     'These should be false when l_triffid = F: l_veg_compete, ' //            &
     'l_trif_eq, l_landuse, l_ht_compete, l_nitrogen, l_trif_crop, ' //        &
     'l_trif_fire, l_trif_biocrop, l_ag_expand = ', l_veg_compete, l_trif_eq,  &
     l_landuse, l_ht_compete, l_nitrogen, l_trif_crop, l_trif_fire,            &
     l_trif_biocrop, l_ag_expand
  CALL ereport( "check_jules_vegetation", errcode, jules_message )
END IF

! Always make sure that a veg version is selected
! If TRIFFID is on, select interactive veg, otherwise select fixed veg
i_veg_vn = i_veg_vn_1b
IF ( l_triffid ) THEN
  i_veg_vn = i_veg_vn_2b
END IF

! Check can_model and can_rad_mod are suitable
IF ( can_model < 1 .OR. can_model > 4 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'can_model should be in range 1 to 4')
END IF

IF ( can_model == 4 .AND. l_aggregate ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'can_model=4 cannot be used with the aggregated ' //            &
               'surface scheme')
END IF

SELECT CASE ( can_rad_mod )
CASE ( 1, 5, 6 )
  ! These are valid, so nothing to do.
CASE ( 4 )
  ! can_rad_mod = 4 only has the fsmc leaf path (sf_stom calls leaf() for
  ! every layer): with a stomatal optimisation model it would silently run
  ! fsmc instead.
  !
  ! MDK, 18/10/26
  IF ( leaf_flux_mod == leaf_flux_stom_opt ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'can_rad_mod=4 has no stomatal optimisation: '             // &
                 'stomata_model=4 to 7 or 9 to 11 needs can_rad_mod=1, 5, ' // &
                 '6 or 7')
  END IF
CASE ( 7 )
  ! Two-leaf (sunlit/shaded big-leaf) canopy: stomatal optimisation only.
  IF ( leaf_flux_mod /= leaf_flux_stom_opt ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'can_rad_mod=7 requires stomata_model=4 to 7 or 9 to 11')
  END IF
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'can_rad_mod should be 1, 4, 5, 6 or 7')
END SELECT

! Check that the leaf_flux_mod is suitable. JBaguley
SELECT CASE( leaf_flux_mod)
CASE ( 1, 2)
  ! Valid values
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_flux_mod should be 1 or 2')
END SELECT

! Check that the som_base_parm is suitable. JBaguley
! Only 1 (Ci) is implemented: 2 (psi) only prints a message in stom_opt_mod
! and leaves every point closed.
!
! MDK, 22/10/26
SELECT CASE( som_base_parm)
CASE ( som_base_parm_ci )
  ! Valid values
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_base_parm should be 1 (2, psi, is not implemented)')
END SELECT

! Check that the som_n_sample is suficently large. JBaguley
IF (som_n_sample < 10) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_n_sample should be grater than or equal to 10')
END IF

! Check that the bounded-search golden-section iteration count is sufficiently
! large (at least 1 iteration to refine past the initial two-point bracket).
IF (som_n_ci_golden_iter < 1) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_n_ci_golden_iter should be greater than or equal to 1')
END IF

! Retired inputs: setting l_som_fast or som_psi_aprox_method stops the run.
!
! MDK, 24/10/26
IF ( som_psi_aprox_method /= imdi ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               "som_psi_aprox_method is retired: use som_psi_solver " //       &
               "(same values)")
END IF
IF ( l_som_fast ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               "l_som_fast is retired: use som_ci_search = 2 and " //          &
               "som_psi_solver = 3")
END IF

! Check that the som_psi_solver is suitable. JBaguley
SELECT CASE( som_psi_solver )
CASE ( psi_solver_newton, psi_solver_lut )
  ! Valid values
CASE ( 1 )
  ! RETIRED: the Taylor series solver.
  !
  ! MDK, 25/10/26
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
     'som_psi_solver = 1 (Taylor) is retired: use 2 (Newton) or 3 ' //         &
     '(lookup table); utils/upgrade_nml_gce.py converts it')
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
     'som_psi_solver should be Newton-Raphson (2) or lookup table (3)')
END SELECT

! Check that the som_ci_search is suitable.
SELECT CASE( som_ci_search )
CASE ( som_ci_flat, som_ci_bounded )
  ! Valid values
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
     'som_ci_search should be flat (1) or bounded (2)')
END SELECT

! Check that the discrimination_model is suitable.
SELECT CASE( discrimination_model )
CASE ( discrimination_off, discrimination_simple, discrimination_photoresp )
  ! Valid values
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
     'discrimination_model should be off (0), simple (1) or ' //               &
     'photorespiration (2)')
END SELECT

! Check that the som_profit_model is suitable. JBaguley
SELECT CASE( som_profit_model)
CASE ( profit_max_profit_model, sox_opt_profit_model, cmax_profit_model,       &
       cgain_profit_model, cap_profit_model, pm2_profit_model )
  ! Valid values
CASE ( supply_loss_model )
  ! Valid only as set from stomata_model = 9 (above).
  IF ( stomata_model /= stomata_supply_loss ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'som_profit_model = 3 is set by stomata_model = 9')
  END IF
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_profit_model should be profit max (1), SOX (2), ' //       &
               'CMax (4), CGain (5), CAP (6) or ProfitMax2 (7)')
END SELECT

! CMax and CGain: absolute-carbon profit on the bounded Ci search (no
! flat-grid or fast-path variant: the cost does not vanish where the
! profit max's does).
IF ( ( stomata_model == stomata_cmax .OR. stomata_model == stomata_cgain       &
       .OR. stomata_model == stomata_cap .OR. stomata_model == stomata_pm2 )   &
     .AND. ( som_base_parm /= som_base_parm_ci .OR.                            &
             som_ci_search /= som_ci_bounded ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'stomata_model = 6 (CMax), 7 (CGain), 10 (CAP) or 11 ' //       &
               '(ProfitMax2) requires som_base_parm = 1 and ' //               &
               'som_ci_search = 2')
END IF
! Coupled transpiration in the optimisation: big leaf and two-leaf only (the
! multilayer canopy keeps the fixed-deficit E).
! It is on by default, so elsewhere it is turned off rather than an error.
!
! MDK, 15/11/26
IF ( l_som_coupled_e .AND. ( leaf_flux_mod /= leaf_flux_stom_opt .OR.          &
                             ( can_rad_mod /= 1 .AND. can_rad_mod /= 7 ) ) )   &
  THEN
  l_som_coupled_e = .FALSE.
  ! Say so only for a stomatal optimisation run (it is on by default).
  IF ( leaf_flux_mod == leaf_flux_stom_opt )                                   &
    CALL jules_print('check_jules_vegetation',                                 &
                     'Coupled transpiration (l_som_coupled_e) is off: it ' //  &
                     'applies only to stomata_model = 4 to 7 or 9 to 11 ' //   &
                     'with can_rad_mod 1 or 7')
END IF
! Supply-loss stomata: the profit-max hydraulics, on the Ci axis.
IF ( stomata_model == stomata_supply_loss .AND.                                &
     som_base_parm /= som_base_parm_ci ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'stomata_model = 9 (supply-loss) requires som_base_parm = 1')
END IF
! The loss rule needs the supply function and its slope k = -dE/dpsi_leaf
! consistently.
IF ( stomata_model == stomata_supply_loss .AND.                                &
     som_psi_solver /= psi_solver_newton .AND.                                 &
     som_psi_solver /= psi_solver_lut ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'stomata_model = 9 (supply-loss) requires som_psi_solver = ' // &
               '2 or 3 (3, the lookup table, recommended)')
END IF

! Check that the photosynthesis option is reasonable.
SELECT CASE ( photo_model )
CASE ( photo_collatz, photo_farquhar, photo_sox_collatz, photo_johnson )
  ! These are valid, nothing more to do.
CASE DEFAULT
  errcode = 101  !  a fatal error
  CALL ereport("check_jules_vegetation", errcode,                              &
               "Invalid value given for photo_model.")
END SELECT

!-----------------------------------------------------------------------------
! Check options for the Farquhar model. Johnson-Berry uses the same
! parameters and options.
!-----------------------------------------------------------------------------
IF (  photo_model == photo_farquhar .OR. photo_model == photo_johnson ) THEN

  IF ( light_curvature_fvcb <= 0.0 .OR. light_curvature_fvcb > 1.0 ) THEN
    errcode = 101  !  a fatal error
    CALL ereport("check_jules_vegetation", errcode,                            &
                 "light_curvature_fvcb must be > 0 and <= 1")
  END IF

  ! The Farquhar model of photosynthesis has only been coded for certain
  ! values of can_rad_mod.
  SELECT CASE ( can_rad_mod )
  CASE ( 1, 5, 6, 7 )
    ! These are supported, nothing more to do.
  CASE DEFAULT
    errcode = 101  !  a fatal error
    CALL ereport("check_jules_vegetation", errcode,                            &
                 "Farquhar model can only be used with can_rad_mod =1, 5, " // &
                 "6 or 7.")
  END SELECT

  ! Check that the option for acclimation of photosynthesis is reasonable.
  SELECT CASE ( photo_acclim_model )
  CASE ( 0 )
    ! This is valid, nothing more to do.
  CASE ( photo_adapt, photo_acclim, photo_adapt_acclim )
    ! Set a switch to indicate to the UM that extra input fields are needed.
    l_acclim = .TRUE.
  CASE DEFAULT
    errcode = 101  !  a fatal error
    CALL ereport("check_jules_vegetation", errcode,                            &
                 "Invalid value given for photo_acclim_model.")
  END SELECT

  !---------------------------------------------------------------------------
  ! Check that the option for acclimation of activation energies is reasonable.
  !---------------------------------------------------------------------------
  SELECT CASE ( photo_act_model )
  CASE ( photo_act_pft )
    ! This is valid, nothing more to do.
  CASE ( photo_act_gb )
    IF ( photo_acclim_model == 0 ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "This value of photo_act_model is not permitted with " //   &
                   "photo_acclim_model == 0.")
    END IF
  CASE DEFAULT
    errcode = 101  !  a fatal error
    CALL ereport("check_jules_vegetation", errcode,                            &
                 "Invalid value given for photo_act_model.")
  END SELECT

  !---------------------------------------------------------------------------
  ! Check that the option for variation of J25:V25 is reasonable.
  !---------------------------------------------------------------------------
  ! First we check that we recognise the given value, then we check it is
  ! allowed with the given configuration.
  SELECT CASE ( photo_jv_model )
  CASE ( jv_scale, jv_ntotal )

    ! These are valid. Check the value is allowed with this configuration.
    SELECT CASE ( photo_acclim_model )
    CASE ( 0 )
      ! Without adaptation or acclimation, all variation must come from J25.
      IF ( photo_jv_model /= jv_scale ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "This value of photo_jv_model cannot be used with " //    &
                     "this configuration.")
      END IF
    CASE DEFAULT
      ! With adaptation or acclimation, all values of photo_jv_model are
      ! allowed. ! Nothing more to do.
    END SELECT  !  photo_acclim_model

    !-------------------------------------------------------------------------
    ! Check that any further parameter values related to photo_jv_model
    ! have been provided.
    !-------------------------------------------------------------------------
    IF ( photo_jv_model == jv_ntotal ) THEN
      IF ( ABS( n_alloc_jmax - rmdi ) < EPSILON(rmdi) ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "n_alloc_jmax needs to be specified.")
      END IF
      IF ( ABS( n_alloc_vcmax - rmdi ) < EPSILON(rmdi) ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "n_alloc_vcmax needs to be specified.")
      END IF
    END IF  !  photo_jv_model

  CASE DEFAULT
    errcode = 101  !  a fatal error
    CALL ereport("check_jules_vegetation", errcode,                            &
                 "Invalid value given for photo_jv_model.")

  END SELECT  !  photo_jv_model

  !---------------------------------------------------------------------------
  ! Check parameters that are used for both adaptation and acclimation.
  !---------------------------------------------------------------------------
  SELECT CASE ( photo_acclim_model )
  CASE ( photo_adapt, photo_acclim, photo_adapt_acclim )
    IF ( ANY(ABS( dsj_coef - rmdi ) < EPSILON(rmdi)) ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "dsj_coef needs to be specified.")
    END IF
    IF ( ANY(ABS( dsv_coef - rmdi ) < EPSILON(rmdi)) ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "dsv_coef needs to be specified.")
    END IF
    IF ( ANY(ABS( jv25_coef - rmdi ) < EPSILON(rmdi)) ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "jv25_coef needs to be specified.")
    END IF

    ! Check that the base coefficients are all strictly positive.
    IF ( ANY([dsj_coef(1), dsv_coef(1), jv25_coef(1)] < EPSILON(rmdi)) ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "Acclimation base coefficients must be positive values.")
    END IF

    ! These params are only needed for the gridbox activation energies model.
    IF ( photo_act_model == photo_act_gb ) THEN
      IF ( ANY(ABS( act_j_coef - rmdi ) < EPSILON(rmdi)) ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "act_j_coef needs to be specified.")
      END IF
      IF ( ANY(ABS( act_v_coef - rmdi ) < EPSILON(rmdi)) ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "act_v_coef needs to be specified.")
      END IF
      ! Check that the base coefficients are all strictly positive.
      IF ( ANY([act_j_coef(1), act_v_coef(1)] < EPSILON(rmdi)) ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "Acclimation base coefficients must be positive values.")
      END IF
    END IF

  END SELECT  !  photo_acclim_model

  !---------------------------------------------------------------------------
  ! When running with adaptation-only or acclimation-only, check that the
  ! coefficients NOT in use are set to zero.
  ! ---------------------------------------------------------------------------
  SELECT CASE ( photo_acclim_model )
  CASE ( photo_adapt )

    IF ( ANY(ABS([dsj_coef(3), dsv_coef(3), jv25_coef(3)])                     &
             > EPSILON(rmdi)) ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "Acclimation coefficients must all be zero.")
    END IF

    IF ( photo_act_model == photo_act_gb ) THEN
      IF ( ANY(ABS([act_j_coef(3), act_v_coef(3)]) > EPSILON(rmdi)) ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "Acclimation coefficients must all be zero.")
      END IF
    END IF

  CASE ( photo_acclim )

    IF ( ANY(ABS([dsj_coef(2), dsv_coef(2), jv25_coef(2)])                     &
             > EPSILON(rmdi)) ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "Adaptation coefficients must all be zero.")
    END IF

    IF ( photo_act_model == photo_act_gb ) THEN
      IF ( ANY(ABS([act_j_coef(2), act_v_coef(2)]) > EPSILON(rmdi)) ) THEN
        errcode = 101  !  a fatal error
        CALL ereport("check_jules_vegetation", errcode,                        &
                     "Adaptation coefficients must all be zero.")
      END IF
    END IF

  CASE ( photo_adapt_acclim )
    ! No checks necessary.

  END SELECT  !  photo_acclim_model

  !---------------------------------------------------------------------------
  ! Check parameters that are used for acclimation (but not for adaptation).
  !---------------------------------------------------------------------------
  IF ( photo_acclim_model == photo_acclim .OR.                                 &
       photo_acclim_model == photo_adapt_acclim ) THEN

    IF ( ABS( n_day_photo_acclim - rmdi ) < EPSILON(rmdi) ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "n_day_photo_acclim needs to be specified.")
    END IF
    ! Check that the acclimation timescale is long enough to avoid problems
    ! when it appears in the denominator.  This timescale is typically tens of
    ! days, so set 1 day as a hard lower bound.
    IF ( n_day_photo_acclim < 1.0 ) THEN
      errcode = 101  !  a fatal error
      CALL ereport("check_jules_vegetation", errcode,                          &
                   "n_day_photo_acclim must not be less than 1.0 days.")
    END IF
  END IF  !  photo_acclim_model == photo_acclim

END IF  !  photo_model == photo_farquhar or photo_johnson

! Leaf dark respiration (leaf_resp_model), for every photosynthesis model.
! Option 2 needs the growth temperature, held with the acclimation fields
! (l_acclim).
!
! MDK, 16/11/26
IF ( leaf_resp_model < leaf_resp_jules .OR.                                    &
     leaf_resp_model > leaf_resp_globresp ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               "leaf_resp_model must be 0, 1 or 2")
END IF

! The acclimation of the leaf heat thresholds needs the growth temperature
! too.
!
! MDK, 17/12/26
IF ( l_heat_acclim .AND. .NOT. l_phen_heat ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               "l_heat_acclim needs l_phen_heat=T")
END IF

IF ( leaf_resp_model == leaf_resp_globresp .OR. l_heat_acclim ) THEN
  l_acclim = .TRUE.

  IF ( rd_globresp_days < 1.0 ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 "rd_globresp_days must not be less than 1.0 days.")
  END IF
END IF

! Check that the stomatal conductance model is reasonable.
SELECT CASE ( stomata_model )
CASE ( stomata_jacobs, stomata_medlyn, stomata_sox_analytical,                 &
       stomata_profit_max, stomata_sox_opt, stomata_cmax, stomata_cgain,       &
       stomata_supply_loss, stomata_cap, stomata_pm2 )
  ! These are valid, so nothing to do.
CASE ( 8 )
  ! RETIRED: DESICA.
  !
  ! MDK, 04/11/26
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
     'stomata_model = 8 (DESICA) was removed: its code is on git ' //          &
     'branch desica (at fbaa865)')
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               "Invalid value for stomata_model" )
END SELECT

IF ( l_triffid .AND. ( .NOT. l_phenol ) ) THEN
  errcode = -105 ! warning
  CALL ereport("check_jules_vegetation", errcode,                              &
               "When triffid is on, l_phenol=T is recommended. You " //        &
               "have set l_phenol=F. The LAI will be set to the " //           &
               "balanced LAI.")
END IF

! Check triffid-crop options are sensible
IF ( l_trif_crop .AND. l_trif_eq ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'trif_crop and trif_eq are incompatible')
END IF

IF ( l_trif_biocrop .AND. ( .NOT. l_trif_crop) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'trif_biocrop requires trif_crop')
END IF

IF ( l_ag_expand .AND. ( .NOT. (l_trif_crop .AND. l_landuse) ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'ag_expand requires l_trif_crop and l_landuse')
END IF


IF (l_veg_compete .AND. ( .NOT. l_ht_compete ) .AND. ( nnpft /= 5 )) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_ht_compete=F requires 5 natural PFTs: ' //                   &
               'BT, NT, C3, C4, SH')
END IF

! Check crop options are sensible
l_crop = ncpft > 0

IF ( l_crop .AND. l_triffid ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Crop model and triffid are incompatible')
END IF

IF ( l_aggregate .AND. l_crop ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Crop model cannot be used with the aggregated surface ' //     &
               'scheme (i.e. l_aggregate = true)')
END IF

IF ( .NOT. l_crop ) THEN
  ! Note that in the UM, since ncpft_max = 0, l_crop is always .FALSE. and hence
  ! l_prescsow is .FALSE.
  l_prescsow = .FALSE.
  l_croprotate = .FALSE.
END IF

IF ( l_croprotate .AND. .NOT. l_prescsow) THEN
  ! Check that l_prescsow is T when l_croprotate is T
  ! Highlight that prescribed frac should also be provided
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_croprotate=T requires l_prescsow=T, ' //                     &
               'prescribed fractions and crop model to be active')
END IF

! Check a suitable ignition_method was given
IF ( ignition_method /= ignition_constant .AND.                                &
     ignition_method /= ignition_vary_natural .AND.                            &
     ignition_method /= ignition_vary_natural_human ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'ignition_method must be 1, 2 or 3')
END IF

IF ( fsmc_shape == 1 .AND. .NOT. l_use_pft_psi ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'fsmc_shape=1 requires l_use_pft_psi=T ')
END IF

! Plant capacitance without the segments: the store sits at the stem node,
! so the plant is given the three segments, all on the PFT curve, with the
! whole-plant damage on all three (l_som_seg_whole; pftparm checks the
! segment curves are not set). The checks below then apply as with
! l_som_plant_segments.
!
! MDK, 26/10/26
l_som_seg_whole = .NOT. l_som_plant_segments .AND.                             &
                  ( l_som_capacitance .OR. l_som_cuticular_loss ) .AND.        &
                  leaf_flux_mod == leaf_flux_stom_opt
IF ( l_som_seg_whole ) THEN
  l_som_plant_segments = .TRUE.
  IF ( l_ximpair_seg_memory ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'l_ximpair_seg_memory needs l_som_plant_segments=T: with ' // &
                 'the segments off the plant capacitance uses the '          // &
                 'whole-plant damage')
  END IF
  errcode = -101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Plant capacitance with l_som_plant_segments=F: root, stem ' // &
               'and leaf segments on the PFT curve, whole-plant damage')
END IF

! Segments with the multilayer canopy (can_rad_mod 5, 6): each leaf's
! parallel path is root, stem and leaf in series.
!
! MDK, 23/10/26
IF ( l_som_plant_segments .AND. ( leaf_flux_mod /= leaf_flux_stom_opt .OR.     &
                                  ( som_psi_solver /= psi_solver_newton .AND.  &
                                    som_psi_solver /= psi_solver_lut ) .OR.    &
                                  can_rad_mod == 4 ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_plant_segments requires stomata_model=4 to 7 or ' //    &
               '9 to 11, ' //                                                  &
               'som_psi_solver=2 or 3 and can_rad_mod=1, 5, 6 or 7')
END IF
! kplant_model 1 needs the segments (which imply the profit-max path and
! not can_rad_mod 4, checked above).
!
! MDK, 04/11/26
IF ( ( kplant_model /= kplant_model_param .AND.                                &
       kplant_model /= kplant_model_ground ) .OR.                              &
     ( kplant_model == kplant_model_ground .AND.                               &
       .NOT. l_som_plant_segments ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'kplant_model must be 0, or 1 with l_som_plant_segments=T')
END IF

! The plant water store and its target on the transpiration.
!
! MDK, 23/10/26
l_som_capacitance_on = ( l_som_capacitance .OR. l_som_cuticular_loss ) .AND.   &
                       leaf_flux_mod == leaf_flux_stom_opt
IF ( l_som_capacitance .AND. leaf_flux_mod /= leaf_flux_stom_opt ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_capacitance requires the stomatal optimisation')
END IF
IF ( l_som_capacitance_on .AND. can_rad_mod == 4 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Plant capacitance (l_som_capacitance or ' //                   &
               'som_cuticular_leak > 0) is not available with can_rad_mod = 4')
END IF
! The plant capacitance store sits at the stem node of the plant segments
! (given on the PFT curve when l_som_plant_segments is off, above),
! seen by the optimiser (its flow out held fixed in each pass of the
! search). It is coded for the stomatal models on the plant hydraulics
! (stomata_model = 4 to 7, 9 to 11) with the root, stem and leaf segments
! and the Newton or lookup-table solver, the bounded Ci search and the
! big-leaf, multilayer and two-leaf canopies (with or without the cuticular
! loss).
!
! MDK, 15/11/26
IF ( l_som_capacitance_on ) THEN
  IF ( .NOT. l_som_plant_segments .OR.                                         &
       ( som_psi_solver /= psi_solver_newton .AND.                             &
         som_psi_solver /= psi_solver_lut ) ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'Plant capacitance (l_som_capacitance or ' //                 &
                 'som_cuticular_leak > 0) requires l_som_plant_segments ' //   &
                 'and som_psi_solver = 2 (Newton) or 3 (lookup table)')
  END IF
  IF ( can_rad_mod /= 1 .AND. can_rad_mod /= 5 .AND. can_rad_mod /= 6 .AND.   &
       can_rad_mod /= 7 ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'Plant capacitance (l_som_capacitance or ' //                 &
                 'som_cuticular_leak > 0) is only coded for can_rad_mod = ' // &
                 '1, 5, 6 or 7')
  END IF
  IF ( som_ci_search /= som_ci_bounded ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'Plant capacitance (l_som_capacitance or ' //                 &
                 'som_cuticular_leak > 0) requires som_ci_search = 2 ' //      &
                 '(bounded)')
  END IF
END IF

! The stomatal optimisation's leak also runs with the multilayer canopy
! (can_rad_mod 5, 6).
!
! MDK, 04/11/26
IF ( l_som_cuticular_loss .AND.                                                &
     ( leaf_flux_mod /= leaf_flux_stom_opt .OR. can_rad_mod == 4 ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_cuticular_leak > 0 requires the stomatal optimisation ' // &
               '(stomata_model=4 to 7 or 9 to 11) and can_rad_mod=1, 5, 6 or 7')
END IF

! The shared root and stem: the two-leaf canopy under the stomatal
! optimisation, with the segments, the Newton or lookup-table solver (whose
! segment chains carry the other class's flow) and the bounded Ci search
! (whose cost reference it sets).
!
! MDK, 31/10/26
IF ( l_som_shared_stem .AND.                                                   &
     ( can_rad_mod /= 7 .OR. leaf_flux_mod /= leaf_flux_stom_opt .OR.          &
       .NOT. l_som_plant_segments .OR.                                         &
       ( som_psi_solver /= psi_solver_newton .AND.                             &
         som_psi_solver /= psi_solver_lut ) .OR.                               &
       som_ci_search /= som_ci_bounded ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_shared_stem requires can_rad_mod = 7, the stomatal ' //  &
               'optimisation, l_som_plant_segments, som_psi_solver = 2 ' //    &
               'or 3, ' //                                                     &
               'som_ci_search = 2')
END IF

! The retired l_som_shared_gain: the whole-plant gain comes with
! l_som_shared_stem.
!
! MDK, 12/12/26
IF ( .NOT. l_som_shared_gain ) THEN
  errcode = -101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_shared_gain is retired and ignored: the whole-'  //      &
               'plant gain is part of l_som_shared_stem')
  l_som_shared_gain = .TRUE.
END IF

IF ( l_som_gravity .AND. leaf_flux_mod /= leaf_flux_stom_opt ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_gravity requires stomata_model=4 to 7 or 9 to 11')
END IF

IF ( l_som_supply_limit .AND. ( leaf_flux_mod /= leaf_flux_stom_opt .OR.       &
                                .NOT. l_use_pft_psi ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_supply_limit requires stomata_model=4 to 7 or 9 to ' //  &
               '11 and ' //                                                    &
               'l_use_pft_psi=T')
END IF

IF ( .NOT. l_som_closed_refix ) THEN
  errcode = -101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_closed_refix is retired and ignored: a leaf closed ' //  &
               'in daylight is always at its CO2 compensation point')
  l_som_closed_refix = .TRUE.
END IF

! The retired l_som_gain_gross selects som_gain_model = 2 where
! som_gain_model is left at its default.
!
! MDK, 15/11/26
IF ( l_som_gain_gross ) THEN
  errcode = -101

  IF ( som_gain_model == som_gain_net ) THEN
    som_gain_model = som_gain_gross
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'l_som_gain_gross is retired: som_gain_model set to 2 ' //    &
                 '(net photosynthesis plus dark respiration)')
  ELSE
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'l_som_gain_gross is retired and ignored: ' //                &
                 'som_gain_model is set')
  END IF

  l_som_gain_gross = .FALSE.
END IF

IF ( som_gain_model < som_gain_net .OR. som_gain_model > som_gain_gross ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'som_gain_model must be 0, 1 or 2')
END IF

IF ( l_som_root_supply ) THEN
  errcode = -101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_root_supply is retired and ignored: the soil-to-root ' //&
               'resistance is now always in series in the profit-max path')
  l_som_root_supply = .FALSE.
END IF

! The soil-to-root conductance in series (see l_som_rhizo_series) is part of
! the plant hydraulics of the profit max.
l_som_rhizo_series = ( leaf_flux_mod == leaf_flux_stom_opt )

! Hydraulic redistribution works on the soil-to-root link of the stomatal
! optimisation. It takes the root segment's curve, or without segments the
! PFT curve.
!
! MDK, 16/11/26
IF ( l_som_hydraulic_redistribution .AND. .NOT. l_som_rhizo_series ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_hydraulic_redistribution requires the stomatal ' //      &
               'optimisation (stomata_model = 4 to 7 or 9 to 11)')
END IF
! l_som_rhizo_mfp is retired (see its declaration).
!
! MDK, 23/10/26
IF ( l_som_rhizo_mfp ) THEN
  errcode = -101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_rhizo_mfp is retired and ignored: the soil-to-root ' //  &
               'link is linear (code kept on branch rhizo_mfp)')
  l_som_rhizo_mfp = .FALSE.
END IF

IF ( .NOT. l_root_mass_fixed .AND. root_mass_min <= 0.0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'root_mass_min must be > 0 (or set l_root_mass_fixed)')
END IF

! can_rad_mod 5 and 6: the multilayer canopy, a balance for every layer.
!
! MDK, 04/11/26
IF ( l_leaf_temp .AND. ( can_rad_mod < 5 .OR. can_rad_mod > 7 .OR.             &
                         leaf_flux_mod /= leaf_flux_stom_opt ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_leaf_temp is only coded for can_rad_mod=5, 6 or 7 with ' //  &
               'stomata_model=4 to 7 or 9 to 11')
END IF

IF ( l_leaf_temp .AND. leaf_shelter <= 0.0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_leaf_temp needs leaf_shelter > 0')
END IF


IF ( l_leaf_temp .AND. leaf_wind_ext < 0.0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_leaf_temp needs leaf_wind_ext >= 0')
END IF

IF ( l_leaf_temp .AND. leaf_width <= 0.0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_leaf_temp needs leaf_width > 0')
END IF

! MDK, 15/11/26
IF ( l_leaf_temp .AND. can_rad_mod == 7 .AND.                                  &
     ( leaf_flux_mod /= leaf_flux_stom_opt .OR.                                &
       som_ci_search /= som_ci_bounded ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_leaf_temp in the two-leaf canopy (can_rad_mod = 7) ' //      &
               'needs stomatal optimisation with the bounded Ci search ' //    &
               '(som_ci_search = 2)')
END IF

IF ( ximpair_stomatal_response /= ximpair_damage_lowers_psi_leaf .AND.         &
     ximpair_stomatal_response /= ximpair_damage_lowers_e ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'ximpair_stomatal_response should be 0 (damage lowers ' //      &
               'psi_leaf) or 1 (damage lowers E)')
END IF
IF ( ximpair_stomatal_response == ximpair_damage_lowers_e .AND.                &
     som_ci_search /= som_ci_bounded ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'ximpair_stomatal_response = 1 is coded for som_ci_search ' //  &
               '= 2 only')
END IF

! Vcmax dynamics during ontogeny. The one-way senescence of PFTs with
! budburst (l_vcmax_ont_sen) acts in phenol, so it needs l_phenol
! (pftparm_io checks it there).
!
! MDK, 09/12/26
SELECT CASE ( vcmax_ontogeny )
CASE ( vcmax_ontogeny_off )
  ! Nothing to check.
CASE ( vcmax_ontogeny_on )
  IF ( can_rad_mod == 4 ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'vcmax_ontogeny = 1 requires can_rad_mod=1, 5, 6 or 7')
  END IF

  IF ( vcmax_ont_an_days < 1.0 .OR. vcmax_ont_m < 0.0 .OR.                     &
       vcmax_ont_cn < 0.0 .OR. vcmax_ont_resorb < 0.0 .OR.                     &
       vcmax_ont_resorb > 1.0 .OR. vcmax_ont_an_ref <= 0.0 ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'vcmax_ontogeny: vcmax_ont_an_days >= 1, ' //                 &
                 'vcmax_ont_m >= 0, vcmax_ont_cn >= 0, ' //                    &
                 '0 <= vcmax_ont_resorb <= 1, vcmax_ont_an_ref > 0')
  END IF
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Invalid value given for vcmax_ontogeny')
END SELECT

IF ( l_vcmax_ont_sen .AND. vcmax_ontogeny /= vcmax_ontogeny_on ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_vcmax_ont_sen requires vcmax_ontogeny = 1')
END IF

! Leaf turnover in proportion to growth: the signal is set at TRIFFID steps
! and acts in phenol. With l_nitrogen phenol sets the leaf litter from the
! change in phen alone, which would leave out the scaling.
! MDK, 18/12/26
SELECT CASE ( leaf_turnover_model )
CASE ( leaf_turnover_fixed )
  ! Nothing to check.
CASE ( leaf_turnover_gpp, leaf_turnover_store )
  IF ( .NOT. l_phenol .OR. .NOT. l_triffid .OR. l_trif_eq ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'leaf_turnover_model = 1 or 2 requires l_phenol and ' //      &
                 'dynamic TRIFFID (l_triffid, not l_trif_eq)')
  END IF

  IF ( leaf_turnover_model == leaf_turnover_store .AND.                        &
       .NOT. l_triffid_nsc ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'leaf_turnover_model = 2 requires l_triffid_nsc')
  END IF

  IF ( l_nitrogen ) THEN
    errcode = 101
    CALL ereport("check_jules_vegetation", errcode,                            &
                 'leaf_turnover_model = 1 or 2 does not work with l_nitrogen')
  END IF
CASE DEFAULT
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Invalid value given for leaf_turnover_model')
END SELECT

! The ontogeny's marginal gain raises Jmax and Vcmax by the same factor;
! Johnson-Berry holds Vqmax, a nonlinear function of Jmax, in jmax.
! MDK, 11/12/26
IF ( vcmax_ontogeny == vcmax_ontogeny_on .AND. photo_model == photo_johnson )  &
THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'vcmax_ontogeny = 1 does not work with photo_model = 4 ' //     &
               '(Johnson-Berry)')
END IF

! Johnson-Berry C3 leaves take the Farquhar path, so the factor scales Vcmax
! and Vqmax (held in jmax) as it scales Vcmax and Jmax. On the Collatz path
! (photo_model = 1) it scales Vcmax.
!
! MDK, 15/11/26
IF ( l_som_vcmax_psi .AND. ( ( stomata_model /= stomata_profit_max .AND.       &
                               stomata_model /= stomata_sox_opt .AND.          &
                               stomata_model /= stomata_cmax .AND.             &
                               stomata_model /= stomata_cgain .AND.            &
                               stomata_model /= stomata_supply_loss .AND.      &
                               stomata_model /= stomata_cap .AND.              &
                               stomata_model /= stomata_pm2 ) .OR.             &
                             photo_model == photo_sox_collatz ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_vcmax_psi requires stomata_model=4 to 7 or 9 to 11 ' //  &
               'and ' //                                                       &
               'photo_model=1, 2 or 4')
END IF

IF ( l_som_nsl .AND. ( ( stomata_model /= stomata_profit_max .AND.             &
                         stomata_model /= stomata_cap ) .OR.                   &
                       som_ci_search /= som_ci_bounded ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_nsl requires stomata_model=4 (or 10) and ' //            &
               'som_ci_search=2')
END IF

! The shape of the l_som_vcmax_psi factor.
!
! MDK, 19/12/26
IF ( vcmax_psi_model /= vcmax_psi_logistic .AND.                               &
     vcmax_psi_model /= vcmax_psi_linear ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'vcmax_psi_model must be 1 or 2')
END IF

IF ( .NOT. l_som_vcmax_psi .AND. vcmax_psi_model /= vcmax_psi_logistic ) THEN
  errcode = -101 ! warning
  CALL ereport("check_jules_vegetation", errcode,                              &
               'vcmax_psi_model has no effect without l_som_vcmax_psi')
END IF

! Both water limits on photosynthesis,
!
!   A = f_vcmax_down(psi_soil) * f_nsl(psi_leaf) * A0.
!
! Each is fitted on its own to the same kind of data, so together they
! count the drought limit about twice.
!
! MDK, 25/10/26
IF ( l_som_nsl .AND. l_som_vcmax_psi ) THEN
  errcode = -101 ! warning
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_som_nsl and l_som_vcmax_psi are both on: photosynthesis ' // &
               'is limited by soil and leaf water potential together; ' //     &
               'each was fitted alone.')
END IF

IF ( l_aggregate .AND. ANY(l_vegdrag_pft) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Vegetative drag scheme cannot be used with the ' //            &
               'aggregated surface scheme (i.e. l_aggregate = true)')
ELSE
  ! Copy the values for the given number of pfts across
  l_vegdrag_surft(1:npft) = l_vegdrag_pft(1:npft)
END IF

! Check crop options are sensible
IF ( l_crop .AND. l_red ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'Crop model and RED are incompatible')
END IF

IF ( l_red .AND. .NOT. l_triffid ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'RED needs to be run with l_triffid=T')
END IF

! TRIFFID storage pool and the stem's ring renewal it paces.
!
! MDK, 26/10/26
IF ( l_triffid_nsc .AND. l_triffid .AND. l_trif_eq ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_triffid_nsc is not coded for equilibrium TRIFFID ' //        &
               '(l_trif_eq=T)')
END IF
IF ( l_triffid_nsc .AND. l_sugar ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_triffid_nsc and l_sugar are two different NSC stores; ' //   &
               'use one')
END IF
! MDK, 18/10/26
IF ( l_ximpair_rec_leaf_turn .AND.                                             &
     .NOT. (l_triffid_nsc .AND. l_ximpair_seg_memory) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_ximpair_rec_leaf_turn needs the TRIFFID store and the '  //  &
               'per-segment memory (l_triffid_nsc, l_ximpair_seg_memory)')
END IF
! MDK, 21/10/26
IF ( l_trif_hydmort .AND. .NOT. l_triffid ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_trif_hydmort needs TRIFFID (l_triffid=T)')
END IF
IF ( l_trif_hydmort .AND. l_triffid .AND. l_trif_eq ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_trif_hydmort is not coded for equilibrium TRIFFID ' //       &
               '(l_trif_eq=T)')
END IF
IF ( l_nsc_wmax_norm .AND. .NOT. l_triffid_nsc ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_wmax_norm needs the TRIFFID store (l_triffid_nsc=T)')
END IF
! The sapwood pool and the additive recovery are forms of ring renewal.
! Both are on by default, so without ring renewal they are switched off
! here (no sapwood in the dumps).
!
! MDK, 30/10/26
IF ( .NOT. l_ximpair_rec_nsc ) THEN
  l_nsc_sapwood_pool  = .FALSE.
  l_nsc_ring_additive = .FALSE.
END IF
! The sink feedback needs the TRIFFID store.
!
! MDK, 31/10/26
IF ( l_nsc_sink_feedback .AND. .NOT. l_triffid_nsc ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_sink_feedback needs the TRIFFID store (l_triffid_nsc=T)')
END IF
! The ring cohorts follow the sapwood pool ring by ring, so they need it
! (and so ring renewal). The stem's recovery then follows from the rings,
! so the additive recovery (on by default) is switched off.
!
! MDK, 30/10/26
IF ( l_nsc_sapwood_rings .AND. .NOT. l_nsc_sapwood_pool ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_sapwood_rings needs ring renewal '                   //  &
               '(l_ximpair_rec_nsc=T) and the sapwood pool '               //  &
               '(l_nsc_sapwood_pool=T)')
END IF
IF ( l_nsc_sapwood_rings .AND. l_nsc_ring_additive ) THEN
  CALL jules_print('check_jules_vegetation',                                   &
                   'l_nsc_ring_additive is not used with the ring cohorts ' // &
                   '(l_nsc_sapwood_rings=T): the recovery follows from the '// &
                   'rings')
  l_nsc_ring_additive = .FALSE.
END IF
! The pipe-model target sets the heartwood formation of the sapwood pool.
!
! MDK, 30/10/26
IF ( l_nsc_pipe_target .AND. .NOT. l_nsc_sapwood_pool ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_pipe_target needs ring renewal '                     //  &
               '(l_ximpair_rec_nsc=T) and the sapwood pool '               //  &
               '(l_nsc_sapwood_pool=T)')
END IF
! Stem N from the sapwood pool: needs the pool and the trait physiology.
!
! MDK, 04/11/26
IF ( l_nsc_sapwood_n .AND.                                                     &
     (.NOT. l_nsc_sapwood_pool .OR. .NOT. l_trait_phys) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_sapwood_n needs l_nsc_sapwood_pool=T and '           //  &
               'l_trait_phys=T')
END IF

! The conductance from the sapwood area needs the pipe-model target, and
! the profit-max plant paths that kplant_model 1 scales.
!
! MDK, 12/12/26
IF ( l_nsc_k_sapwood .AND. .NOT. l_nsc_pipe_target ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_k_sapwood needs the pipe-model target '              //  &
               '(l_nsc_pipe_target=T)')
END IF
IF ( l_nsc_k_sapwood .AND. leaf_flux_mod /= leaf_flux_stom_opt ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_k_sapwood needs the stomatal optimisation')
END IF
! The heartwood rule and the response to damage: valid values, and what
! the Trugman response needs.
!
! MDK, 04/11/26
IF ( nsc_heartwood_model /= nsc_heartwood_fixed .AND.                          &
     nsc_heartwood_model /= nsc_heartwood_pipe ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'nsc_heartwood_model should be 0 (fixed rate) or 1 (pipe '  //  &
               'model)')
END IF
IF ( nsc_damage_response /= nsc_damage_none .AND.                              &
     nsc_damage_response /= nsc_damage_trugman ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'nsc_damage_response should be 0 (none) or 1 (Trugman)')
END IF
IF ( nsc_damage_response == nsc_damage_trugman .AND.                           &
     ( .NOT. l_nsc_sapwood_rings .OR. .NOT. l_nsc_pipe_target .OR.             &
       .NOT. l_phenol .OR. l_veg_compete .OR. .NOT. l_nsc_k_sapwood .OR.       &
       kplant_model /= kplant_model_ground ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'nsc_damage_response=1 needs l_nsc_sapwood_rings=T, '       //  &
               'l_nsc_pipe_target=T, l_phenol=T, l_veg_compete=F, '        //  &
               'l_nsc_k_sapwood=T and kplant_model=1')
END IF
! The rings are the stem's sapwood, so they need the stem's own damage
! (l_ximpair_seg_memory): without it the one whole-plant loss would put
! the leaf and root damage in the rings, and new wood would renew them.
!
! MDK, 04/11/26
IF ( l_nsc_sapwood_rings .AND. .NOT. l_ximpair_seg_memory ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_sapwood_rings needs l_ximpair_seg_memory=T')
END IF
! The water released by cavitation goes to the plant store and comes from
! the sapwood pool, and the stem's loss is the per-segment memory's.
!
! MDK, 12/11/26
IF ( l_ximpair_cav_water .AND. .NOT. ( l_triffid_nsc .AND.                     &
     l_ximpair_seg_memory .AND. ( l_som_capacitance .OR.                       &
     som_cuticular_leak > 0 ) ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_ximpair_cav_water needs l_triffid_nsc, '                 //  &
               'l_ximpair_seg_memory and the plant store')
END IF
! Ring ages need at least two rings: the new ring starts empty at the end
! of the ring year while last year's ring still conducts.
!
! MDK, 04/11/26
IF ( nsc_n_ring < 2 .OR. nsc_n_ring > 200 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'nsc_n_ring (number of ring cohorts) must be 2 to 200')
END IF
! The earlywood and latewood of the rings need the ring cohorts, and at
! least three of them: with two, the ring shift merges this year's ring
! with all the old wood, and the old earlywood then conducts as a new
! ring's until 31 December.
!
! MDK, 17/11/26
IF ( l_nsc_ring_earlywood .AND. .NOT. l_nsc_sapwood_rings ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_ring_earlywood needs the ring cohorts '              //  &
               '(l_nsc_sapwood_rings=T)')
END IF
IF ( l_nsc_ring_earlywood .AND. nsc_n_ring < 3 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_ring_earlywood needs nsc_n_ring >= 3: with fewer, '  //  &
               'this year''s ring merges with the old wood at the ring '   //  &
               'shift')
END IF
! The store pays the earlywood, so it needs the TRIFFID store.
!
! MDK, 17/11/26
IF ( l_nsc_ring_earlywood .AND. .NOT. l_triffid_nsc ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_nsc_ring_earlywood needs the TRIFFID store '             //  &
               '(l_triffid_nsc=T)')
END IF
! The dormant PFT's impairment follows the budburst gate of TRIFFID
! phenology.
!
! MDK, 16/11/26
IF ( l_ximpair_leafless_root_psi .AND. .NOT. l_phenol ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_ximpair_leafless_root_psi needs l_phenol=T '           //  &
               '(dormancy is '                                             //  &
               'the budburst gate of TRIFFID phenology)')
END IF
! A dormant PFT's root water potential falls steeply when the soil freezes,
! so the memory model needs its frozen-soil hold.
!
! MDK, 16/11/26
IF ( l_ximpair_leafless_root_psi .AND. .NOT. l_ximpair_frozen_hold ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_ximpair_leafless_root_psi needs '                        //  &
               'l_ximpair_frozen_hold=T (a frozen root zone must not '     //  &
               'damage a dormant PFT)')
END IF
IF ( l_phen_psi .AND. .NOT. l_phenol ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_phen_psi (drought leaf shedding) needs l_phenol=T')
END IF
! MDK, 09/11/26
! The retired l_ximpair_leaf_loss: stop rather than run without the cap
! that was asked for.
!
! MDK, 09/11/26
IF ( l_ximpair_leaf_loss ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_ximpair_leaf_loss is retired: for a canopy capped by '   //  &
               'the working xylem use nsc_damage_response=1')
END IF
IF ( l_phen_fuse .AND. .NOT. l_phenol ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_phen_fuse (leaves as hydraulic fuses) needs l_phenol=T')
END IF
IF ( l_phen_heat .AND. .NOT. l_phenol ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_phen_heat (leaf heat damage) needs l_phenol=T')
END IF
IF ( leaf_shed_combine < 0 .OR. leaf_shed_combine > 1 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_shed_combine must be 0 (smallest cap) or 1 (heat cap '//  &
               'times the others)')
END IF
IF ( heat_phen_temp < heat_temp_tstar .OR. heat_phen_temp > heat_temp_sun )    &
  THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'heat_phen_temp must be 0 (tstar), 1 (canopy leaf) or 2 '   //  &
               '(sunlit leaf)')
END IF
IF ( leaf_trim_model < leaf_trim_off .OR. leaf_trim_model > leaf_trim_on )     &
  THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_trim_model must be 0 (off), 1 (write out) or 2 (trim)')
END IF
IF ( leaf_trim_model /= leaf_trim_off .AND. can_rad_mod /= 5 .AND.             &
     can_rad_mod /= 6 .AND. can_rad_mod /= 7 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_trim_model needs the canopy layers (can_rad_mod = 5, '//  &
               '6 or 7)')
END IF
IF ( leaf_trim_model == leaf_trim_on .AND. .NOT. l_phenol ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_trim_model = 2 (canopy trimming) needs l_phenol=T')
END IF
IF ( leaf_trim_inc <= 0.0 .OR. leaf_trim_inc > 1.0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_trim_inc must be in (0, 1]')
END IF
IF ( leaf_trim_step_model /= leaf_trim_step_fixed .AND.                        &
     leaf_trim_step_model /= leaf_trim_step_prop ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_trim_step_model must be 0 (fixed) or 1 (proportional)')
END IF
IF ( leaf_trim_when /= leaf_trim_when_pft .AND.                                &
     leaf_trim_when /= leaf_trim_when_year ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_trim_when must be 0 (by PFT) or 1 (winter year end)')
END IF
IF ( leaf_trim_frac <= 0.0 .OR. leaf_trim_frac > 1.0 ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'leaf_trim_frac must be in (0, 1]')
END IF
IF ( l_leaf_trim_store .AND. ( leaf_trim_model /= leaf_trim_on .OR.            &
                               .NOT. l_triffid_nsc ) ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_leaf_trim_store needs leaf_trim_model = 2 and '         //   &
               'l_triffid_nsc=T')
END IF
IF ( l_ximpair_rec_nsc .AND. .NOT. l_triffid_nsc ) THEN
  errcode = 101
  CALL ereport("check_jules_vegetation", errcode,                              &
               'l_ximpair_rec_nsc needs the TRIFFID store (l_triffid_nsc=T)')
END IF

END SUBROUTINE check_jules_vegetation
#endif

SUBROUTINE print_nlist_jules_vegetation()

USE jules_print_mgr, ONLY: jules_print
USE jules_surface_types_mod, ONLY: npft

IMPLICIT NONE

CHARACTER(LEN=50000) :: lineBuffer

CALL jules_print('jules_vegetation_mod',                                       &
                 'Contents of namelist jules_vegetation')

WRITE(lineBuffer,*)' l_nrun_mid_trif = ', l_nrun_mid_trif
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_trif_init_accum = ', l_trif_init_accum
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_phenol = ',l_phenol
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_triffid = ',l_triffid
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_trif_eq = ',l_trif_eq
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_veg_compete = ',l_veg_compete
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_ht_compete = ',l_ht_compete
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_trif_crop = ',l_trif_crop
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_trif_biocrop = ',l_trif_biocrop
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_trif_fire = ',l_trif_fire
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_trait_phys = ',l_trait_phys
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_landuse = ',l_landuse
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_ag_expand = ',l_ag_expand
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_leaf_n_resp_fix = ',l_leaf_n_resp_fix
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_stem_resp_fix = ',l_stem_resp_fix
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_scale_resp_pm = ',l_scale_resp_pm
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_nitrogen = ',l_nitrogen
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_vegcan_soilfx = ',l_vegcan_soilfx
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' phenol_period = ',phenol_period
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' triffid_period = ',triffid_period
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_bvoc_emis = ',l_bvoc_emis
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_o3_damage = ',l_o3_damage
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_vegdrag_pft = ',l_vegdrag_pft(1:npft)
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_rsl_scalar = ',l_rsl_scalar
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' can_model = ',can_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' can_rad_mod = ',can_rad_mod
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' ilayers = ',ilayers
CALL jules_print('jules_vegetation_mod',lineBuffer)

!JBaguley
WRITE(lineBuffer,*) ' leaf_flux_mod = ', leaf_flux_mod
CALL jules_print('jules_vegetation_mod',lineBuffer)

!JBaguley
WRITE(lineBuffer,*) ' som_base_parm = ', som_base_parm
CALL jules_print('jules_vegetation_mod',lineBuffer)

!JBaguley
WRITE(lineBuffer,*) ' som_n_sample = ', som_n_sample
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' som_n_ci_golden_iter = ', som_n_ci_golden_iter
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' som_ci_search = ', som_ci_search
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' discrimination_model = ', discrimination_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_supply_limit = ', l_som_supply_limit
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_root_supply = ', l_som_root_supply
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_som_rhizo_series = ', l_som_rhizo_series
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_root_mass_fixed = ', l_root_mass_fixed
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' root_mass_min = ', root_mass_min
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_nsl = ', l_som_nsl
CALL jules_print('jules_vegetation_mod',lineBuffer)


WRITE(lineBuffer,*) ' l_som_vcmax_psi = ', l_som_vcmax_psi
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' vcmax_psi_model = ', vcmax_psi_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_leaf_temp = ', l_leaf_temp
CALL jules_print('jules_vegetation_mod',lineBuffer)

IF ( l_leaf_temp ) THEN
  WRITE(lineBuffer,*) ' leaf_width = ', leaf_width
  CALL jules_print('jules_vegetation_mod',lineBuffer)
  WRITE(lineBuffer,*) ' leaf_temp_iter = ', leaf_temp_iter
  CALL jules_print('jules_vegetation_mod',lineBuffer)
  WRITE(lineBuffer,*) ' l_leaf_temp_gc_eq = ', l_leaf_temp_gc_eq
  CALL jules_print('jules_vegetation_mod',lineBuffer)
  WRITE(lineBuffer,*) ' leaf_shelter = ', leaf_shelter
  CALL jules_print('jules_vegetation_mod',lineBuffer)
  WRITE(lineBuffer,*) ' leaf_wind_ext = ', leaf_wind_ext
  CALL jules_print('jules_vegetation_mod',lineBuffer)
END IF

WRITE(lineBuffer,*) ' l_som_plant_segments = ', l_som_plant_segments
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_seg_whole = ', l_som_seg_whole
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 26/10/26

WRITE(lineBuffer,*) ' kplant_model = ', kplant_model   ! MDK, 21/10/26
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_gain_gross = ', l_som_gain_gross
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' som_cuticular_leak = ', som_cuticular_leak
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 04/11/26

WRITE(lineBuffer,*) ' l_som_hydraulic_redistribution = ',                     &
  l_som_hydraulic_redistribution
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 15/11/26

WRITE(lineBuffer,*) ' l_som_shared_stem = ', l_som_shared_stem
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 30/10/26

WRITE(lineBuffer,*) ' l_som_shared_gain = ', l_som_shared_gain
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 30/10/26

WRITE(lineBuffer,*) ' l_som_closed_refix = ', l_som_closed_refix
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 14/11/26
WRITE(lineBuffer,*) ' som_gain_model = ', som_gain_model
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 15/11/26
WRITE(lineBuffer,*) ' l_som_edge_bound = ', l_som_edge_bound
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 15/11/26
WRITE(lineBuffer,*) ' leaf_resp_model = ', leaf_resp_model, rd_heskel_b, rd_heskel_c
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 15/11/26
WRITE(lineBuffer,*) ' rd_globresp = ', rd_globresp_r1, rd_globresp_r2,          &
                    rd_globresp_days
CALL jules_print('jules_vegetation_mod',lineBuffer)   ! MDK, 15/11/26

WRITE(lineBuffer,*) ' l_som_capacitance = ', l_som_capacitance   ! MDK, 23/10/26
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_ximpair_seg_memory = ', l_ximpair_seg_memory
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_ximpair_cav_water = ', l_ximpair_cav_water
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_ximpair_rec_nsc = ', l_ximpair_rec_nsc
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_triffid_nsc = ', l_triffid_nsc
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_trif_hydmort = ', l_trif_hydmort
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_ximpair_rec_leaf_turn = ', l_ximpair_rec_leaf_turn
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_ximpair_frozen_hold = ', l_ximpair_frozen_hold
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_phen_psi = ', l_phen_psi
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_phen_fuse = ', l_phen_fuse
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_phen_heat = ', l_phen_heat
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_shed_regrow_reserve = ', l_shed_regrow_reserve
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_heat_acclim = ', l_heat_acclim
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_shed_regrow_flush = ', l_shed_regrow_flush
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' leaf_shed_combine = ', leaf_shed_combine
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' heat_phen_temp = ', heat_phen_temp
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' leaf_trim_model = ', leaf_trim_model
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' leaf_trim_inc = ', leaf_trim_inc
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' leaf_trim_step_model = ', leaf_trim_step_model
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' leaf_trim_when = ', leaf_trim_when
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' leaf_trim_frac = ', leaf_trim_frac
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_leaf_trim_store = ', l_leaf_trim_store
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_wmax_norm = ', l_nsc_wmax_norm
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_sapwood_pool = ', l_nsc_sapwood_pool
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_ring_additive = ', l_nsc_ring_additive
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_sink_feedback = ', l_nsc_sink_feedback
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_sapwood_rings = ', l_nsc_sapwood_rings
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' nsc_n_ring = ', nsc_n_ring
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_ring_earlywood = ', l_nsc_ring_earlywood
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_ximpair_leafless_root_psi = ',                         &
                    l_ximpair_leafless_root_psi
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_pipe_target = ', l_nsc_pipe_target
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_k_sapwood = ', l_nsc_k_sapwood
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' l_nsc_sapwood_n = ', l_nsc_sapwood_n
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' nsc_heartwood_model = ', nsc_heartwood_model
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' nsc_damage_response = ', nsc_damage_response
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' ximpair_stomatal_response = ', ximpair_stomatal_response
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_gravity = ', l_som_gravity
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_coupled_e = ', l_som_coupled_e
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' l_som_rhizo_mfp = ', l_som_rhizo_mfp
CALL jules_print('jules_vegetation_mod',lineBuffer)


WRITE(lineBuffer,*) ' som_gl_max = ', som_gl_max
CALL jules_print('jules_vegetation_mod',lineBuffer)
WRITE(lineBuffer,*) ' ximpair_frozen_frac = ', ximpair_frozen_frac
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' light_curvature_fvcb = ', light_curvature_fvcb
CALL jules_print('jules_vegetation_mod',lineBuffer)

!JBaguley
WRITE(lineBuffer,*) ' som_psi_solver = ', som_psi_solver
CALL jules_print('jules_vegetation_mod',lineBuffer)

!JBaguley
WRITE(lineBuffer,*) ' som_profit_model = ', som_profit_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' frac_min = ',frac_min
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' frac_seed = ',frac_seed
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' pow = ',pow
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' cd_leaf = ',cd_leaf
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' c1_usuh = ',c1_usuh
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' c2_usuh = ',c2_usuh
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' c3_usuh = ',c3_usuh
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' stanton_leaf = ',stanton_leaf
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' photo_model = ',photo_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' photo_acclim_model = ',photo_acclim_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' photo_act_model = ',photo_act_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' photo_jv_model = ',photo_jv_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' n_alloc_jmax = ',n_alloc_jmax
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' n_alloc_vcmax = ',n_alloc_vcmax
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' dsj_coef = ',dsj_coef
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' dsv_coef = ',dsv_coef
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' jv25_coef = ',jv25_coef
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' act_j_coef = ',act_j_coef
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' act_v_coef = ',act_v_coef
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' n_day_photo_acclim = ',n_day_photo_acclim
CALL jules_print('jules_vegetation_mod',lineBuffer)

! MDK, 09/12/26
WRITE(lineBuffer,*) ' vcmax_ontogeny = ',vcmax_ontogeny
CALL jules_print('jules_vegetation_mod',lineBuffer)

IF ( vcmax_ontogeny /= vcmax_ontogeny_off ) THEN
  WRITE(lineBuffer,*) ' vcmax_ont_an_days = ',vcmax_ont_an_days,               &
                      ' vcmax_ont_m = ',vcmax_ont_m
  CALL jules_print('jules_vegetation_mod',lineBuffer)
  WRITE(lineBuffer,*) ' vcmax_ont_cn = ',vcmax_ont_cn,                         &
                      ' vcmax_ont_resorb = ',vcmax_ont_resorb,                 &
                      ' vcmax_ont_an_ref = ',vcmax_ont_an_ref
  CALL jules_print('jules_vegetation_mod',lineBuffer)
  WRITE(lineBuffer,*) ' l_vcmax_ont_sen = ',l_vcmax_ont_sen
  CALL jules_print('jules_vegetation_mod',lineBuffer)
END IF

WRITE(lineBuffer,*) ' leaf_turnover_model = ',leaf_turnover_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*) ' stomata_model = ',stomata_model
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_sugar = ',l_sugar
CALL jules_print('jules_vegetation_mod',lineBuffer)

WRITE(lineBuffer,*)' l_red = ',l_red
CALL jules_print('jules_vegetation_mod',lineBuffer)

CALL jules_print('jules_vegetation_mod',                                       &
    '- - - - - - end of namelist - - - - - -')

END SUBROUTINE print_nlist_jules_vegetation

#if defined(UM_JULES) && !defined(LFRIC)

SUBROUTINE read_nml_jules_vegetation (unitnumber)

! Description:
!  Read the JULES_VEGETATION namelist

USE setup_namelist,   ONLY: setup_nml_type
USE check_iostat_mod, ONLY: check_iostat
USE UM_parcore,       ONLY: mype


USE parkind1,         ONLY: jprb, jpim
USE yomhook,          ONLY: lhook, dr_hook

USE errormessagelength_mod, ONLY: errormessagelength

IMPLICIT NONE

! Subroutine arguments
INTEGER, INTENT(IN) :: unitnumber
INTEGER :: my_comm
INTEGER :: mpl_nml_type
INTEGER :: ErrorStatus
INTEGER :: icode
REAL(KIND=jprb) :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='READ_NML_JULES_VEGETATION'
INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1

CHARACTER(LEN=errormessagelength) :: iomessage

! set number of each type of variable in my_namelist type
INTEGER, PARAMETER :: no_of_types = 3
INTEGER, PARAMETER :: n_int = 36
                                  ! The INTEGER items of my_namelist.
INTEGER, PARAMETER :: n_real = 30 + (n_photo_coef * 5)
                                  ! The REAL items: 30 scalars and the five
                                  ! coefficient arrays (n_photo_coef each).
INTEGER, PARAMETER :: n_log = 72 + npft_max
                                  ! The LOGICAL items: 72 scalars and
                                  ! l_vegdrag_pft (npft_max).
                                  !
                                  ! MDK, 19/12/26

TYPE :: my_namelist
  SEQUENCE
  INTEGER :: phenol_period
  INTEGER :: triffid_period
  INTEGER :: can_model
  INTEGER :: can_rad_mod
  INTEGER :: kplant_model
  INTEGER :: som_gain_model   ! MDK, 15/11/26
  INTEGER :: leaf_resp_model   ! MDK, 15/11/26
  INTEGER :: vcmax_psi_model   ! MDK, 19/12/26
  INTEGER :: leaf_shed_combine   ! MDK, 09/11/26
  INTEGER :: heat_phen_temp   ! MDK, 09/11/26
  INTEGER :: leaf_trim_model   ! MDK, 19/12/26
  INTEGER :: leaf_trim_step_model   ! MDK, 19/12/26
  INTEGER :: leaf_trim_when   ! MDK, 19/12/26
  INTEGER :: nsc_heartwood_model   ! MDK, 04/11/26
  INTEGER :: nsc_damage_response   ! MDK, 04/11/26
  INTEGER :: som_cuticular_leak   ! MDK, 04/11/26
  INTEGER :: nsc_n_ring   ! MDK, 30/10/26
  INTEGER :: ilayers
  INTEGER :: leaf_flux_mod !JBaguley
  INTEGER :: som_base_parm !JBaguley
  INTEGER :: som_n_sample !JBaguley
  INTEGER :: som_n_ci_golden_iter
  INTEGER :: som_psi_aprox_method !JBaguley
  INTEGER :: som_psi_solver
  INTEGER :: som_ci_search
  INTEGER :: ximpair_stomatal_response
  INTEGER :: discrimination_model
  INTEGER :: som_profit_model !JBaguley
  INTEGER :: ignition_method
  INTEGER :: photo_acclim_model
  INTEGER :: photo_act_model
  INTEGER :: photo_jv_model
  INTEGER :: vcmax_ontogeny   ! MDK, 08/12/26
  INTEGER :: leaf_turnover_model   ! MDK, 18/12/26
  INTEGER :: photo_model
  INTEGER :: stomata_model
  REAL(KIND=real_jlslsm) :: frac_min
  REAL(KIND=real_jlslsm) :: frac_seed
  REAL(KIND=real_jlslsm) :: pow
  REAL(KIND=real_jlslsm) :: cd_leaf
  REAL(KIND=real_jlslsm) :: c1_usuh
  REAL(KIND=real_jlslsm) :: c2_usuh
  REAL(KIND=real_jlslsm) :: c3_usuh
  REAL(KIND=real_jlslsm) :: dsj_coef(n_photo_coef)
  REAL(KIND=real_jlslsm) :: dsv_coef(n_photo_coef)
  REAL(KIND=real_jlslsm) :: jv25_coef(n_photo_coef)
  REAL(KIND=real_jlslsm) :: act_j_coef(n_photo_coef)
  REAL(KIND=real_jlslsm) :: act_v_coef(n_photo_coef)
  REAL(KIND=real_jlslsm) :: n_alloc_jmax
  REAL(KIND=real_jlslsm) :: n_alloc_vcmax
  REAL(KIND=real_jlslsm) :: n_day_photo_acclim
  REAL(KIND=real_jlslsm) :: vcmax_ont_an_days   ! MDK, 08/12/26
  REAL(KIND=real_jlslsm) :: vcmax_ont_m   ! MDK, 08/12/26
  REAL(KIND=real_jlslsm) :: vcmax_ont_cn   ! MDK, 08/12/26
  REAL(KIND=real_jlslsm) :: vcmax_ont_resorb   ! MDK, 08/12/26
  REAL(KIND=real_jlslsm) :: vcmax_ont_an_ref   ! MDK, 08/12/26
  REAL(KIND=real_jlslsm) :: stanton_leaf
  REAL(KIND=real_jlslsm) :: som_gl_max
  REAL(KIND=real_jlslsm) :: leaf_trim_inc   ! MDK, 19/12/26
  REAL(KIND=real_jlslsm) :: leaf_trim_frac   ! MDK, 19/12/26
  REAL(KIND=real_jlslsm) :: ximpair_frozen_frac   ! MDK, 06/11/26
  REAL(KIND=real_jlslsm) :: light_curvature_fvcb
  REAL(KIND=real_jlslsm) :: rd_heskel_b   ! MDK, 15/11/26
  REAL(KIND=real_jlslsm) :: rd_heskel_c   ! MDK, 15/11/26
  REAL(KIND=real_jlslsm) :: rd_globresp_r1   ! MDK, 15/11/26
  REAL(KIND=real_jlslsm) :: rd_globresp_r2   ! MDK, 15/11/26
  REAL(KIND=real_jlslsm) :: rd_globresp_days   ! MDK, 15/11/26
  REAL(KIND=real_jlslsm) :: leaf_width
  REAL(KIND=real_jlslsm) :: leaf_shelter
  REAL(KIND=real_jlslsm) :: leaf_wind_ext
  REAL(KIND=real_jlslsm) :: root_mass_min
  LOGICAL :: l_som_fast
  LOGICAL :: l_som_supply_limit
  LOGICAL :: l_som_root_supply
  LOGICAL :: l_root_mass_fixed
  LOGICAL :: l_som_nsl
  LOGICAL :: l_som_vcmax_psi
  LOGICAL :: l_leaf_temp
  LOGICAL :: l_leaf_temp_gc_eq
  LOGICAL :: l_som_plant_segments
  LOGICAL :: l_som_gain_gross
  LOGICAL :: l_som_shared_stem   ! MDK, 30/10/26
  LOGICAL :: l_som_shared_gain   ! MDK, 30/10/26
  LOGICAL :: l_som_closed_refix   ! MDK, 15/11/26
  LOGICAL :: l_som_edge_bound   ! MDK, 15/11/26
  LOGICAL :: l_som_hydraulic_redistribution   ! MDK, 15/11/26
  LOGICAL :: l_som_capacitance   ! MDK, 23/10/26
  LOGICAL :: l_ximpair_seg_memory
  LOGICAL :: l_ximpair_cav_water   ! MDK, 12/11/26
  LOGICAL :: l_ximpair_rec_nsc
  LOGICAL :: l_triffid_nsc
  LOGICAL :: l_trif_hydmort
  LOGICAL :: l_ximpair_rec_leaf_turn
  LOGICAL :: l_ximpair_frozen_hold   ! MDK, 06/11/26
  LOGICAL :: l_phen_psi
  LOGICAL :: l_phen_fuse   ! MDK, 09/11/26
  LOGICAL :: l_phen_heat   ! MDK, 09/11/26
  LOGICAL :: l_shed_regrow_flush   ! MDK, 09/11/26
  LOGICAL :: l_heat_acclim   ! MDK, 17/12/26
  LOGICAL :: l_shed_regrow_reserve   ! MDK, 17/12/26
  LOGICAL :: l_nsc_wmax_norm
  LOGICAL :: l_nsc_sapwood_pool   ! MDK, 29/10/26
  LOGICAL :: l_nsc_ring_additive   ! MDK, 29/10/26
  LOGICAL :: l_nsc_sink_feedback   ! MDK, 30/10/26
  LOGICAL :: l_nsc_sapwood_rings   ! MDK, 30/10/26
  LOGICAL :: l_nsc_ring_earlywood   ! MDK, 17/11/26
  LOGICAL :: l_ximpair_leafless_root_psi   ! MDK, 17/11/26
  LOGICAL :: l_nsc_pipe_target   ! MDK, 30/10/26
  LOGICAL :: l_nsc_k_sapwood   ! MDK, 31/10/26
  LOGICAL :: l_nsc_sapwood_n   ! MDK, 04/11/26
  LOGICAL :: l_som_gravity
  LOGICAL :: l_som_rhizo_mfp
  LOGICAL :: l_nrun_mid_trif
  LOGICAL :: l_trif_init_accum
  LOGICAL :: l_phenol
  LOGICAL :: l_triffid
  LOGICAL :: l_trif_eq
  LOGICAL :: l_veg_compete
  LOGICAL :: l_bvoc_emis
  LOGICAL :: l_o3_damage
  LOGICAL :: l_prescsow
  LOGICAL :: l_croprotate
  LOGICAL :: l_trait_phys
  LOGICAL :: l_ht_compete
  LOGICAL :: l_trif_crop
  LOGICAL :: l_trif_biocrop
  LOGICAL :: l_ag_expand
  LOGICAL :: l_trif_fire
  LOGICAL :: l_landuse
  LOGICAL :: l_nitrogen
  LOGICAL :: l_recon
  LOGICAL :: l_leaf_n_resp_fix
  LOGICAL :: l_stem_resp_fix
  LOGICAL :: l_scale_resp_pm
  LOGICAL :: l_vegcan_soilfx
  LOGICAL :: l_inferno
  LOGICAL :: l_vegdrag_pft(npft_max)
  LOGICAL :: l_rsl_scalar
  LOGICAL :: l_spec_veg_z0
  LOGICAL :: l_limit_canhc
  LOGICAL :: l_sugar
  LOGICAL :: l_red
  LOGICAL :: l_vcmax_ont_sen   ! MDK, 09/12/26
  LOGICAL :: l_leaf_trim_store   ! MDK, 19/12/26
END TYPE my_namelist

TYPE (my_namelist) :: my_nml

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

CALL gc_get_communicator(my_comm, icode)

CALL setup_nml_type(no_of_types, mpl_nml_type, n_int_in = n_int,               &
                    n_real_in = n_real, n_log_in = n_log)

IF (mype == 0) THEN

  READ (UNIT = unitnumber, NML = jules_vegetation, IOSTAT = errorstatus,       &
        IOMSG = iomessage)
  CALL check_iostat(errorstatus, "namelist jules_vegetation", iomessage)

  my_nml % phenol_period   = phenol_period
  my_nml % triffid_period  = triffid_period
  my_nml % can_model       = can_model
  my_nml % can_rad_mod     = can_rad_mod
  my_nml % ilayers         = ilayers
  my_nml % leaf_flux_mod   = leaf_flux_mod !JBaguley
  my_nml % som_base_parm   = som_base_parm !JBaguley
  my_nml % som_n_sample    = som_n_sample  !JBaguley
  my_nml % som_n_ci_golden_iter = som_n_ci_golden_iter
  my_nml % som_psi_aprox_method = som_psi_aprox_method !JBaguley
  my_nml % som_psi_solver = som_psi_solver
  my_nml % som_ci_search = som_ci_search
  my_nml % ximpair_stomatal_response = ximpair_stomatal_response
  my_nml % discrimination_model = discrimination_model
  my_nml % som_profit_model = som_profit_model !JBaguley
  my_nml % ignition_method = ignition_method
  my_nml % photo_acclim_model = photo_acclim_model
  my_nml % photo_act_model = photo_act_model
  my_nml % photo_jv_model     = photo_jv_model
  my_nml % vcmax_ontogeny = vcmax_ontogeny   ! MDK, 08/12/26
  my_nml % leaf_turnover_model = leaf_turnover_model   ! MDK, 18/12/26
  my_nml % photo_model     = photo_model
  my_nml % stomata_model   = stomata_model
  my_nml % frac_min        = frac_min
  my_nml % frac_seed       = frac_seed
  my_nml % pow             = pow
  my_nml % cd_leaf         = cd_leaf
  my_nml % c1_usuh         = c1_usuh
  my_nml % c2_usuh         = c2_usuh
  my_nml % c3_usuh         = c3_usuh
  my_nml % dsj_coef        = dsj_coef
  my_nml % dsv_coef        = dsv_coef
  my_nml % jv25_coef       = jv25_coef
  my_nml % act_j_coef      = act_j_coef
  my_nml % act_v_coef      = act_v_coef
  my_nml % n_alloc_jmax    = n_alloc_jmax
  my_nml % n_alloc_vcmax   = n_alloc_vcmax
  my_nml % n_day_photo_acclim = n_day_photo_acclim
  my_nml % vcmax_ont_an_days = vcmax_ont_an_days
  my_nml % vcmax_ont_m       = vcmax_ont_m
  my_nml % vcmax_ont_cn      = vcmax_ont_cn
  my_nml % vcmax_ont_resorb  = vcmax_ont_resorb
  my_nml % vcmax_ont_an_ref  = vcmax_ont_an_ref
  my_nml % stanton_leaf    = stanton_leaf
  my_nml % som_gl_max = som_gl_max
  my_nml % leaf_trim_inc = leaf_trim_inc
  my_nml % leaf_trim_frac = leaf_trim_frac
  my_nml % ximpair_frozen_frac = ximpair_frozen_frac
  my_nml % light_curvature_fvcb = light_curvature_fvcb
  my_nml % rd_heskel_b = rd_heskel_b
  my_nml % rd_heskel_c = rd_heskel_c
  my_nml % rd_globresp_r1 = rd_globresp_r1
  my_nml % rd_globresp_r2 = rd_globresp_r2
  my_nml % rd_globresp_days = rd_globresp_days
  my_nml % leaf_resp_model = leaf_resp_model
  my_nml % vcmax_psi_model = vcmax_psi_model
  my_nml % l_som_fast = l_som_fast
  my_nml % l_som_supply_limit = l_som_supply_limit
  my_nml % l_som_root_supply = l_som_root_supply
  my_nml % l_root_mass_fixed = l_root_mass_fixed
  my_nml % root_mass_min = root_mass_min
  my_nml % l_som_nsl = l_som_nsl
  my_nml % l_som_vcmax_psi = l_som_vcmax_psi
  my_nml % l_leaf_temp = l_leaf_temp
  my_nml % l_leaf_temp_gc_eq = l_leaf_temp_gc_eq
  my_nml % kplant_model = kplant_model
  my_nml % leaf_shed_combine = leaf_shed_combine
  my_nml % heat_phen_temp = heat_phen_temp
  my_nml % leaf_trim_model = leaf_trim_model
  my_nml % leaf_trim_step_model = leaf_trim_step_model
  my_nml % leaf_trim_when = leaf_trim_when
  my_nml % nsc_heartwood_model = nsc_heartwood_model   ! MDK, 04/11/26
  my_nml % nsc_damage_response = nsc_damage_response   ! MDK, 04/11/26
  my_nml % som_cuticular_leak = som_cuticular_leak   ! MDK, 04/11/26
  my_nml % l_som_hydraulic_redistribution = l_som_hydraulic_redistribution
  my_nml % leaf_shelter = leaf_shelter
  my_nml % leaf_width = leaf_width
  my_nml % leaf_wind_ext = leaf_wind_ext
  my_nml % l_som_plant_segments = l_som_plant_segments
  my_nml % l_som_gain_gross = l_som_gain_gross
  my_nml % l_som_shared_stem = l_som_shared_stem
  my_nml % l_som_shared_gain = l_som_shared_gain
  my_nml % l_som_closed_refix = l_som_closed_refix
  my_nml % l_som_edge_bound = l_som_edge_bound
  my_nml % som_gain_model = som_gain_model
  my_nml % l_som_capacitance = l_som_capacitance
  my_nml % l_ximpair_seg_memory = l_ximpair_seg_memory
  my_nml % l_ximpair_cav_water = l_ximpair_cav_water
  my_nml % l_ximpair_rec_nsc = l_ximpair_rec_nsc
  my_nml % l_triffid_nsc = l_triffid_nsc
  my_nml % l_trif_hydmort = l_trif_hydmort
  my_nml % l_ximpair_rec_leaf_turn = l_ximpair_rec_leaf_turn
  my_nml % l_ximpair_frozen_hold = l_ximpair_frozen_hold
  my_nml % l_phen_psi = l_phen_psi
  my_nml % l_phen_fuse = l_phen_fuse
  my_nml % l_phen_heat = l_phen_heat
  my_nml % l_shed_regrow_flush = l_shed_regrow_flush
  my_nml % l_heat_acclim = l_heat_acclim
  my_nml % l_shed_regrow_reserve = l_shed_regrow_reserve
  my_nml % l_nsc_wmax_norm = l_nsc_wmax_norm
  my_nml % l_nsc_sapwood_pool = l_nsc_sapwood_pool   ! MDK, 29/10/26
  my_nml % l_nsc_ring_additive = l_nsc_ring_additive   ! MDK, 29/10/26
  my_nml % l_nsc_sink_feedback = l_nsc_sink_feedback   ! MDK, 30/10/26
  my_nml % l_nsc_sapwood_rings = l_nsc_sapwood_rings   ! MDK, 30/10/26
  my_nml % l_nsc_ring_earlywood = l_nsc_ring_earlywood   ! MDK, 17/11/26
  my_nml % l_ximpair_leafless_root_psi = l_ximpair_leafless_root_psi   ! MDK, 17/11/26
  my_nml % l_nsc_pipe_target = l_nsc_pipe_target   ! MDK, 30/10/26
  my_nml % l_nsc_k_sapwood = l_nsc_k_sapwood   ! MDK, 31/10/26
  my_nml % l_nsc_sapwood_n = l_nsc_sapwood_n   ! MDK, 04/11/26
  my_nml % nsc_n_ring = nsc_n_ring   ! MDK, 30/10/26
  my_nml % l_som_gravity = l_som_gravity
  my_nml % l_som_rhizo_mfp = l_som_rhizo_mfp
  my_nml % l_nrun_mid_trif = l_nrun_mid_trif
  my_nml % l_trif_init_accum   = l_trif_init_accum
  my_nml % l_phenol        = l_phenol
  my_nml % l_triffid       = l_triffid
  my_nml % l_trif_eq       = l_trif_eq
  my_nml % l_veg_compete   = l_veg_compete
  my_nml % l_bvoc_emis     = l_bvoc_emis
  my_nml % l_o3_damage     = l_o3_damage
  my_nml % l_prescsow      = l_prescsow
  my_nml % l_croprotate    = l_croprotate
  my_nml % l_trait_phys    = l_trait_phys
  my_nml % l_ht_compete    = l_ht_compete
  my_nml % l_trif_crop     = l_trif_crop
  my_nml % l_trif_biocrop  = l_trif_biocrop
  my_nml % l_ag_expand     = l_ag_expand
  my_nml % l_trif_fire     = l_trif_fire
  my_nml % l_landuse       = l_landuse
  my_nml % l_nitrogen      = l_nitrogen
  my_nml % l_recon         = l_recon
  my_nml % l_leaf_n_resp_fix = l_leaf_n_resp_fix
  my_nml % l_stem_resp_fix = l_stem_resp_fix
  my_nml % l_scale_resp_pm = l_scale_resp_pm
  my_nml % l_vegcan_soilfx = l_vegcan_soilfx
  my_nml % l_inferno       = l_inferno
  my_nml % l_vegdrag_pft   = l_vegdrag_pft
  my_nml % l_leaf_trim_store = l_leaf_trim_store
  my_nml % l_rsl_scalar    = l_rsl_scalar
  my_nml % l_spec_veg_z0   = l_spec_veg_z0
  my_nml % l_limit_canhc   = l_limit_canhc
  my_nml % l_sugar         = l_sugar
  my_nml % l_red           = l_red
  my_nml % l_vcmax_ont_sen = l_vcmax_ont_sen   ! MDK, 09/12/26
END IF

CALL mpl_bcast(my_nml,1,mpl_nml_type,0,my_comm,icode)

IF (mype /= 0) THEN

  phenol_period   = my_nml % phenol_period
  triffid_period  = my_nml % triffid_period
  can_model       = my_nml % can_model
  can_rad_mod     = my_nml % can_rad_mod
  ilayers         = my_nml % ilayers
  leaf_flux_mod   = my_nml % leaf_flux_mod !JBaguley
  som_base_parm   = my_nml % som_base_parm !JBaguley
  som_n_sample    = my_nml % som_n_sample  !JBaguley
  som_n_ci_golden_iter = my_nml % som_n_ci_golden_iter
  som_psi_aprox_method = my_nml % som_psi_aprox_method !JBaguley
  som_psi_solver = my_nml % som_psi_solver
  som_ci_search = my_nml % som_ci_search
  ximpair_stomatal_response = my_nml % ximpair_stomatal_response
  discrimination_model = my_nml % discrimination_model
  som_profit_model = my_nml % som_profit_model !JBaguley
  ignition_method = my_nml % ignition_method
  photo_acclim_model = my_nml % photo_acclim_model
  photo_act_model = my_nml % photo_act_model
  photo_jv_model     = my_nml % photo_jv_model
  vcmax_ontogeny = my_nml % vcmax_ontogeny   ! MDK, 08/12/26
  leaf_turnover_model = my_nml % leaf_turnover_model   ! MDK, 18/12/26
  photo_model     = my_nml % photo_model
  stomata_model   = my_nml % stomata_model
  frac_min        = my_nml % frac_min
  frac_seed       = my_nml % frac_seed
  pow             = my_nml % pow
  cd_leaf         = my_nml % cd_leaf
  c1_usuh         = my_nml % c1_usuh
  c2_usuh         = my_nml % c2_usuh
  c3_usuh         = my_nml % c3_usuh
  dsj_coef        = my_nml % dsj_coef
  dsv_coef        = my_nml % dsv_coef
  jv25_coef       = my_nml % jv25_coef
  act_j_coef      = my_nml % act_j_coef
  act_v_coef      = my_nml % act_v_coef
  n_alloc_jmax    = my_nml % n_alloc_jmax
  n_alloc_vcmax   = my_nml % n_alloc_vcmax
  n_day_photo_acclim = my_nml % n_day_photo_acclim
  vcmax_ont_an_days = my_nml % vcmax_ont_an_days
  vcmax_ont_m       = my_nml % vcmax_ont_m
  vcmax_ont_cn      = my_nml % vcmax_ont_cn
  vcmax_ont_resorb  = my_nml % vcmax_ont_resorb
  vcmax_ont_an_ref  = my_nml % vcmax_ont_an_ref
  stanton_leaf    = my_nml % stanton_leaf
  som_gl_max = my_nml % som_gl_max
  leaf_trim_inc = my_nml % leaf_trim_inc
  leaf_trim_frac = my_nml % leaf_trim_frac
  ximpair_frozen_frac = my_nml % ximpair_frozen_frac
  light_curvature_fvcb = my_nml % light_curvature_fvcb
  rd_heskel_b = my_nml % rd_heskel_b
  rd_heskel_c = my_nml % rd_heskel_c
  rd_globresp_r1 = my_nml % rd_globresp_r1
  rd_globresp_r2 = my_nml % rd_globresp_r2
  rd_globresp_days = my_nml % rd_globresp_days
  leaf_resp_model = my_nml % leaf_resp_model
  vcmax_psi_model = my_nml % vcmax_psi_model
  l_som_fast = my_nml % l_som_fast
  l_som_supply_limit = my_nml % l_som_supply_limit
  l_som_root_supply = my_nml % l_som_root_supply
  l_root_mass_fixed = my_nml % l_root_mass_fixed
  root_mass_min = my_nml % root_mass_min
  l_som_nsl = my_nml % l_som_nsl
  l_som_vcmax_psi = my_nml % l_som_vcmax_psi
  l_leaf_temp = my_nml % l_leaf_temp
  l_leaf_temp_gc_eq = my_nml % l_leaf_temp_gc_eq
  kplant_model = my_nml % kplant_model
  leaf_shed_combine = my_nml % leaf_shed_combine
  heat_phen_temp = my_nml % heat_phen_temp
  leaf_trim_model = my_nml % leaf_trim_model
  leaf_trim_step_model = my_nml % leaf_trim_step_model
  leaf_trim_when = my_nml % leaf_trim_when
  nsc_heartwood_model = my_nml % nsc_heartwood_model   ! MDK, 04/11/26
  nsc_damage_response = my_nml % nsc_damage_response   ! MDK, 04/11/26
  som_cuticular_leak = my_nml % som_cuticular_leak   ! MDK, 04/11/26
  l_som_hydraulic_redistribution = my_nml % l_som_hydraulic_redistribution
  leaf_shelter = my_nml % leaf_shelter
  leaf_width = my_nml % leaf_width
  leaf_wind_ext = my_nml % leaf_wind_ext
  l_som_plant_segments = my_nml % l_som_plant_segments
  l_som_gain_gross = my_nml % l_som_gain_gross
  l_som_shared_stem = my_nml % l_som_shared_stem
  l_som_shared_gain = my_nml % l_som_shared_gain
  l_som_closed_refix = my_nml % l_som_closed_refix
  l_som_edge_bound = my_nml % l_som_edge_bound
  som_gain_model = my_nml % som_gain_model
  l_som_capacitance = my_nml % l_som_capacitance
  l_ximpair_seg_memory = my_nml % l_ximpair_seg_memory
  l_ximpair_cav_water = my_nml % l_ximpair_cav_water
  l_ximpair_rec_nsc = my_nml % l_ximpair_rec_nsc
  l_triffid_nsc = my_nml % l_triffid_nsc
  l_trif_hydmort = my_nml % l_trif_hydmort
  l_ximpair_rec_leaf_turn = my_nml % l_ximpair_rec_leaf_turn
  l_ximpair_frozen_hold = my_nml % l_ximpair_frozen_hold
  l_phen_psi = my_nml % l_phen_psi
  l_phen_fuse = my_nml % l_phen_fuse
  l_phen_heat = my_nml % l_phen_heat
  l_shed_regrow_flush = my_nml % l_shed_regrow_flush
  l_heat_acclim = my_nml % l_heat_acclim
  l_shed_regrow_reserve = my_nml % l_shed_regrow_reserve
  l_nsc_wmax_norm = my_nml % l_nsc_wmax_norm
  l_nsc_sapwood_pool = my_nml % l_nsc_sapwood_pool   ! MDK, 29/10/26
  l_nsc_ring_additive = my_nml % l_nsc_ring_additive   ! MDK, 29/10/26
  l_nsc_sink_feedback = my_nml % l_nsc_sink_feedback   ! MDK, 30/10/26
  l_nsc_sapwood_rings = my_nml % l_nsc_sapwood_rings   ! MDK, 30/10/26
  l_nsc_ring_earlywood = my_nml % l_nsc_ring_earlywood   ! MDK, 17/11/26
  l_ximpair_leafless_root_psi = my_nml % l_ximpair_leafless_root_psi   ! MDK, 17/11/26
  l_nsc_pipe_target = my_nml % l_nsc_pipe_target   ! MDK, 30/10/26
  l_nsc_k_sapwood = my_nml % l_nsc_k_sapwood   ! MDK, 31/10/26
  l_nsc_sapwood_n = my_nml % l_nsc_sapwood_n   ! MDK, 04/11/26
  nsc_n_ring = my_nml % nsc_n_ring   ! MDK, 30/10/26
  l_som_gravity = my_nml % l_som_gravity
  l_som_rhizo_mfp = my_nml % l_som_rhizo_mfp
  l_nrun_mid_trif = my_nml % l_nrun_mid_trif
  l_trif_init_accum = my_nml % l_trif_init_accum
  l_phenol        = my_nml % l_phenol
  l_triffid       = my_nml % l_triffid
  l_trif_eq       = my_nml % l_trif_eq
  l_veg_compete   = my_nml % l_veg_compete
  l_bvoc_emis     = my_nml % l_bvoc_emis
  l_o3_damage     = my_nml % l_o3_damage
  l_prescsow      = my_nml % l_prescsow
  l_croprotate    = my_nml % l_croprotate
  l_trait_phys    = my_nml % l_trait_phys
  l_ht_compete    = my_nml % l_ht_compete
  l_trif_crop     = my_nml % l_trif_crop
  l_trif_biocrop  = my_nml % l_trif_biocrop
  l_ag_expand     = my_nml % l_ag_expand
  l_trif_fire     = my_nml % l_trif_fire
  l_landuse       = my_nml % l_landuse
  l_nitrogen      = my_nml % l_nitrogen
  l_recon         = my_nml % l_recon
  l_leaf_n_resp_fix = my_nml % l_leaf_n_resp_fix
  l_stem_resp_fix = my_nml % l_stem_resp_fix
  l_scale_resp_pm = my_nml % l_scale_resp_pm
  l_vegcan_soilfx = my_nml % l_vegcan_soilfx
  l_inferno       = my_nml % l_inferno
  l_vegdrag_pft   = my_nml % l_vegdrag_pft
  l_leaf_trim_store = my_nml % l_leaf_trim_store
  l_rsl_scalar    = my_nml % l_rsl_scalar
  l_spec_veg_z0   = my_nml % l_spec_veg_z0
  l_limit_canhc   = my_nml % l_limit_canhc
  l_sugar         = my_nml % l_sugar
  l_red           = my_nml % l_red
  l_vcmax_ont_sen = my_nml % l_vcmax_ont_sen   ! MDK, 09/12/26
END IF

CALL mpl_type_free(mpl_nml_type,icode)

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
RETURN
END SUBROUTINE read_nml_jules_vegetation
#endif

END MODULE jules_vegetation_mod
