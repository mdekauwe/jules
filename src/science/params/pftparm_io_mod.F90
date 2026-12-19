! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
!
! This module contains variables used for reading in pftparm data
! and initialisations

! Code Description:
!   Language: FORTRAN 90
!   This code is written to UMDP3 v8.2 programming standards.


MODULE pftparm_io

USE max_dimensions, ONLY:                                                      &
  npft_max
USE missing_data_mod, ONLY: imdi, rmdi
USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

!---------------------------------------------------------------------
! Set up variables to use in IO (a fixed size version of each array
! in pftparm that we want to initialise).
!---------------------------------------------------------------------
#if !defined(UM_JULES)
INTEGER ::                                                                     &
  fsmc_mod_io(npft_max) = imdi

LOGICAL ::                                                                     &
  calc_rz_psi_io(npft_max) = .FALSE.

REAL(KIND=real_jlslsm) ::                                                      &
  canht_ft_io(npft_max) = rmdi,                                                &
  lai_io(npft_max) = rmdi,                                                     &
  min_gl_pft_io(npft_max) = rmdi,                                              & ! JBaguley
  min_rootc_pft_io(npft_max) = rmdi,                                           & ! JBaguley
  psi_close_io(npft_max) = rmdi,                                               &
  psi_open_io(npft_max) = rmdi,                                                &
  root_psi_crit_io(npft_max) = rmdi,                                           & ! JBaguley
  root_radi_pft_io(npft_max) = 0.29e-3,                                        & ! Bonan 2014
  rootc_density_pft_io(npft_max) = 0.31e3                                        ! Bonan 2014
      ! Fine-root radius (m) and specific root density (kg m-3) for the
      ! soil-to-root conductance: Bonan et al. (2014) Table 3, from the
      ! fine-root data (<= 2 mm diameter) of Jackson et al. (1997) for trees
      ! (specific root length 12.2 m g-1). Were 0.5e-3 m and 0.5e3 kg m-3
      ! (Williams et al. 2001, ponderosa pine) and had to be set.
#endif

INTEGER ::                                                                     &
  c3_io(npft_max) = imdi,                                                      &
  irrig_pft_io(npft_max) = imdi,                                               &
  orient_io(npft_max) = imdi,                                                  &
  pft_conductance_model_io(npft_max) = imdi,                                   & ! JBaguley
  pft_xylem_impairment_model_io(npft_max) = imdi,                              & ! JBaguley
  ximpair_psi_driver_io(npft_max) = imdi,                                      &
  ximpair_reset_mmdd_io(npft_max) = imdi,                                      &
  ! Vcmax dynamics during ontogeny for the PFT: 1 on, 0 off.
  ! MDK, 08/12/26
  vcmax_ont_pft_io(npft_max) = imdi,                                           &
  seg_root_vc_io(npft_max) = 0
      ! Root segment vulnerability curve (l_som_plant_segments):
      !   0: from p50_root_io / p88_root_io as given
      !   1: from p50_root_io alone, following Christoffersen et al.
      !      (2016, Geosci. Model Dev. 9: 4227-4255; TFS v.1-Hydro), who use
      !      the inverse polynomial of Manzoni et al. (2013a) for the
      !      fraction of maximum xylem conductivity (their Eqn 4),
      !
      !        FMC_x(psi_x) = ( 1 + (psi_x / P50_x)^a_x )^-1,
      !
      !      with the slope of the PLC curve at P50 from their tropical
      !      synthesis (Table 1),
      !
      !        S = 54.4 * (-P50 [MPa])^-1.17   (% MPa-1).
      !
      !      For this FMC the PLC slope at P50 is 100 * a / (4 * |P50|), so
      !
      !        a = 4 * |P50| * S / 100 = 2.176 * |P50|^-0.17,
      !
      !      and FMC = 0.12 at P88 = P50 * (1/0.12 - 1)^(1/a). The segment's
      !      cumulative Weibull then passes through this P50 and P88 (exact
      !      there, approximate in the tails). p88_root_io must be unset.
      !      NOTE: S is fitted to bench-dehydration data for tropical
      !      upland trees, extrapolated here to roots; for resistant P50
      !      it gives much shallower curves than measured roots (see 2).
      !   2: from p50_root_io alone, with P88 from a fit to root
      !      vulnerability curves in the Xylem Functional Traits database
      !      (Choat et al. 2012 and updates; download 2026-09-28; root
      !      organ, air-injection methods excluded, n = 93):
      !
      !        |P88| = 2.61 * |P50|^0.70   (MPa),
      !
      !      e.g. P50 -3 -> P88 -5.6, P50 -5 -> -8.1, P50 -8.5 -> -11.7 MPa
      !      (cf. the one Q. ilex root curve, Madrid, P50 -4.98 / P88 -9.61).
      !      The segment's cumulative Weibull passes through this P50/P88.
      !      p88_root_io must be unset.

REAL(KIND=real_jlslsm) ::                                                      &
  a_wl_io(npft_max) = rmdi,                                                    &
  a_ws_io(npft_max) = rmdi,                                                    &
  act_jmax_io(npft_max) = rmdi,                                                &
  act_vcmax_io(npft_max) = rmdi,                                               &
  aef_io(npft_max) = rmdi,                                                     &
  albsnc_max_io(npft_max) = rmdi,                                              &
  albsnc_min_io(npft_max) = rmdi,                                              &
  albsnf_max_io(npft_max) = rmdi,                                              &
  albsnf_maxl_io(npft_max) = rmdi,                                             &
  albsnf_maxu_io(npft_max) = rmdi,                                             &
  alpha_io(npft_max) = rmdi,                                                   &
  alpha_elec_io(npft_max) = rmdi,                                              &
  alnir_io(npft_max) = rmdi,                                                   &
  alnirl_io(npft_max) = rmdi,                                                  &
  alniru_io(npft_max) = rmdi,                                                  &
  alpar_io(npft_max) = rmdi,                                                   &
  alparl_io(npft_max) = rmdi,                                                  &
  alparu_io(npft_max) = rmdi,                                                  &
  avg_ba_io(npft_max) = rmdi,                                                  &
  b_wl_io(npft_max) = rmdi,                                                    &
  can_struct_a_io(npft_max) = rmdi,                                            &
  catch0_io(npft_max) = rmdi,                                                  &
  ccleaf_min_io(npft_max) = rmdi,                                              &
  ccleaf_max_io(npft_max) = rmdi,                                              &
  ccwood_min_io(npft_max) = rmdi,                                              &
  ccwood_max_io(npft_max) = rmdi,                                              &
  ci_st_io(npft_max) = rmdi,                                                   &
  dcatch_dlai_io(npft_max) = rmdi,                                             &
  deact_jmax_io(npft_max) = rmdi,                                              &
  deact_vcmax_io(npft_max) = rmdi,                                             &
  dfp_dcuo_io(npft_max) = rmdi,                                                &
  dgl_dm_io(npft_max) = rmdi,                                                  &
  dgl_dt_io(npft_max) = rmdi,                                                  &
  dqcrit_io(npft_max) = rmdi,                                                  &
  ds_jmax_io(npft_max) = rmdi,                                                 &
  ds_vcmax_io(npft_max) = rmdi,                                                &
  dust_veg_scj_io(npft_max) = rmdi,                                            &
  dz0v_dh_io(npft_max) = rmdi,                                                 &
  emis_pft_io(npft_max) = rmdi,                                                &
  eta_sl_io(npft_max) = rmdi,                                                  &
  f0_io(npft_max) = rmdi,                                                      &
  fef_bc_io(npft_max) = rmdi,                                                  &
  fef_c2h4_io(npft_max) = rmdi,                                                &
  fef_c2h6_io(npft_max) = rmdi,                                                &
  fef_c3h8_io(npft_max) = rmdi,                                                &
  fef_ch4_io(npft_max) = rmdi,                                                 &
  fef_co_io(npft_max) = rmdi,                                                  &
  fef_co2_io(npft_max) = rmdi,                                                 &
  fef_dms_io(npft_max) = rmdi,                                                 &
  fef_hcho_io(npft_max) = rmdi,                                                &
  fef_mecho_io(npft_max) = rmdi,                                               &
  fef_nh3_io(npft_max) = rmdi,                                                 &
  fef_nox_io(npft_max) = rmdi,                                                 &
  fef_oc_io(npft_max) = rmdi,                                                  &
  fef_so2_io(npft_max) = rmdi,                                                 &
  fd_io(npft_max) = rmdi,                                                      &
  fire_mort_io(npft_max) = rmdi,                                               &
  fl_o3_ct_io(npft_max) = rmdi,                                                &
  fsmc_of_io(npft_max) = rmdi,                                                 &
  fsmc_p0_io(npft_max) = rmdi,                                                 &
  sug_g0_io(npft_max) = rmdi,                                                  &
  g1_stomata_io(npft_max) = rmdi,                                              &
  g_leaf_0_io(npft_max) = rmdi,                                                &
  glmin_io(npft_max) = rmdi,                                                   &
  gpp_st_io(npft_max) = rmdi,                                                  &
  sug_grec_io(npft_max) = rmdi,                                                &
  gsoil_f_io(npft_max) = rmdi,                                                 &
  hw_sw_io(npft_max) = rmdi,                                                   &
  ief_io(npft_max) = rmdi,                                                     &
  infil_f_io(npft_max) = rmdi,                                                 &
  jv25_ratio_io(npft_max) = rmdi,                                              &
  kcrit_fractional_loss_io(npft_max) = rmdi,                                   & ! JBaguley
  kcrit_io(npft_max) = rmdi,                                                   & ! JBaguley
  kext_io(npft_max) = rmdi,                                                    &
  kmax_pft_io(npft_max) = rmdi,                                                & ! JBaguley
      ! Whole-plant hydraulic conductance per unit leaf area, in
      ! mmol m-2 s-1 MPa-1 (e.g. from E / (LAI * (psi_pd - psi_md))).
      ! Converted to kmax_pft (mol m-2 s-1 Pa-1) below.
  kn_io(npft_max) = rmdi,                                                      &
  knl_io(npft_max) = rmdi,                                                     &
  kpar_io(npft_max) = rmdi,                                                    &
  lai_alb_lim_io(npft_max) = rmdi,                                             &
  lma_io(npft_max) = rmdi,                                                     &
  mef_io(npft_max) = rmdi,                                                     &
  neff_io(npft_max) = rmdi,                                                    &
  nl0_io(npft_max) = rmdi,                                                     &
  nmass_io(npft_max) = rmdi,                                                   &
  nr_nl_io(npft_max) = rmdi,                                                   &
  ns_nl_io(npft_max) = rmdi,                                                   &
  nsw_io(npft_max) = rmdi,                                                     &
  nr_io(npft_max) = rmdi,                                                      &
  omega_io(npft_max) = rmdi,                                                   &
  omegal_io(npft_max) = rmdi,                                                  &
  omegau_io(npft_max) = rmdi,                                                  &
  omnir_io(npft_max) = rmdi,                                                   &
  omnirl_io(npft_max) = rmdi,                                                  &
  omniru_io(npft_max) = rmdi,                                                  &
  p50_io(npft_max) = rmdi,                                                     & ! JBaguley
  p88_io(npft_max) = rmdi,                                                     & ! JBaguley
  ! Root / stem / leaf segments (l_som_plant_segments): resistance shares
  ! (defaults from Wang et al. 2019, root:stem:leaf kmax 1000:2000:2000) and
  ! optional segment P50/P88 (MPa; missing = the PFT's p50_io/p88_io).
  seg_frac_root_io(npft_max) = 0.5,                                            &
  seg_frac_stem_io(npft_max) = 0.25,                                           &
  seg_frac_leaf_io(npft_max) = 0.25,                                           &
  p50_root_io(npft_max) = rmdi,                                                &
  p50_stem_io(npft_max) = rmdi,                                                &
  p50_leaf_io(npft_max) = rmdi,                                                &
  p88_root_io(npft_max) = rmdi,                                                &
  p88_stem_io(npft_max) = rmdi,                                                &
  p88_leaf_io(npft_max) = rmdi,                                                &
  ! Reference LAI for kplant_model = 1 (root and stem segment
  ! conductances per unit ground area at this LAI; <= 0: the TRIFFID
  ! balanced LAI from canopy height).
  !
  ! MDK, 21/10/26
  lai_ref_k_io(npft_max) = 0.0,                                                &
  ! Cuticular leaf conductance (mmol H2O m-2 leaf s-1), the floor used when
  ! som_cuticular_leak > 0 (default 3, SurEau-Ecos Q. ilex, Ruffault 2022).
  ! The residual (minimum, gmin) conductance through the cuticle, leaky
  ! stomata and bark that goes on drying the plant after stomatal closure
  ! (Choat et al. 2018, Nature 558: 531-539); measured as gmin (e.g.
  ! Duursma et al. 2019, New Phytol., database mean ~4.9).
  !
  ! MDK, 23/10/26
  gcuticular_io(npft_max) = 3.0,                                               &
  ! Nonstomatal limitation (l_som_nsl): onset and zero point of the
  ! leaf-psi ramp on photosynthesis (MPa; missing = pftparm defaults 0 and
  ! -3 MPa, i.e. Dewar et al. 2022 Eqn 3(b)). Onset at the turgor loss
  ! point is an optional variant.
  psi_nsl_onset_io(npft_max) = rmdi,                                           &
  psi_nsl0_io(npft_max) = rmdi,                                                &
  ! CMax stomata (stomata_model = 6): Theta = a/2 * psi^2 + b * |psi|
  ! (umol m-2 s-1 MPa-2 and MPa-1; a required, b missing = 0).
  cmax_a_io(npft_max) = rmdi,                                                  &
  cmax_b_io(npft_max) = rmdi,                                                  &
  ! CGain stomata (stomata_model = 7): varpi (umol m-2 s-1; required).
  cgain_varpi_io(npft_max) = rmdi,                                             &
  ! Supply-loss stomata (stomata_model = 9): ci/ca of the carbon demand
  ! (missing = pftparm default 0.8).
  sl_cica_well_watered_io(npft_max) = rmdi,                                    &
  ! Curvature exponent of the soil moisture stress factor (missing = 1,
  ! linear).
  fsmc_q_io(npft_max) = rmdi,                                                  &
  ! Soil-water down-regulation of Vcmax/Jmax (l_som_vcmax_psi; missing =
  ! pftparm defaults -2 MPa and 2 MPa-1). psi_vcmax_tlp_io: the leaf
  ! turgor loss point (MPa) for vcmax_psi_model = 2.
  psi_vcmax_f_io(npft_max) = rmdi,                                             &
  sf_vcmax_io(npft_max) = rmdi,                                                &
  psi_vcmax_fmin_io(npft_max) = rmdi,                                          &
  psi_vcmax_tlp_io(npft_max) = rmdi,                                           &
  ! MDK, 19/12/26
  soil_litter_depth_io(npft_max) = rmdi,                                       &
  or_z0soil_fac_io(npft_max) = rmdi,                                           &
  ! cap_stem is the size of the stomatal optimisation's plant capacitance
  ! (l_som_capacitance or som_cuticular_leak > 0), per unit leaf area:
  ! C = cap_stem * L_ref, mmol H2O m-2 leaf MPa-1 (3000 = 0.11 mm per MPa
  ! at LAI 2.1). The default is close to Q. ilex (SurEau, Ruffault et al.
  ! 2022) and applies to every PFT once the store is on, grasses included.
  ! For Q. ilex it lies in 2050-4210 over DBH 4-13 cm: the whole-tree stem
  ! capacitance of
  ! Salomon et al. (2017, Plant Cell Environ. 40: 1379-1391,
  ! doi:10.1111/pce.12928, Fig. 6: refilling after the first autumn
  ! rains),
  !
  !   CS = 15.05 * exp(0.31 * DBH)   (g MPa-1 per tree),
  !
  ! divided by the leaf area (Rambal et al. 2004, via Limousin et al.
  ! 2009),
  !
  !   LA = 0.091 * DBH^1.875   (m2).
  !
  ! MDK, 05/11/26
  cap_stem_io(npft_max) = 3000.0,                                              &
  q10_leaf_io(npft_max) = rmdi,                                                &
  r_grow_io(npft_max) = rmdi,                                                  &
  rmass_io(npft_max) = rmdi,                                                   & ! JBaguley
  rootd_ft_io(npft_max) = rmdi,                                                &
  sigl_io(npft_max) = rmdi,                                                    &
  tef_io(npft_max) = rmdi,                                                     &
  tleaf_of_io(npft_max) = rmdi,                                                &
  tlow_io(npft_max) = rmdi,                                                    &
  tupp_io(npft_max) = rmdi,                                                    &
  vint_io(npft_max) = rmdi,                                                    &
  vsl_io(npft_max) = rmdi,                                                     &
  sug_yg_io(npft_max) = rmdi,                                                  &
  leaf_crit_io(npft_max) = rmdi,                                               & ! JBaguley
  z0hm_pft_io(npft_max) = rmdi,                                                &
  z0hm_classic_pft_io(npft_max) = rmdi,                                        &
  z0v_io(npft_max) = rmdi,                                                     &
  sox_a_io(npft_max) = rmdi,                                                   &
  sox_p50_io(npft_max) = rmdi,                                                 &
  sox_rp_min_io(npft_max) = rmdi,                                              &
  ximpair_leaf_weight_io(npft_max) = rmdi,                                     &
  ximpair_new_kmax_weight_io(npft_max) = rmdi,                                 &
  ximpair_threshold_fraction_io(npft_max) = rmdi,                              &
  ximpair_tau_leaf_io(npft_max) = rmdi,                                        &
  ximpair_lai_min_io(npft_max) = rmdi,                                         &
  ! MDK, 17/10/26
  nsc_flush_io(npft_max) = rmdi,                                               &
  nsc_kc_io(npft_max) = rmdi,                                                  &
  nsc_reserve_frac_io(npft_max) = rmdi,                                        &
  nsc_tau_load_io(npft_max) = rmdi,                                            &
  nsc_wmax_fac_io(npft_max) = rmdi,                                            &
  nsc_g_starv_io(npft_max) = rmdi,                                             &
  hydmort_mu_io(npft_max) = rmdi,                                              &
  hydmort_width_io(npft_max) = rmdi,                                           &
  hydmort_plc_bg_io(npft_max) = rmdi,                                          &
  nsc_psi_turg_full_io(npft_max) = rmdi,                                       &
  nsc_psi_turg_zero_io(npft_max) = rmdi,                                       &
  wood_density_io(npft_max) = rmdi,                                            &
  xyl_lumen_frac_io(npft_max) = rmdi,                                          &
  leaf_width_io(npft_max) = rmdi,                                              &
  vcmax_ont_kd_io(npft_max) = rmdi,                                            &
  vcmax_ont_t90_io(npft_max) = rmdi,                                           &
  vcmax_ont_phi0_io(npft_max) = rmdi,                                          &
  vcmax_ont_chl_io(npft_max) = rmdi,                                           &
  rd_r0_io(npft_max) = rmdi,                                                   &
  nsc_t_grow_zero_io(npft_max) = rmdi,                                         &
  nsc_t_grow_full_io(npft_max) = rmdi,                                         &
  nsc_grow_start_doy_io(npft_max) = rmdi,                                      &
  nsc_grow_end_doy_io(npft_max) = rmdi,                                        &
  nsc_flush_start_doy_io(npft_max) = rmdi,                                     &
  nsc_flush_days_io(npft_max) = rmdi,                                          &
  nsc_overflow_resp_io(npft_max) = rmdi,                                       &
  nsc_cmax_io(npft_max) = rmdi,                                                &
  nsc_xylem_cond_ratio_io(npft_max) = rmdi,                                    &
  nsc_heartwood_rate_io(npft_max) = rmdi,                                      &
  nsc_grow_thresh_io(npft_max) = rmdi,                                         &
  nsc_sink_days_io(npft_max) = rmdi,                                           &
  nsc_sink_beta_min_io(npft_max) = rmdi,                                       &
  nsc_ring_cond_efold_io(npft_max) = rmdi,                                     &
  nsc_ring_func_doy_io(npft_max) = rmdi,                                       &
  nsc_earlywood_carbon_frac_io(npft_max) = rmdi,                               &
  nsc_earlywood_cond_frac_io(npft_max) = rmdi,                                 &
  nsc_earlywood_winter_frac_io(npft_max) = rmdi,                               &
  nsc_earlywood_mature_days_io(npft_max) = rmdi,                               &
  rootd_max_ft_io(npft_max) = rmdi,                                            &
  phen_psi_tlp_io(npft_max) = rmdi,                                            &
  phen_dfbleaf_io(npft_max) = rmdi,                                            &
  phen_ndays_io(npft_max) = rmdi,                                              &
  shed_la50_io(npft_max) = rmdi,                                              &
  shed_la_width_io(npft_max) = rmdi,                                          &
  shed_fmin_io(npft_max) = rmdi,                                              &
  ctmax_1h_io(npft_max) = rmdi,                                               &
  z_tdt_io(npft_max) = rmdi,                                                  &
  tcrit_heat_io(npft_max) = rmdi,                                             &
  krep_ref_io(npft_max) = rmdi,                                               &
  krep_dec_io(npft_max) = rmdi,                                               &
  krep_t_hi_io(npft_max) = rmdi,                                              &
  shed_heat_sens_io(npft_max) = rmdi,                                         &
  heat_loss_slope_io(npft_max) = rmdi,                                        &
  heat_acclim_slope_io(npft_max) = rmdi,                                      &
  heat_acclim_tref_io(npft_max) = rmdi,                                       &
  phen_bb_doy_io(npft_max) = rmdi,                                             &
  phen_bb_gdd_io(npft_max) = rmdi,                                             &
  phen_bb_tbase_io(npft_max) = rmdi,                                           &
  phen_bb_min_days_io(npft_max) = rmdi,                                       &
  phen_sen_pstart_io(npft_max) = rmdi,                                        &
  phen_sen_tb_io(npft_max) = rmdi,                                            &
  phen_sen_x_io(npft_max) = rmdi,                                             &
  phen_sen_y_io(npft_max) = rmdi,                                             &
  phen_sen_fp_io(npft_max) = rmdi,                                            &
  phen_sen_ycrit_io(npft_max) = rmdi,                                         &
  phen_sen_fall_days_io(npft_max) = rmdi

! Retired: the sensitivity of the canopy cap on the locked-in xylem loss
! (l_ximpair_leaf_loss), replaced by the Trugman response
! (nsc_damage_response = 1). Read only so that old namelists still work;
! a value set is ignored, with a warning.
!
! MDK, 09/11/26
REAL(KIND=real_jlslsm) :: ximpair_leaf_sens_io(npft_max) = rmdi
!---------------------------------------------------------------------
! Set up a namelist for reading and writing these arrays
!---------------------------------------------------------------------
NAMELIST  / jules_pftparm/                                                     &
#if !defined(UM_JULES)
  calc_rz_psi_io,  canht_ft_io,      lai_io,                                   & ! JBaguley
  fsmc_mod_io,     psi_close_io,     psi_open_io,                              &
  min_gl_pft_io,   min_rootc_pft_io, root_psi_crit_io,                         & ! JBaguley
  root_radi_pft_io,rootc_density_pft_io,                                       & ! JBaguley
#endif
  a_wl_io,         a_ws_io,          aef_io,                                   &
  act_jmax_io,     act_vcmax_io,     albsnc_max_io,                            &
  albsnc_min_io,   albsnf_max_io,    albsnf_maxl_io,                           &
  albsnf_maxu_io,  alpha_io,         alpha_elec_io,                            &
  alnir_io,        alnirl_io,        alniru_io,                                &
  alpar_io,        alparl_io,        alparu_io,                                &
  avg_ba_io,       b_wl_io,          c3_io,                                    &
  can_struct_a_io, catch0_io,        ccleaf_max_io,                            &
  ccleaf_min_io,   ccwood_max_io,    ccwood_min_io,                            &
  ci_st_io,        pft_conductance_model_io,                                   & ! JBaguley
  pft_xylem_impairment_model_io,                                               & ! JBaguley
  seg_root_vc_io,                                                              &
  dcatch_dlai_io,  deact_jmax_io,    deact_vcmax_io,                           &
  dfp_dcuo_io,     dgl_dm_io,        dgl_dt_io,                                &
  dqcrit_io,       ds_jmax_io,       ds_vcmax_io,                              &
  dust_veg_scj_io, dz0v_dh_io,       emis_pft_io,                              &
  eta_sl_io,       f0_io,            fef_bc_io,                                &
  fef_ch4_io,      fef_co_io,        fef_co2_io,                               &
  fef_nox_io,      fef_oc_io,        fef_so2_io,                               &
  fef_c2h4_io,     fef_c2h6_io,      fef_c3h8_io,                              &
  fef_hcho_io,     fef_mecho_io,                                               &
  fef_nh3_io,      fef_dms_io,                                                 &
  fd_io,           fire_mort_io,     fl_o3_ct_io,                              &
  fsmc_of_io,      fsmc_p0_io,       sug_g0_io,                                &
  g1_stomata_io,   g_leaf_0_io,      glmin_io,                                 &
  gpp_st_io,       sug_grec_io,      gsoil_f_io,                               &
  hw_sw_io,        ief_io,           infil_f_io,                               &
  irrig_pft_io,                                                                &
  jv25_ratio_io,   kcrit_fractional_loss_io,                                   & ! JBaguley
  kext_io,         kmax_pft_io,                                                & ! JBaguley
  kn_io,                                    &
  knl_io,          kpar_io,          lai_alb_lim_io,                           &
  lma_io,          mef_io,           neff_io,                                  &
  nl0_io,          nmass_io,         nr_io,                                    &
  nr_nl_io,        ns_nl_io,         nsw_io,                                   &
  omega_io,        omegal_io,        omegau_io,                                &
  omnir_io,        omnirl_io,        omniru_io,                                &
  orient_io,       p50_io,           p88_io,                                   & ! JBaguley
  seg_frac_root_io, seg_frac_stem_io, seg_frac_leaf_io,                        &
  p50_root_io,     p50_stem_io,      p50_leaf_io,                              &
  p88_root_io,     p88_stem_io,      p88_leaf_io,                              &
  lai_ref_k_io,                                                                &
  gcuticular_io,         psi_nsl_onset_io, psi_nsl0_io,                        &
  cmax_a_io,       cmax_b_io,        cgain_varpi_io,                           &
  sl_cica_well_watered_io,                                                     &
  fsmc_q_io,       psi_vcmax_f_io,   sf_vcmax_io,      psi_vcmax_fmin_io,      &
  psi_vcmax_tlp_io,                                                            &
  soil_litter_depth_io, or_z0soil_fac_io,                                      &
  cap_stem_io,                                                                 &
  q10_leaf_io,      r_grow_io,                                                 &
  rmass_io,        rootd_ft_io,      sigl_io,                                  & !JBaguley
  tef_io,          tleaf_of_io,      tlow_io,                                  &
  tupp_io,         vint_io,          vsl_io,                                   &
  sug_yg_io,       leaf_crit_io,     z0hm_pft_io,                              & !JBaguley
  z0hm_classic_pft_io,               z0v_io,                                   &
  sox_a_io,        sox_p50_io,       sox_rp_min_io,                            &
  ximpair_leaf_weight_io,            ximpair_new_kmax_weight_io,               &
  ximpair_threshold_fraction_io,                                               &
  ximpair_psi_driver_io,                                                       &
  ximpair_reset_mmdd_io,                                                       &
  ximpair_tau_leaf_io,                                                         &
  ximpair_lai_min_io,                                                          &
  nsc_flush_io,    nsc_kc_io,        nsc_reserve_frac_io,                      &
  nsc_tau_load_io, nsc_wmax_fac_io,                                            &
  nsc_g_starv_io,                                                              &
  hydmort_mu_io, hydmort_width_io, hydmort_plc_bg_io,                          &
  nsc_psi_turg_full_io, nsc_psi_turg_zero_io, nsc_t_grow_zero_io,              &
  wood_density_io, xyl_lumen_frac_io, rd_r0_io, leaf_width_io,                 &
  vcmax_ont_kd_io, vcmax_ont_t90_io, vcmax_ont_phi0_io, vcmax_ont_chl_io,      &
  vcmax_ont_pft_io,                                                            &
  nsc_t_grow_full_io, nsc_overflow_resp_io,                                    &
  nsc_grow_start_doy_io, nsc_grow_end_doy_io, nsc_flush_start_doy_io,         &
  nsc_flush_days_io,                                                          &
  nsc_cmax_io, phen_psi_tlp_io,                                                &
  nsc_xylem_cond_ratio_io,                                                     &
  nsc_heartwood_rate_io, nsc_grow_thresh_io,                                   &
  nsc_sink_days_io, nsc_sink_beta_min_io,                                      &
  nsc_ring_cond_efold_io,                                                      &
  nsc_ring_func_doy_io, rootd_max_ft_io,                                       &
  nsc_earlywood_carbon_frac_io, nsc_earlywood_cond_frac_io,                    &
  nsc_earlywood_winter_frac_io, nsc_earlywood_mature_days_io,                  &
  phen_dfbleaf_io, phen_ndays_io,                                             &
  shed_la50_io, shed_la_width_io, shed_fmin_io,                                &
  ctmax_1h_io, z_tdt_io, tcrit_heat_io, krep_ref_io, krep_dec_io,              &
  krep_t_hi_io, shed_heat_sens_io, heat_loss_slope_io,                         &
  heat_acclim_slope_io, heat_acclim_tref_io,                                  &
  phen_bb_doy_io, phen_bb_gdd_io, phen_bb_tbase_io, phen_bb_min_days_io,     &
  phen_sen_pstart_io, phen_sen_tb_io, phen_sen_x_io, phen_sen_y_io,           &
  phen_sen_fp_io, phen_sen_ycrit_io, phen_sen_fall_days_io,                   &
  ximpair_leaf_sens_io

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='PFTPARM_IO'

CONTAINS

#if defined(UM_JULES)
SUBROUTINE read_nml_jules_pftparm (unitnumber)

! Description:
!  Read the JULES_PFTPARM namelist

USE setup_namelist, ONLY: setup_nml_type
USE check_iostat_mod, ONLY:  check_iostat
USE UM_parcore,       ONLY:  mype
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
USE errormessagelength_mod, ONLY: errormessagelength
IMPLICIT NONE

! Subroutine arguments
INTEGER, INTENT(IN) :: unitnumber
INTEGER :: my_comm
INTEGER :: mpl_nml_type
INTEGER :: ErrorStatus
INTEGER :: icode
REAL(KIND=jprb)               :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='READ_NML_JULES_PFTPARM'
INTEGER(KIND=jpim), PARAMETER          :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER          :: zhook_out = 1
CHARACTER(LEN=errormessagelength) :: iomessage

! set number of each type of variable in my_namelist type
INTEGER, PARAMETER :: no_of_types = 2
INTEGER, PARAMETER :: n_int = 9 * npft_max ! = the INTEGER arrays in
                                          ! my_namelist: c3, irrig_pft,
                                          ! orient, pft_conductance_model,
                                          ! pft_xylem_impairment_model,
                                          ! ximpair_psi_driver,
                                          ! ximpair_reset_mmdd,
                                          ! seg_root_vc, vcmax_ont_pft
                                          !
                                          ! MDK, 08/12/26
INTEGER, PARAMETER :: n_real = 210 * npft_max ! = the REAL arrays in
                                             ! my_namelist (all REAL
                                             ! pftparm arrays incl. xylem
                                             ! impairment, the store and
                                             ! hydmort; count the REAL
                                             ! declarations of the type)
                                             !
                                             ! MDK, 18/12/26

TYPE :: my_namelist
  SEQUENCE
  INTEGER :: c3_io(npft_max)
  INTEGER :: irrig_pft_io(npft_max)
  INTEGER :: orient_io(npft_max)
  INTEGER :: pft_conductance_model_io(npft_max) ! JBaguley
  INTEGER :: pft_xylem_impairment_model_io(npft_max) ! JBaguley
  INTEGER :: ximpair_psi_driver_io(npft_max)
  INTEGER :: ximpair_reset_mmdd_io(npft_max)
  INTEGER :: seg_root_vc_io(npft_max)
  INTEGER :: vcmax_ont_pft_io(npft_max)   ! MDK, 08/12/26
  REAL(KIND=real_jlslsm) :: a_wl_io(npft_max)
  REAL(KIND=real_jlslsm) :: a_ws_io(npft_max)
  REAL(KIND=real_jlslsm) :: act_jmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: act_vcmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: aef_io(npft_max)
  REAL(KIND=real_jlslsm) :: albsnc_max_io(npft_max)
  REAL(KIND=real_jlslsm) :: albsnc_min_io(npft_max)
  REAL(KIND=real_jlslsm) :: albsnf_max_io(npft_max)
  REAL(KIND=real_jlslsm) :: albsnf_maxl_io(npft_max)
  REAL(KIND=real_jlslsm) :: albsnf_maxu_io(npft_max)
  REAL(KIND=real_jlslsm) :: alpha_io(npft_max)
  REAL(KIND=real_jlslsm) :: alpha_elec_io(npft_max)
  REAL(KIND=real_jlslsm) :: alnir_io(npft_max)
  REAL(KIND=real_jlslsm) :: alnirl_io(npft_max)
  REAL(KIND=real_jlslsm) :: alniru_io(npft_max)
  REAL(KIND=real_jlslsm) :: alpar_io(npft_max)
  REAL(KIND=real_jlslsm) :: alparl_io(npft_max)
  REAL(KIND=real_jlslsm) :: alparu_io(npft_max)
  REAL(KIND=real_jlslsm) :: avg_ba_io(npft_max)
  REAL(KIND=real_jlslsm) :: b_wl_io(npft_max)
  REAL(KIND=real_jlslsm) :: can_struct_a_io(npft_max)
  REAL(KIND=real_jlslsm) :: catch0_io(npft_max)
  REAL(KIND=real_jlslsm) :: ccleaf_min_io(npft_max)
  REAL(KIND=real_jlslsm) :: ccleaf_max_io(npft_max)
  REAL(KIND=real_jlslsm) :: ccwood_min_io(npft_max)
  REAL(KIND=real_jlslsm) :: ccwood_max_io(npft_max)
  REAL(KIND=real_jlslsm) :: ci_st_io(npft_max)
  REAL(KIND=real_jlslsm) :: dcatch_dlai_io(npft_max)
  REAL(KIND=real_jlslsm) :: deact_jmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: deact_vcmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: dfp_dcuo_io(npft_max)
  REAL(KIND=real_jlslsm) :: dgl_dm_io(npft_max)
  REAL(KIND=real_jlslsm) :: dgl_dt_io(npft_max)
  REAL(KIND=real_jlslsm) :: dqcrit_io(npft_max)
  REAL(KIND=real_jlslsm) :: ds_jmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: ds_vcmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: dust_veg_scj_io(npft_max)
  REAL(KIND=real_jlslsm) :: dz0v_dh_io(npft_max)
  REAL(KIND=real_jlslsm) :: emis_pft_io(npft_max)
  REAL(KIND=real_jlslsm) :: eta_sl_io(npft_max)
  REAL(KIND=real_jlslsm) :: f0_io(npft_max)
  REAL(KIND=real_jlslsm) :: fd_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_bc_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_ch4_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_co_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_co2_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_nox_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_oc_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_so2_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_c2h4_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_c2h6_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_c3h8_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_hcho_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_mecho_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_nh3_io(npft_max)
  REAL(KIND=real_jlslsm) :: fef_dms_io(npft_max)
  REAL(KIND=real_jlslsm) :: fire_mort_io(npft_max)
  REAL(KIND=real_jlslsm) :: fl_o3_ct_io(npft_max)
  REAL(KIND=real_jlslsm) :: fsmc_of_io(npft_max)
  REAL(KIND=real_jlslsm) :: fsmc_p0_io(npft_max)
  REAL(KIND=real_jlslsm) :: sug_g0_io(npft_max)
  REAL(KIND=real_jlslsm) :: g1_stomata_io(npft_max)
  REAL(KIND=real_jlslsm) :: g_leaf_0_io(npft_max)
  REAL(KIND=real_jlslsm) :: glmin_io(npft_max)
  REAL(KIND=real_jlslsm) :: gpp_st_io(npft_max)
  REAL(KIND=real_jlslsm) :: sug_grec_io(npft_max)
  REAL(KIND=real_jlslsm) :: gsoil_f_io(npft_max)
  REAL(KIND=real_jlslsm) :: hw_sw_io(npft_max)
  REAL(KIND=real_jlslsm) :: ief_io(npft_max)
  REAL(KIND=real_jlslsm) :: infil_f_io(npft_max)
  REAL(KIND=real_jlslsm) :: jv25_ratio_io(npft_max)
  REAL(KIND=real_jlslsm) :: kcrit_fractional_loss_io(npft_max) ! JBaguley
  REAL(KIND=real_jlslsm) :: kext_io(npft_max)
  REAL(KIND=real_jlslsm) :: kmax_pft_io(npft_max) ! JBaguley
  REAL(KIND=real_jlslsm) :: kn_io(npft_max)
  REAL(KIND=real_jlslsm) :: knl_io(npft_max)
  REAL(KIND=real_jlslsm) :: kpar_io(npft_max)
  REAL(KIND=real_jlslsm) :: lai_alb_lim_io(npft_max)
  REAL(KIND=real_jlslsm) :: lma_io(npft_max)
  REAL(KIND=real_jlslsm) :: mef_io(npft_max)
  REAL(KIND=real_jlslsm) :: neff_io(npft_max)
  REAL(KIND=real_jlslsm) :: nl0_io(npft_max)
  REAL(KIND=real_jlslsm) :: nmass_io(npft_max)
  REAL(KIND=real_jlslsm) :: nr_io(npft_max)
  REAL(KIND=real_jlslsm) :: nr_nl_io(npft_max)
  REAL(KIND=real_jlslsm) :: ns_nl_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsw_io(npft_max)
  REAL(KIND=real_jlslsm) :: omega_io(npft_max)
  REAL(KIND=real_jlslsm) :: omegal_io(npft_max)
  REAL(KIND=real_jlslsm) :: omegau_io(npft_max)
  REAL(KIND=real_jlslsm) :: omnir_io(npft_max)
  REAL(KIND=real_jlslsm) :: omnirl_io(npft_max)
  REAL(KIND=real_jlslsm) :: omniru_io(npft_max)
  REAL(KIND=real_jlslsm) :: p50_io(npft_max) ! JBaguley
  REAL(KIND=real_jlslsm) :: p88_io(npft_max) ! JBaguley
  REAL(KIND=real_jlslsm) :: seg_frac_root_io(npft_max)
  REAL(KIND=real_jlslsm) :: lai_ref_k_io(npft_max)
  REAL(KIND=real_jlslsm) :: gcuticular_io(npft_max)
  REAL(KIND=real_jlslsm) :: psi_nsl_onset_io(npft_max)
  REAL(KIND=real_jlslsm) :: psi_nsl0_io(npft_max)
  REAL(KIND=real_jlslsm) :: cmax_a_io(npft_max)
  REAL(KIND=real_jlslsm) :: cmax_b_io(npft_max)
  REAL(KIND=real_jlslsm) :: cgain_varpi_io(npft_max)
  REAL(KIND=real_jlslsm) :: sl_cica_well_watered_io(npft_max)
  REAL(KIND=real_jlslsm) :: fsmc_q_io(npft_max)
  REAL(KIND=real_jlslsm) :: psi_vcmax_f_io(npft_max)
  REAL(KIND=real_jlslsm) :: sf_vcmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: psi_vcmax_fmin_io(npft_max)
  REAL(KIND=real_jlslsm) :: psi_vcmax_tlp_io(npft_max)
  REAL(KIND=real_jlslsm) :: soil_litter_depth_io(npft_max)
  REAL(KIND=real_jlslsm) :: or_z0soil_fac_io(npft_max)
  REAL(KIND=real_jlslsm) :: cap_stem_io(npft_max)
  REAL(KIND=real_jlslsm) :: seg_frac_stem_io(npft_max)
  REAL(KIND=real_jlslsm) :: seg_frac_leaf_io(npft_max)
  REAL(KIND=real_jlslsm) :: p50_root_io(npft_max)
  REAL(KIND=real_jlslsm) :: p50_stem_io(npft_max)
  REAL(KIND=real_jlslsm) :: p50_leaf_io(npft_max)
  REAL(KIND=real_jlslsm) :: p88_root_io(npft_max)
  REAL(KIND=real_jlslsm) :: p88_stem_io(npft_max)
  REAL(KIND=real_jlslsm) :: p88_leaf_io(npft_max)
  REAL(KIND=real_jlslsm) :: q10_leaf_io(npft_max)
  REAL(KIND=real_jlslsm) :: r_grow_io(npft_max)
  REAL(KIND=real_jlslsm) :: rmass_io(npft_max) ! JBaguley
  REAL(KIND=real_jlslsm) :: rootd_ft_io(npft_max)
  REAL(KIND=real_jlslsm) :: sigl_io(npft_max)
  REAL(KIND=real_jlslsm) :: tef_io(npft_max)
  REAL(KIND=real_jlslsm) :: tleaf_of_io(npft_max)
  REAL(KIND=real_jlslsm) :: tlow_io(npft_max)
  REAL(KIND=real_jlslsm) :: tupp_io(npft_max)
  REAL(KIND=real_jlslsm) :: vint_io(npft_max)
  REAL(KIND=real_jlslsm) :: vsl_io(npft_max)
  REAL(KIND=real_jlslsm) :: sug_yg_io(npft_max)
  REAL(KIND=real_jlslsm) :: leaf_crit_io(npft_max) ! JBaguley
  REAL(KIND=real_jlslsm) :: z0hm_pft_io(npft_max)
  REAL(KIND=real_jlslsm) :: z0hm_classic_pft_io(npft_max)
  REAL(KIND=real_jlslsm) :: z0v_io(npft_max)
  REAL(KIND=real_jlslsm) :: sox_a_io(npft_max)
  REAL(KIND=real_jlslsm) :: sox_p50_io(npft_max)
  REAL(KIND=real_jlslsm) :: sox_rp_min_io(npft_max)
  REAL(KIND=real_jlslsm) :: ximpair_leaf_weight_io(npft_max)
  REAL(KIND=real_jlslsm) :: ximpair_new_kmax_weight_io(npft_max)
  REAL(KIND=real_jlslsm) :: ximpair_threshold_fraction_io(npft_max)
  REAL(KIND=real_jlslsm) :: ximpair_tau_leaf_io(npft_max)
  REAL(KIND=real_jlslsm) :: ximpair_lai_min_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_flush_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_kc_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_reserve_frac_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_tau_load_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_wmax_fac_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_g_starv_io(npft_max)
  REAL(KIND=real_jlslsm) :: hydmort_mu_io(npft_max)
  REAL(KIND=real_jlslsm) :: hydmort_width_io(npft_max)
  REAL(KIND=real_jlslsm) :: hydmort_plc_bg_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_psi_turg_full_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_psi_turg_zero_io(npft_max)
  REAL(KIND=real_jlslsm) :: wood_density_io(npft_max)
  REAL(KIND=real_jlslsm) :: xyl_lumen_frac_io(npft_max)
  REAL(KIND=real_jlslsm) :: leaf_width_io(npft_max)
  REAL(KIND=real_jlslsm) :: vcmax_ont_kd_io(npft_max)
  REAL(KIND=real_jlslsm) :: vcmax_ont_t90_io(npft_max)
  REAL(KIND=real_jlslsm) :: vcmax_ont_phi0_io(npft_max)
  REAL(KIND=real_jlslsm) :: vcmax_ont_chl_io(npft_max)
  REAL(KIND=real_jlslsm) :: rd_r0_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_t_grow_zero_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_t_grow_full_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_grow_start_doy_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_grow_end_doy_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_flush_start_doy_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_flush_days_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_overflow_resp_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_cmax_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_xylem_cond_ratio_io(npft_max)
  REAL(KIND=real_jlslsm) :: nsc_heartwood_rate_io(npft_max)   ! MDK, 29/10/26
  REAL(KIND=real_jlslsm) :: nsc_grow_thresh_io(npft_max)   ! MDK, 29/10/26
  REAL(KIND=real_jlslsm) :: nsc_sink_days_io(npft_max)   ! MDK, 31/10/26
  REAL(KIND=real_jlslsm) :: nsc_sink_beta_min_io(npft_max)   ! MDK, 31/10/26
  REAL(KIND=real_jlslsm) :: nsc_ring_cond_efold_io(npft_max)   ! MDK, 30/10/26
  REAL(KIND=real_jlslsm) :: nsc_ring_func_doy_io(npft_max)   ! MDK, 31/10/26
  REAL(KIND=real_jlslsm) :: nsc_earlywood_carbon_frac_io(npft_max)   ! MDK, 17/11/26
  REAL(KIND=real_jlslsm) :: nsc_earlywood_cond_frac_io(npft_max)   ! MDK, 17/11/26
  REAL(KIND=real_jlslsm) :: nsc_earlywood_winter_frac_io(npft_max)   ! MDK, 17/11/26
  REAL(KIND=real_jlslsm) :: nsc_earlywood_mature_days_io(npft_max)   ! MDK, 17/11/26
  REAL(KIND=real_jlslsm) :: rootd_max_ft_io(npft_max)   ! MDK, 16/11/26
  REAL(KIND=real_jlslsm) :: phen_psi_tlp_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_dfbleaf_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_ndays_io(npft_max)
  REAL(KIND=real_jlslsm) :: shed_la50_io(npft_max)
  REAL(KIND=real_jlslsm) :: shed_la_width_io(npft_max)
  REAL(KIND=real_jlslsm) :: shed_fmin_io(npft_max)
  REAL(KIND=real_jlslsm) :: ctmax_1h_io(npft_max)
  REAL(KIND=real_jlslsm) :: z_tdt_io(npft_max)
  REAL(KIND=real_jlslsm) :: tcrit_heat_io(npft_max)
  REAL(KIND=real_jlslsm) :: krep_ref_io(npft_max)
  REAL(KIND=real_jlslsm) :: krep_dec_io(npft_max)
  REAL(KIND=real_jlslsm) :: krep_t_hi_io(npft_max)
  REAL(KIND=real_jlslsm) :: shed_heat_sens_io(npft_max)
  REAL(KIND=real_jlslsm) :: heat_loss_slope_io(npft_max)
  REAL(KIND=real_jlslsm) :: heat_acclim_slope_io(npft_max)
  REAL(KIND=real_jlslsm) :: heat_acclim_tref_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_bb_doy_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_bb_gdd_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_bb_tbase_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_bb_min_days_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_sen_pstart_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_sen_tb_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_sen_x_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_sen_y_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_sen_fp_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_sen_ycrit_io(npft_max)
  REAL(KIND=real_jlslsm) :: phen_sen_fall_days_io(npft_max)
END TYPE my_namelist

TYPE (my_namelist) :: my_nml

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

CALL gc_get_communicator(my_comm, icode)

CALL setup_nml_type(no_of_types, mpl_nml_type, n_int_in = n_int,               &
                    n_real_in = n_real)

IF (mype == 0) THEN

  READ (UNIT = unitnumber, NML = jules_pftparm, IOSTAT = errorstatus,          &
        IOMSG = iomessage)
  CALL check_iostat(errorstatus, "namelist jules_pftparm",                     &
           iomessage)

  my_nml % a_wl_io        = a_wl_io
  my_nml % a_ws_io        = a_ws_io
  my_nml % act_jmax_io    = act_jmax_io
  my_nml % act_vcmax_io   = act_vcmax_io
  my_nml % aef_io         = aef_io
  my_nml % albsnc_max_io  = albsnc_max_io
  my_nml % albsnc_min_io  = albsnc_min_io
  my_nml % albsnf_max_io  = albsnf_max_io
  my_nml % albsnf_maxl_io = albsnf_maxl_io
  my_nml % albsnf_maxu_io = albsnf_maxu_io
  my_nml % alpha_io       = alpha_io
  my_nml % alpha_elec_io  = alpha_elec_io
  my_nml % alnir_io       = alnir_io
  my_nml % alnirl_io      = alnirl_io
  my_nml % alniru_io      = alniru_io
  my_nml % alpar_io       = alpar_io
  my_nml % alparl_io      = alparl_io
  my_nml % alparu_io      = alparu_io
  my_nml % avg_ba_io      = avg_ba_io
  my_nml % b_wl_io        = b_wl_io
  my_nml % c3_io          = c3_io
  my_nml % can_struct_a_io = can_struct_a_io
  my_nml % catch0_io      = catch0_io
  my_nml % ccleaf_min_io  = ccleaf_min_io
  my_nml % ccleaf_max_io  = ccleaf_max_io
  my_nml % ccwood_min_io  = ccwood_min_io
  my_nml % ccwood_max_io  = ccwood_max_io
  my_nml % ci_st_io       = ci_st_io
  my_nml % pft_conductance_model_io = pft_conductance_model_io ! JBaguley
  my_nml % pft_xylem_impairment_model_io = pft_xylem_impairment_model_io ! JBaguley
  my_nml % ximpair_psi_driver_io = ximpair_psi_driver_io
  my_nml % ximpair_reset_mmdd_io = ximpair_reset_mmdd_io
  my_nml % seg_root_vc_io = seg_root_vc_io
  my_nml % vcmax_ont_pft_io = vcmax_ont_pft_io
  my_nml % dcatch_dlai_io = dcatch_dlai_io
  my_nml % deact_jmax_io  = deact_jmax_io
  my_nml % deact_vcmax_io = deact_vcmax_io
  my_nml % dfp_dcuo_io    = dfp_dcuo_io
  my_nml % dgl_dm_io      = dgl_dm_io
  my_nml % dgl_dt_io      = dgl_dt_io
  my_nml % dqcrit_io      = dqcrit_io
  my_nml % ds_jmax_io     = ds_jmax_io
  my_nml % ds_vcmax_io    = ds_vcmax_io
  my_nml % dust_veg_scj_io = dust_veg_scj_io
  my_nml % dz0v_dh_io     = dz0v_dh_io
  my_nml % emis_pft_io    = emis_pft_io
  my_nml % eta_sl_io      = eta_sl_io
  my_nml % f0_io          = f0_io
  my_nml % fd_io          = fd_io
  my_nml % fef_bc_io      = fef_bc_io
  my_nml % fef_ch4_io     = fef_ch4_io
  my_nml % fef_co_io      = fef_co_io
  my_nml % fef_co2_io     = fef_co2_io
  my_nml % fef_nox_io     = fef_nox_io
  my_nml % fef_oc_io      = fef_oc_io
  my_nml % fef_so2_io     = fef_so2_io
  my_nml % fef_c2h4_io    = fef_c2h4_io
  my_nml % fef_c2h6_io    = fef_c2h6_io
  my_nml % fef_c3h8_io    = fef_c3h8_io
  my_nml % fef_hcho_io    = fef_hcho_io
  my_nml % fef_mecho_io   = fef_mecho_io
  my_nml % fef_nh3_io     = fef_nh3_io
  my_nml % fef_dms_io     = fef_dms_io
  my_nml % fire_mort_io   = fire_mort_io
  my_nml % fl_o3_ct_io    = fl_o3_ct_io
  my_nml % fsmc_of_io     = fsmc_of_io
  my_nml % fsmc_p0_io     = fsmc_p0_io
  my_nml % sug_g0_io      = sug_g0_io
  my_nml % g1_stomata_io  = g1_stomata_io
  my_nml % g_leaf_0_io    = g_leaf_0_io
  my_nml % glmin_io       = glmin_io
  my_nml % gpp_st_io      = gpp_st_io
  my_nml % sug_grec_io    = sug_grec_io
  my_nml % gsoil_f_io     = gsoil_f_io
  my_nml % hw_sw_io       = hw_sw_io
  my_nml % ief_io         = ief_io
  my_nml % infil_f_io     = infil_f_io
  my_nml % irrig_pft_io   = irrig_pft_io
  my_nml % jv25_ratio_io  = jv25_ratio_io
  my_nml % kcrit_fractional_loss_io = kcrit_fractional_loss_io ! JBaguley
  my_nml % kext_io        = kext_io
  my_nml % kmax_pft_io    = kmax_pft_io ! JBaguley
  my_nml % kn_io          = kn_io
  my_nml % knl_io         = knl_io
  my_nml % kpar_io        = kpar_io
  my_nml % lai_alb_lim_io = lai_alb_lim_io
  my_nml % lma_io         = lma_io
  my_nml % mef_io         = mef_io
  my_nml % neff_io        = neff_io
  my_nml % nl0_io         = nl0_io
  my_nml % nmass_io       = nmass_io
  my_nml % nr_io          = nr_io
  my_nml % nr_nl_io       = nr_nl_io
  my_nml % ns_nl_io       = ns_nl_io
  my_nml % nsw_io         = nsw_io
  my_nml % omega_io       = omega_io
  my_nml % omegal_io      = omegal_io
  my_nml % omegau_io      = omegau_io
  my_nml % omnir_io       = omnir_io
  my_nml % omnirl_io      = omnirl_io
  my_nml % omniru_io      = omniru_io
  my_nml % orient_io      = orient_io
  my_nml % p50_io         = p50_io ! JBaguley
  my_nml % p88_io         = p88_io ! JBaguley
  my_nml % seg_frac_root_io = seg_frac_root_io
  my_nml % lai_ref_k_io  = lai_ref_k_io
  my_nml % gcuticular_io        = gcuticular_io
  my_nml % psi_nsl_onset_io = psi_nsl_onset_io
  my_nml % psi_nsl0_io    = psi_nsl0_io
  my_nml % cmax_a_io      = cmax_a_io
  my_nml % cmax_b_io      = cmax_b_io
  my_nml % cgain_varpi_io = cgain_varpi_io
  my_nml % sl_cica_well_watered_io = sl_cica_well_watered_io
  my_nml % fsmc_q_io      = fsmc_q_io
  my_nml % psi_vcmax_f_io = psi_vcmax_f_io
  my_nml % sf_vcmax_io    = sf_vcmax_io
  my_nml % psi_vcmax_fmin_io = psi_vcmax_fmin_io
  my_nml % psi_vcmax_tlp_io = psi_vcmax_tlp_io
  my_nml % soil_litter_depth_io = soil_litter_depth_io
  my_nml % or_z0soil_fac_io = or_z0soil_fac_io
  my_nml % cap_stem_io    = cap_stem_io
  my_nml % seg_frac_stem_io = seg_frac_stem_io
  my_nml % seg_frac_leaf_io = seg_frac_leaf_io
  my_nml % p50_root_io    = p50_root_io
  my_nml % p50_stem_io    = p50_stem_io
  my_nml % p50_leaf_io    = p50_leaf_io
  my_nml % p88_root_io    = p88_root_io
  my_nml % p88_stem_io    = p88_stem_io
  my_nml % p88_leaf_io    = p88_leaf_io
  my_nml % q10_leaf_io    = q10_leaf_io
  my_nml % r_grow_io      = r_grow_io
  my_nml % rmass_io       = rmass_io ! JBaguley
  my_nml % rootd_ft_io    = rootd_ft_io
  my_nml % sigl_io        = sigl_io
  my_nml % tef_io         = tef_io
  my_nml % tleaf_of_io    = tleaf_of_io
  my_nml % tlow_io        = tlow_io
  my_nml % tupp_io        = tupp_io
  my_nml % vint_io        = vint_io
  my_nml % vsl_io         = vsl_io
  my_nml % sug_yg_io      = sug_yg_io
  my_nml % leaf_crit_io   = leaf_crit_io
  my_nml % z0hm_pft_io    = z0hm_pft_io
  my_nml % z0hm_classic_pft_io = z0hm_classic_pft_io
  my_nml % z0v_io         = z0v_io
  my_nml % sox_a_io       = sox_a_io
  my_nml % sox_p50_io     = sox_p50_io
  my_nml % sox_rp_min_io  = sox_rp_min_io
  my_nml % ximpair_leaf_weight_io = ximpair_leaf_weight_io
  my_nml % ximpair_new_kmax_weight_io = ximpair_new_kmax_weight_io
  my_nml % ximpair_threshold_fraction_io = ximpair_threshold_fraction_io
  my_nml % ximpair_tau_leaf_io = ximpair_tau_leaf_io
  my_nml % ximpair_lai_min_io = ximpair_lai_min_io
  my_nml % nsc_flush_io = nsc_flush_io
  my_nml % nsc_kc_io = nsc_kc_io
  my_nml % nsc_reserve_frac_io = nsc_reserve_frac_io
  my_nml % nsc_tau_load_io = nsc_tau_load_io
  my_nml % nsc_wmax_fac_io = nsc_wmax_fac_io
  my_nml % nsc_g_starv_io = nsc_g_starv_io
  my_nml % hydmort_mu_io = hydmort_mu_io
  my_nml % hydmort_width_io = hydmort_width_io
  my_nml % hydmort_plc_bg_io = hydmort_plc_bg_io
  my_nml % nsc_psi_turg_full_io = nsc_psi_turg_full_io
  my_nml % nsc_psi_turg_zero_io = nsc_psi_turg_zero_io
  my_nml % wood_density_io = wood_density_io
  my_nml % xyl_lumen_frac_io = xyl_lumen_frac_io
  my_nml % leaf_width_io = leaf_width_io
  my_nml % vcmax_ont_kd_io = vcmax_ont_kd_io
  my_nml % vcmax_ont_t90_io = vcmax_ont_t90_io
  my_nml % vcmax_ont_phi0_io = vcmax_ont_phi0_io
  my_nml % vcmax_ont_chl_io = vcmax_ont_chl_io
  my_nml % rd_r0_io = rd_r0_io
  my_nml % nsc_t_grow_zero_io = nsc_t_grow_zero_io
  my_nml % nsc_t_grow_full_io = nsc_t_grow_full_io
  my_nml % nsc_grow_start_doy_io = nsc_grow_start_doy_io
  my_nml % nsc_grow_end_doy_io = nsc_grow_end_doy_io
  my_nml % nsc_flush_start_doy_io = nsc_flush_start_doy_io
  my_nml % nsc_flush_days_io = nsc_flush_days_io
  my_nml % nsc_overflow_resp_io = nsc_overflow_resp_io
  my_nml % nsc_cmax_io = nsc_cmax_io
  my_nml % nsc_xylem_cond_ratio_io = nsc_xylem_cond_ratio_io
  my_nml % nsc_heartwood_rate_io = nsc_heartwood_rate_io   ! MDK, 29/10/26
  my_nml % nsc_grow_thresh_io = nsc_grow_thresh_io   ! MDK, 29/10/26
  my_nml % nsc_sink_days_io = nsc_sink_days_io   ! MDK, 31/10/26
  my_nml % nsc_sink_beta_min_io = nsc_sink_beta_min_io   ! MDK, 31/10/26
  my_nml % nsc_ring_cond_efold_io = nsc_ring_cond_efold_io   ! MDK, 30/10/26
  my_nml % nsc_ring_func_doy_io = nsc_ring_func_doy_io   ! MDK, 31/10/26
  my_nml % nsc_earlywood_carbon_frac_io = nsc_earlywood_carbon_frac_io   ! MDK, 17/11/26
  my_nml % nsc_earlywood_cond_frac_io = nsc_earlywood_cond_frac_io   ! MDK, 17/11/26
  my_nml % nsc_earlywood_winter_frac_io = nsc_earlywood_winter_frac_io   ! MDK, 17/11/26
  my_nml % nsc_earlywood_mature_days_io = nsc_earlywood_mature_days_io   ! MDK, 17/11/26
  my_nml % rootd_max_ft_io = rootd_max_ft_io   ! MDK, 16/11/26
  my_nml % phen_psi_tlp_io = phen_psi_tlp_io
  my_nml % phen_dfbleaf_io = phen_dfbleaf_io
  my_nml % phen_ndays_io = phen_ndays_io
  my_nml % shed_la50_io = shed_la50_io
  my_nml % shed_la_width_io = shed_la_width_io
  my_nml % shed_fmin_io = shed_fmin_io
  my_nml % ctmax_1h_io = ctmax_1h_io
  my_nml % z_tdt_io = z_tdt_io
  my_nml % tcrit_heat_io = tcrit_heat_io
  my_nml % krep_ref_io = krep_ref_io
  my_nml % krep_dec_io = krep_dec_io
  my_nml % krep_t_hi_io = krep_t_hi_io
  my_nml % shed_heat_sens_io = shed_heat_sens_io
  my_nml % heat_loss_slope_io = heat_loss_slope_io
  my_nml % heat_acclim_slope_io = heat_acclim_slope_io
  my_nml % heat_acclim_tref_io = heat_acclim_tref_io
  my_nml % phen_bb_doy_io = phen_bb_doy_io
  my_nml % phen_bb_gdd_io = phen_bb_gdd_io
  my_nml % phen_bb_tbase_io = phen_bb_tbase_io
  my_nml % phen_bb_min_days_io = phen_bb_min_days_io
  my_nml % phen_sen_pstart_io = phen_sen_pstart_io
  my_nml % phen_sen_tb_io = phen_sen_tb_io
  my_nml % phen_sen_x_io = phen_sen_x_io
  my_nml % phen_sen_y_io = phen_sen_y_io
  my_nml % phen_sen_fp_io = phen_sen_fp_io
  my_nml % phen_sen_ycrit_io = phen_sen_ycrit_io
  my_nml % phen_sen_fall_days_io = phen_sen_fall_days_io
END IF

CALL mpl_bcast(my_nml,1,mpl_nml_type,0,my_comm,icode)

IF (mype /= 0) THEN

  a_wl_io         = my_nml % a_wl_io
  a_ws_io         = my_nml % a_ws_io
  act_jmax_io     = my_nml % act_jmax_io
  act_vcmax_io    = my_nml % act_vcmax_io
  aef_io          = my_nml % aef_io
  albsnc_max_io   = my_nml % albsnc_max_io
  albsnc_min_io   = my_nml % albsnc_min_io
  albsnf_max_io   = my_nml % albsnf_max_io
  albsnf_maxl_io  = my_nml % albsnf_maxl_io
  albsnf_maxu_io  = my_nml % albsnf_maxu_io
  alpha_io        = my_nml % alpha_io
  alpha_elec_io   = my_nml % alpha_elec_io
  alnir_io        = my_nml % alnir_io
  alnirl_io       = my_nml % alnirl_io
  alniru_io       = my_nml % alniru_io
  alpar_io        = my_nml % alpar_io
  alparl_io       = my_nml % alparl_io
  alparu_io       = my_nml % alparu_io
  avg_ba_io       = my_nml % avg_ba_io
  b_wl_io         = my_nml % b_wl_io
  c3_io           = my_nml % c3_io
  can_struct_a_io = my_nml % can_struct_a_io
  catch0_io       = my_nml % catch0_io
  ccleaf_min_io   = my_nml % ccleaf_min_io
  ccleaf_max_io   = my_nml % ccleaf_max_io
  ccwood_min_io   = my_nml % ccwood_min_io
  ccwood_max_io   = my_nml % ccwood_max_io
  ci_st_io        = my_nml % ci_st_io
  pft_conductance_model_io = my_nml % pft_conductance_model_io ! JBaguley
  pft_xylem_impairment_model_io = my_nml % pft_xylem_impairment_model_io ! JBaguley
  ximpair_psi_driver_io = my_nml % ximpair_psi_driver_io
  ximpair_reset_mmdd_io = my_nml % ximpair_reset_mmdd_io
  seg_root_vc_io = my_nml % seg_root_vc_io
  vcmax_ont_pft_io = my_nml % vcmax_ont_pft_io
  dcatch_dlai_io  = my_nml % dcatch_dlai_io
  deact_jmax_io   = my_nml % deact_jmax_io
  deact_vcmax_io  = my_nml % deact_vcmax_io
  dfp_dcuo_io     = my_nml % dfp_dcuo_io
  dgl_dm_io       = my_nml % dgl_dm_io
  dgl_dt_io       = my_nml % dgl_dt_io
  dqcrit_io       = my_nml % dqcrit_io
  ds_jmax_io      = my_nml % ds_jmax_io
  ds_vcmax_io     = my_nml % ds_vcmax_io
  dust_veg_scj_io = my_nml % dust_veg_scj_io
  dz0v_dh_io      = my_nml % dz0v_dh_io
  emis_pft_io     = my_nml % emis_pft_io
  eta_sl_io       = my_nml % eta_sl_io
  f0_io           = my_nml % f0_io
  fd_io           = my_nml % fd_io
  fef_bc_io       = my_nml % fef_bc_io
  fef_ch4_io      = my_nml % fef_ch4_io
  fef_co_io       = my_nml % fef_co_io
  fef_co2_io      = my_nml % fef_co2_io
  fef_nox_io      = my_nml % fef_nox_io
  fef_oc_io       = my_nml % fef_oc_io
  fef_so2_io      = my_nml % fef_so2_io
  fef_c2h4_io     = my_nml % fef_c2h4_io
  fef_c2h6_io     = my_nml % fef_c2h6_io
  fef_c3h8_io     = my_nml % fef_c3h8_io
  fef_hcho_io     = my_nml % fef_hcho_io
  fef_mecho_io    = my_nml % fef_mecho_io
  fef_nh3_io      = my_nml % fef_nh3_io
  fef_dms_io      = my_nml % fef_dms_io
  fire_mort_io    = my_nml % fire_mort_io
  fl_o3_ct_io     = my_nml % fl_o3_ct_io
  fsmc_of_io      = my_nml % fsmc_of_io
  fsmc_p0_io      = my_nml % fsmc_p0_io
  g1_stomata_io   = my_nml % g1_stomata_io
  sug_g0_io       = my_nml % sug_g0_io
  g_leaf_0_io     = my_nml % g_leaf_0_io
  glmin_io        = my_nml % glmin_io
  gpp_st_io       = my_nml % gpp_st_io
  sug_grec_io     = my_nml % sug_grec_io
  gsoil_f_io      = my_nml % gsoil_f_io
  hw_sw_io        = my_nml % hw_sw_io
  ief_io          = my_nml % ief_io
  infil_f_io      = my_nml % infil_f_io
  irrig_pft_io    = my_nml % irrig_pft_io
  jv25_ratio_io   = my_nml % jv25_ratio_io
  kcrit_fractional_loss_io = my_nml % kcrit_fractional_loss_io ! JBaguley
  kext_io         = my_nml % kext_io
  kmax_pft_io     = my_nml % kmax_pft_io ! JBaguley
  kn_io           = my_nml % kn_io
  knl_io          = my_nml % knl_io
  kpar_io         = my_nml % kpar_io
  lai_alb_lim_io  = my_nml % lai_alb_lim_io
  lma_io          = my_nml % lma_io
  mef_io          = my_nml % mef_io
  neff_io         = my_nml % neff_io
  nl0_io          = my_nml % nl0_io
  nmass_io        = my_nml % nmass_io
  nr_io           = my_nml % nr_io
  nr_nl_io        = my_nml % nr_nl_io
  ns_nl_io        = my_nml % ns_nl_io
  nsw_io          = my_nml % nsw_io
  omega_io        = my_nml % omega_io
  omegal_io       = my_nml % omegal_io
  omegau_io       = my_nml % omegau_io
  omnir_io        = my_nml % omnir_io
  omnirl_io       = my_nml % omnirl_io
  omniru_io       = my_nml % omniru_io
  orient_io       = my_nml % orient_io
  p50_io          = my_nml % p50_io ! JBaguley
  p88_io          = my_nml % p88_io ! JBaguley
  seg_frac_root_io = my_nml % seg_frac_root_io
  lai_ref_k_io    = my_nml % lai_ref_k_io
  gcuticular_io         = my_nml % gcuticular_io
  psi_nsl_onset_io = my_nml % psi_nsl_onset_io
  psi_nsl0_io     = my_nml % psi_nsl0_io
  cmax_a_io       = my_nml % cmax_a_io
  cmax_b_io       = my_nml % cmax_b_io
  cgain_varpi_io  = my_nml % cgain_varpi_io
  sl_cica_well_watered_io = my_nml % sl_cica_well_watered_io
  fsmc_q_io       = my_nml % fsmc_q_io
  psi_vcmax_f_io  = my_nml % psi_vcmax_f_io
  sf_vcmax_io     = my_nml % sf_vcmax_io
  psi_vcmax_fmin_io = my_nml % psi_vcmax_fmin_io
  psi_vcmax_tlp_io = my_nml % psi_vcmax_tlp_io
  soil_litter_depth_io = my_nml % soil_litter_depth_io
  or_z0soil_fac_io = my_nml % or_z0soil_fac_io
  cap_stem_io     = my_nml % cap_stem_io
  seg_frac_stem_io = my_nml % seg_frac_stem_io
  seg_frac_leaf_io = my_nml % seg_frac_leaf_io
  p50_root_io     = my_nml % p50_root_io
  p50_stem_io     = my_nml % p50_stem_io
  p50_leaf_io     = my_nml % p50_leaf_io
  p88_root_io     = my_nml % p88_root_io
  p88_stem_io     = my_nml % p88_stem_io
  p88_leaf_io     = my_nml % p88_leaf_io
  q10_leaf_io     = my_nml % q10_leaf_io
  r_grow_io       = my_nml % r_grow_io
  rmass_io        = my_nml % rmass_io ! JBaguley
  rootd_ft_io     = my_nml % rootd_ft_io
  sigl_io         = my_nml % sigl_io
  tef_io          = my_nml % tef_io
  tleaf_of_io     = my_nml % tleaf_of_io
  tlow_io         = my_nml % tlow_io
  tupp_io         = my_nml % tupp_io
  vint_io         = my_nml % vint_io
  vsl_io          = my_nml % vsl_io
  sug_yg_io       = my_nml % sug_yg_io
  leaf_crit_io    = my_nml % leaf_crit_io
  z0hm_pft_io     = my_nml % z0hm_pft_io
  z0hm_classic_pft_io = my_nml % z0hm_classic_pft_io
  z0v_io          = my_nml % z0v_io
  sox_a_io        = my_nml % sox_a_io
  sox_p50_io      = my_nml % sox_p50_io
  sox_rp_min_io   = my_nml % sox_rp_min_io
  ximpair_leaf_weight_io = my_nml % ximpair_leaf_weight_io
  ximpair_new_kmax_weight_io = my_nml % ximpair_new_kmax_weight_io
  ximpair_threshold_fraction_io = my_nml % ximpair_threshold_fraction_io
  ximpair_tau_leaf_io = my_nml % ximpair_tau_leaf_io
  ximpair_lai_min_io = my_nml % ximpair_lai_min_io
  nsc_flush_io = my_nml % nsc_flush_io
  nsc_kc_io = my_nml % nsc_kc_io
  nsc_reserve_frac_io = my_nml % nsc_reserve_frac_io
  nsc_tau_load_io = my_nml % nsc_tau_load_io
  nsc_wmax_fac_io = my_nml % nsc_wmax_fac_io
  nsc_g_starv_io = my_nml % nsc_g_starv_io
  hydmort_mu_io = my_nml % hydmort_mu_io
  hydmort_width_io = my_nml % hydmort_width_io
  hydmort_plc_bg_io = my_nml % hydmort_plc_bg_io
  nsc_psi_turg_full_io = my_nml % nsc_psi_turg_full_io
  nsc_psi_turg_zero_io = my_nml % nsc_psi_turg_zero_io
  wood_density_io = my_nml % wood_density_io
  xyl_lumen_frac_io = my_nml % xyl_lumen_frac_io
  leaf_width_io = my_nml % leaf_width_io
  vcmax_ont_kd_io = my_nml % vcmax_ont_kd_io
  vcmax_ont_t90_io = my_nml % vcmax_ont_t90_io
  vcmax_ont_phi0_io = my_nml % vcmax_ont_phi0_io
  vcmax_ont_chl_io = my_nml % vcmax_ont_chl_io
  rd_r0_io = my_nml % rd_r0_io
  nsc_t_grow_zero_io = my_nml % nsc_t_grow_zero_io
  nsc_t_grow_full_io = my_nml % nsc_t_grow_full_io
  nsc_grow_start_doy_io = my_nml % nsc_grow_start_doy_io
  nsc_grow_end_doy_io = my_nml % nsc_grow_end_doy_io
  nsc_flush_start_doy_io = my_nml % nsc_flush_start_doy_io
  nsc_flush_days_io = my_nml % nsc_flush_days_io
  nsc_overflow_resp_io = my_nml % nsc_overflow_resp_io
  nsc_cmax_io = my_nml % nsc_cmax_io
  nsc_xylem_cond_ratio_io = my_nml % nsc_xylem_cond_ratio_io
  nsc_heartwood_rate_io = my_nml % nsc_heartwood_rate_io   ! MDK, 29/10/26
  nsc_grow_thresh_io = my_nml % nsc_grow_thresh_io   ! MDK, 29/10/26
  nsc_sink_days_io = my_nml % nsc_sink_days_io   ! MDK, 31/10/26
  nsc_sink_beta_min_io = my_nml % nsc_sink_beta_min_io   ! MDK, 31/10/26
  nsc_ring_cond_efold_io = my_nml % nsc_ring_cond_efold_io   ! MDK, 30/10/26
  nsc_ring_func_doy_io = my_nml % nsc_ring_func_doy_io   ! MDK, 31/10/26
  nsc_earlywood_carbon_frac_io = my_nml % nsc_earlywood_carbon_frac_io   ! MDK, 17/11/26
  nsc_earlywood_cond_frac_io = my_nml % nsc_earlywood_cond_frac_io   ! MDK, 17/11/26
  nsc_earlywood_winter_frac_io = my_nml % nsc_earlywood_winter_frac_io   ! MDK, 17/11/26
  nsc_earlywood_mature_days_io = my_nml % nsc_earlywood_mature_days_io   ! MDK, 17/11/26
  rootd_max_ft_io = my_nml % rootd_max_ft_io   ! MDK, 16/11/26
  phen_psi_tlp_io = my_nml % phen_psi_tlp_io
  phen_dfbleaf_io = my_nml % phen_dfbleaf_io
  phen_ndays_io = my_nml % phen_ndays_io
  shed_la50_io = my_nml % shed_la50_io
  shed_la_width_io = my_nml % shed_la_width_io
  shed_fmin_io = my_nml % shed_fmin_io
  ctmax_1h_io = my_nml % ctmax_1h_io
  z_tdt_io = my_nml % z_tdt_io
  tcrit_heat_io = my_nml % tcrit_heat_io
  krep_ref_io = my_nml % krep_ref_io
  krep_dec_io = my_nml % krep_dec_io
  krep_t_hi_io = my_nml % krep_t_hi_io
  shed_heat_sens_io = my_nml % shed_heat_sens_io
  heat_loss_slope_io = my_nml % heat_loss_slope_io
  heat_acclim_slope_io = my_nml % heat_acclim_slope_io
  heat_acclim_tref_io = my_nml % heat_acclim_tref_io
  phen_bb_doy_io = my_nml % phen_bb_doy_io
  phen_bb_gdd_io = my_nml % phen_bb_gdd_io
  phen_bb_tbase_io = my_nml % phen_bb_tbase_io
  phen_bb_min_days_io = my_nml % phen_bb_min_days_io
  phen_sen_pstart_io = my_nml % phen_sen_pstart_io
  phen_sen_tb_io = my_nml % phen_sen_tb_io
  phen_sen_x_io = my_nml % phen_sen_x_io
  phen_sen_y_io = my_nml % phen_sen_y_io
  phen_sen_fp_io = my_nml % phen_sen_fp_io
  phen_sen_ycrit_io = my_nml % phen_sen_ycrit_io
  phen_sen_fall_days_io = my_nml % phen_sen_fall_days_io
END IF

CALL mpl_type_free(mpl_nml_type,icode)

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
RETURN
END SUBROUTINE read_nml_jules_pftparm
#endif


SUBROUTINE init_pftparm_allocated()

!No USE statements other than Dr Hook
USE ereport_mod, ONLY: ereport
USE pftparm, ONLY: is_set   ! MDK, 24/10/26
USE parkind1,    ONLY: jprb, jpim
USE yomhook,     ONLY: lhook, dr_hook

USE pftparm, ONLY:                                                             &
! namelist variables:
#if !defined(UM_JULES)
  calc_rz_psi,     fsmc_mod,         psi_close,                                & ! JBaguley
  psi_open,        min_rootc_pft,    root_psi_crit,                            & ! JBaguley
  root_radi_pft,   rootc_density_pft, min_gl_pft,                              & ! JBaguley
  gcuticular,            psi_nsl_onset,    psi_nsl0,         fsmc_q,           &
  lai_ref_k,                                                                   &
  cmax_a,          cmax_b,           cgain_varpi,                              &
  psi_vcmax_f,     sf_vcmax,         psi_vcmax_fmin,   soil_litter_depth,      &
  psi_vcmax_tlp,                                                               &
  or_z0soil_fac,                                                               &
  sl_cica_well_watered,                                                        &
  cap_stem,                                                                    &
#endif
  a_wl,            a_ws,             aef,                                      &
  act_jmax,        act_vcmax,        albsnc_max,                               &
  albsnc_min,      albsnf_max,       albsnf_maxl,                              &
  albsnf_maxu,     alpha,            alpha_elec,                               &
  alnir,           alnirl,           alniru,                                   &
  alpar,           alparl,           alparu,                                   &
  avg_ba,          b_wl,             c3,                                       &
  can_struct_a,    catch0,           ccleaf_max,                               &
  ccleaf_min,      ccwood_max,       ccwood_min,                               &
  ci_st,           pft_conductance_model,                                      & ! JBaguley
  pft_xylem_impairment_model,                                                  & ! JBaguley
  conductance_b_pft,   conductance_c_pft,                                      & ! JBaguley
  seg_kfac,        conductance_b_seg, conductance_c_seg,                       &
  dcatch_dlai,                                                                 &
  deact_jmax,      deact_vcmax,      dfp_dcuo,                                 &
  dgl_dm,          dgl_dt,           dqcrit,                                   &
  ds_jmax,         ds_vcmax,         dust_veg_scj,                             &
  dz0v_dh,         emis_pft,         eta_sl,                                   &
  f0,              fd,               fef_bc,                                   &
  fef_ch4,         fef_co,           fef_co2,                                  &
  fef_nox,         fef_oc,           fef_so2,                                  &
  fef_c2h4,        fef_c2h6,         fef_c3h8,                                 &
  fef_hcho,        fef_mecho,        fef_nh3,                                  &
  fef_dms,                                                                     &
  fire_mort,       fl_o3_ct,         fsmc_of,                                  &
  fsmc_p0,         sug_g0,           g1_stomata,                               &
  g_leaf_0,        glmin,            gpp_st,                                   &
  sug_grec,        gsoil_f,          hw_sw,                                    &
  ief,             infil_f,          jv25_ratio,                               &
  kcrit_fractional_loss,             kcrit,                                    & ! JBaguley
  psi_crit,        kext,            kmax_pft,                                  & ! JBaguley
  kn,              knl,                                                        &
  kpar,            lai_alb_lim,      lma,                                      &
  mef,             neff,             nl0,                                      &
  nmass,           nr,               nr_nl,                                    &
  ns_nl,           nsw,              omega,                                    &
  omegal,          omegau,           omnir,                                    &
  omnirl,          omniru,           orient,                                   &
  P50,             P88,                                                        & ! JBaguley
  q10_leaf,        r_grow,           rmass,                                    &
  rootd_ft,        sigl,             tef,                                      & !JBaguley
  tleaf_of,        tlow,             tupp,                                     &
  vint,            vsl,              sug_yg,                                   &
  leaf_crit,       z0v,                                                        & !JBaguley
  sox_a,           sox_p50,          sox_rp_min,                               &
  ximpair_leaf_weight,               ximpair_new_kmax_weight,                  &
  ximpair_threshold,                                                           &
  ximpair_psi_driver,                                                          &
  ximpair_tau_leaf,                                                            &
  ximpair_lai_min,                                                             &
  nsc_flush,       nsc_kc,           nsc_reserve_frac,                         &
  nsc_tau_load,    nsc_wmax_fac,                                              &
  nsc_g_starv,                                                                 &
  hydmort_mu,      hydmort_width,    hydmort_plc_bg,                         &
  nsc_psi_turg_full, nsc_psi_turg_zero, nsc_t_grow_zero, nsc_t_grow_full,      &
  wood_density, xyl_lumen_frac, rd_r0, leaf_width,                             &
  vcmax_ont_kd, vcmax_ont_t90, vcmax_ont_phi0, vcmax_ont_chl, vcmax_ont_pft,   &
  nsc_overflow_resp,                                                           &
  nsc_grow_start_doy, nsc_grow_end_doy, nsc_flush_start_doy, nsc_flush_days,  &
  nsc_cmax, phen_psi_tlp, phen_dfbleaf, phen_ndays,                           &
  shed_la50, shed_la_width, shed_fmin,                                         &
  ctmax_1h, z_tdt, tcrit_heat, krep_ref, krep_dec, krep_t_hi,                  &
  shed_heat_sens, heat_loss_slope,                                           &
  heat_acclim_slope, heat_acclim_tref,                                         &
  nsc_xylem_cond_ratio,                                                       &
  nsc_heartwood_rate, nsc_grow_thresh, nsc_ring_cond_efold,                   &
  nsc_sink_days, nsc_sink_beta_min,                                            &
  nsc_ring_func_doy, rootd_max_ft,                                             &
  nsc_earlywood_carbon_frac, nsc_earlywood_cond_frac,                          &
  nsc_earlywood_winter_frac, nsc_earlywood_mature_days,                        &
  phen_bb_doy, phen_bb_gdd, phen_bb_tbase, phen_bb_min_days,                  &
  phen_sen_pstart, phen_sen_tb, phen_sen_x, phen_sen_y, phen_sen_fp,          &
  phen_sen_ycrit, phen_sen_fall_days



USE c_irrigation_mod, ONLY: irrig_tile
USE c_z0h_z0m,    ONLY: z0h_z0m,  z0h_z0m_classic

USE jules_surface_types_mod, ONLY: npft
USE jules_surface_types_mod, ONLY: nnpft   ! MDK, 26/10/26

USE jules_vegetation_mod, ONLY: l_som_plant_segments, l_som_nsl,              &
                                l_som_seg_whole,                               &
                                l_som_vcmax_psi, vcmax_psi_model,              &
                                vcmax_psi_linear, stomata_model, stomata_cmax, &
                                stomata_cgain, stomata_supply_loss,            &
                                stomata_profit_max, stomata_cap,               &
                                stomata_sox_opt, stomata_pm2,                  &
                                som_ci_search, som_ci_bounded,                 &
                                xylem_impairment_kmax,                         &
                                xylem_impairment_memory,                       &
                                ximpair_driver_stem, l_triffid_nsc,            &
                                l_ximpair_rec_nsc, l_veg_compete,              &
                                l_ximpair_seg_memory, l_triffid,               &
                                l_trif_hydmort, l_som_capacitance_on,          &
                                leaf_flux_mod, leaf_flux_stom_opt, l_trif_eq
USE jules_vegetation_mod, ONLY: l_nsc_sapwood_pool   ! MDK, 29/10/26
USE jules_vegetation_mod, ONLY: l_nsc_sink_feedback   ! MDK, 31/10/26
USE jules_vegetation_mod, ONLY: l_nsc_ring_earlywood   ! MDK, 17/11/26
USE jules_vegetation_mod, ONLY: SOX_conductance, som_psi_solver,              &
                                psi_solver_lut   ! MDK, 11/12/26
USE jules_soil_mod, ONLY: l_tile_soil   ! MDK, 11/12/26
USE jules_vegetation_mod, ONLY: l_nsc_sapwood_rings, nsc_n_ring
                                ! MDK, 31/10/26
USE jules_vegetation_mod, ONLY: l_nsc_pipe_target   ! MDK, 04/11/26
! MDK, 07/12/26
USE jules_vegetation_mod, ONLY: vcmax_ontogeny, vcmax_ontogeny_on, l_phenol
USE jules_vegetation_mod, ONLY: l_ximpair_cav_water   ! MDK, 12/11/26
USE jules_vegetation_mod, ONLY: leaf_resp_model, leaf_resp_globresp
USE jules_soil_mod, ONLY: l_bound_soil_wp
USE jules_soil_mod, ONLY: dzsoil   ! MDK, 03/11/26

IMPLICIT NONE

INTEGER(KIND=jpim) :: i = 0
INTEGER :: errcode
INTEGER :: iseg
REAL(KIND=real_jlslsm) :: seg_frac(3), p50_seg(3), p88_seg(3)
REAL(KIND=real_jlslsm) :: a_root   ! Christoffersen root curve shape (seg_root_vc_io = 1)

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='INIT_PFTPARM_ALLOCATED'

!End of header

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Radiation and albedo parameters.
albsnc_max(:)   = albsnc_max_io(1:npft)
albsnc_min(:)   = albsnc_min_io(1:npft)
albsnf_max(:)   = albsnf_max_io(1:npft)
albsnf_maxl(:)  = albsnf_maxl_io(1:npft)
albsnf_maxu(:)  = albsnf_maxu_io(1:npft)
alnir(:)        = alnir_io(1:npft)
alnirl(:)       = alnirl_io(1:npft)
alniru(:)       = alniru_io(1:npft)
alpar(:)        = alpar_io(1:npft)
alparl(:)       = alparl_io(1:npft)
alparu(:)       = alparu_io(1:npft)
kext(:)         = kext_io(1:npft)
kpar(:)         = kpar_io(1:npft)
lai_alb_lim(:)  = lai_alb_lim_io(1:npft)
omega(:)        = omega_io(1:npft)
omegal(:)       = omegal_io(1:npft)
omegau(:)       = omegau_io(1:npft)
omnir(:)        = omnir_io(1:npft)
omnirl(:)       = omnirl_io(1:npft)
omniru(:)       = omniru_io(1:npft)
orient(:)       = orient_io(1:npft)

! Photosynthesis and respiration parameters.
act_jmax(:)   = act_jmax_io(1:npft)
act_vcmax(:)  = act_vcmax_io(1:npft)
alpha(:)        = alpha_io(1:npft)
alpha_elec(:) = alpha_elec_io(1:npft)
c3(:)           = c3_io(1:npft)
can_struct_a(:) = can_struct_a_io(1:npft)
deact_jmax(:) = deact_jmax_io(1:npft)
deact_vcmax(:)= deact_vcmax_io(1:npft)
dqcrit(:)       = dqcrit_io(1:npft)
ds_jmax(:)    = ds_jmax_io(1:npft)
ds_vcmax(:)   = ds_vcmax_io(1:npft)
f0(:)           = f0_io(1:npft)
fd(:)           = fd_io(1:npft)
g1_stomata(:) = g1_stomata_io(1:npft)
jv25_ratio(:) = jv25_ratio_io(1:npft)
kn(:)           = kn_io(1:npft)
knl(:)          = knl_io(1:npft)
neff(:)         = neff_io(1:npft)
nl0(:)          = nl0_io(1:npft)
nr_nl(:)        = nr_nl_io(1:npft)
ns_nl(:)        = ns_nl_io(1:npft)
r_grow(:)       = r_grow_io(1:npft)
tlow(:)         = tlow_io(1:npft)
tupp(:)         = tupp_io(1:npft)

! Trait physiology parameters
hw_sw(:)        = hw_sw_io(1:npft)
lma(:)          = lma_io(1:npft)
nmass(:)        = nmass_io(1:npft)
nr(:)           = nr_io(1:npft)
nsw(:)          = nsw_io(1:npft)
q10_leaf(:)     = q10_leaf_io(1:npft)
rmass(:)        = rmass_io(1:npft) ! JBaguley
vint(:)         = vint_io(1:npft)
vsl(:)          = vsl_io(1:npft)

! Allometric and other parameters.
a_wl(:)         = a_wl_io(1:npft)
a_ws(:)         = a_ws_io(1:npft)
b_wl(:)         = b_wl_io(1:npft)
eta_sl(:)       = eta_sl_io(1:npft)
sigl(:)         = sigl_io(1:npft)

! Phenology parameters.
dgl_dm(:)       = dgl_dm_io(1:npft)
dgl_dt(:)       = dgl_dt_io(1:npft)
fsmc_of(:)      = fsmc_of_io(1:npft)
g_leaf_0(:)     = g_leaf_0_io(1:npft)
tleaf_of(:)     = tleaf_of_io(1:npft)

! Hydrological, thermal and other "physical" characteristics.
#if !defined(UM_JULES)
! Water potentials are read in MPa, as kmax_pft_io is per MPa, and held in
! Pa in the model (mpa_to_pa). A value of 1000 or more in size is in Pa
! and stops the run (check_mpa).
!
! MDK, 25/10/26
CALL check_mpa('psi_close_io',       psi_close_io(1:npft))
CALL check_mpa('psi_open_io',        psi_open_io(1:npft))
CALL check_mpa('root_psi_crit_io',   root_psi_crit_io(1:npft))
#endif
CALL check_mpa('p50_io',             p50_io(1:npft))
CALL check_mpa('p88_io',             p88_io(1:npft))
CALL check_mpa('p50_root_io',        p50_root_io(1:npft))
CALL check_mpa('p50_stem_io',        p50_stem_io(1:npft))
CALL check_mpa('p50_leaf_io',        p50_leaf_io(1:npft))
CALL check_mpa('p88_root_io',        p88_root_io(1:npft))
CALL check_mpa('p88_stem_io',        p88_stem_io(1:npft))
CALL check_mpa('p88_leaf_io',        p88_leaf_io(1:npft))
CALL check_mpa('psi_nsl_onset_io',   psi_nsl_onset_io(1:npft))
CALL check_mpa('psi_nsl0_io',        psi_nsl0_io(1:npft))
CALL check_mpa('psi_vcmax_f_io',     psi_vcmax_f_io(1:npft))
CALL check_mpa('psi_vcmax_tlp_io',   psi_vcmax_tlp_io(1:npft))
! Already read in MPa; checked as the others.
CALL check_mpa('nsc_psi_turg_full_io', nsc_psi_turg_full_io(1:npft))
CALL check_mpa('nsc_psi_turg_zero_io', nsc_psi_turg_zero_io(1:npft))
CALL check_mpa('phen_psi_tlp_io',    phen_psi_tlp_io(1:npft))
CALL check_mpa('sox_p50_io',         sox_p50_io(1:npft))
#if !defined(UM_JULES)
calc_rz_psi(:)      = calc_rz_psi_io(1:npft) ! JBaguley
fsmc_mod(:)         = fsmc_mod_io(1:npft)
! Keep the pftparm_alloc default (1e-9) where unset; copying rmdi would
! give closed leaves a large negative conductance.
WHERE (ABS(min_gl_pft_io(1:npft) - rmdi) > EPSILON(1.0))                     &
  min_gl_pft(:) = min_gl_pft_io(1:npft) ! JBaguley
gcuticular(:)      = gcuticular_io(1:npft)
lai_ref_k(:)       = lai_ref_k_io(1:npft)   ! MDK, 21/10/26
! Nonstomatal limitation ramp: keep the pftparm_alloc defaults where unset.
WHERE (ABS(psi_nsl_onset_io(1:npft) - rmdi) > EPSILON(1.0))                  &
  psi_nsl_onset(:) = mpa_to_pa(psi_nsl_onset_io(1:npft))
WHERE (ABS(psi_nsl0_io(1:npft) - rmdi) > EPSILON(1.0))                       &
  psi_nsl0(:) = mpa_to_pa(psi_nsl0_io(1:npft))
WHERE (ABS(fsmc_q_io(1:npft) - rmdi) > EPSILON(1.0)) fsmc_q(:) = fsmc_q_io(1:npft)
IF ( ANY(fsmc_q(:) <= 0.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode, 'fsmc_q_io must be > 0.')
END IF
IF ( l_som_nsl .AND. ( ANY(psi_nsl_onset(:) > 0.0) .OR.                       &
                       ANY(psi_nsl0(:) >= psi_nsl_onset(:)) ) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                         &
               'l_som_nsl needs psi_nsl0_io < psi_nsl_onset_io <= 0.')
END IF
! CMax carbon cost of low leaf water potential: keep the pftparm_alloc
! defaults (0) where unset; a is required for stomata_model = 6.
WHERE (ABS(cmax_a_io(1:npft) - rmdi) > EPSILON(1.0)) cmax_a(:) = cmax_a_io(1:npft)
WHERE (ABS(cmax_b_io(1:npft) - rmdi) > EPSILON(1.0)) cmax_b(:) = cmax_b_io(1:npft)
IF ( stomata_model == stomata_cmax .AND.                                       &
     ( ANY(cmax_a(:) <= 0.0) .OR. ANY(cmax_b(:) < 0.0) ) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                         &
               'stomata_model = 6 (CMax) needs cmax_a_io > 0 and cmax_b_io >= 0.')
END IF
WHERE (ABS(cgain_varpi_io(1:npft) - rmdi) > EPSILON(1.0))                      &
  cgain_varpi(:) = cgain_varpi_io(1:npft)
IF ( stomata_model == stomata_cgain .AND. ANY(cgain_varpi(:) <= 0.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                         &
               'stomata_model = 7 (CGain) needs cgain_varpi_io > 0.')
END IF
! Supply-loss demand ci/ca: keep the pftparm_alloc default where unset.
WHERE (ABS(sl_cica_well_watered_io(1:npft) - rmdi) > EPSILON(1.0))            &
  sl_cica_well_watered(:) = sl_cica_well_watered_io(1:npft)
IF ( stomata_model == stomata_supply_loss .AND.                                &
     ( ANY(sl_cica_well_watered(:) <= 0.0) .OR.                                &
       ANY(sl_cica_well_watered(:) >= 1.0) ) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                         &
               'sl_cica_well_watered_io must be in (0, 1).')
END IF
! Soil-water down-regulation of capacity: keep the defaults where unset.
WHERE (ABS(psi_vcmax_f_io(1:npft) - rmdi) > EPSILON(1.0))                    &
  psi_vcmax_f(:) = mpa_to_pa(psi_vcmax_f_io(1:npft))
WHERE (ABS(sf_vcmax_io(1:npft) - rmdi) > EPSILON(1.0))                       &
  sf_vcmax(:) = sf_vcmax_io(1:npft)
IF ( l_som_vcmax_psi .AND. vcmax_psi_model /= vcmax_psi_linear .AND.         &
     ( ANY(psi_vcmax_f(:) >= 0.0) .OR. ANY(sf_vcmax(:) <= 0.0) ) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                         &
               'l_som_vcmax_psi needs psi_vcmax_f_io < 0 and sf_vcmax_io > 0.')
END IF
WHERE (ABS(psi_vcmax_fmin_io(1:npft) - rmdi) > EPSILON(1.0))                 &
  psi_vcmax_fmin(:) = psi_vcmax_fmin_io(1:npft)
WHERE (ABS(soil_litter_depth_io(1:npft) - rmdi) > EPSILON(1.0))              &
  soil_litter_depth(:) = soil_litter_depth_io(1:npft)
IF ( ANY(soil_litter_depth(:) < 0.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode, 'soil_litter_depth_io must be >= 0.')
END IF
WHERE (ABS(or_z0soil_fac_io(1:npft) - rmdi) > EPSILON(1.0))                  &
  or_z0soil_fac(:) = or_z0soil_fac_io(1:npft)
IF ( ANY(or_z0soil_fac(:) <= 0.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode, 'or_z0soil_fac_io must be > 0.')
END IF
IF ( l_som_vcmax_psi .AND. ( ANY(psi_vcmax_fmin(:) < 0.0) .OR.               &
                             ANY(psi_vcmax_fmin(:) >= 1.0) ) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                         &
               'l_som_vcmax_psi needs 0 <= psi_vcmax_fmin_io < 1.')
END IF

! The linear shape (vcmax_psi_model = 2) ends at the leaf turgor loss
! point. Without a floor, capacity is 0 while the root zone is drier.
!
! MDK, 19/12/26
WHERE (ABS(psi_vcmax_tlp_io(1:npft) - rmdi) > EPSILON(1.0))                  &
  psi_vcmax_tlp(:) = mpa_to_pa(psi_vcmax_tlp_io(1:npft))

IF ( l_som_vcmax_psi .AND. vcmax_psi_model == vcmax_psi_linear ) THEN
  IF ( ANY(psi_vcmax_tlp(:) >= 0.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                       &
                 'vcmax_psi_model = 2 needs psi_vcmax_tlp_io < 0 for ' //    &
                 'every PFT.')
  END IF

  IF ( ANY(psi_vcmax_tlp(:) > -0.3e6 .OR. psi_vcmax_tlp(:) < -10.0e6) ) THEN
    errcode = -101 ! warning
    CALL ereport(RoutineName, errcode,                                       &
                 'psi_vcmax_tlp_io is outside -10 to -0.3 MPa.')
  END IF

  IF ( ANY(psi_vcmax_fmin(:) <= 0.0) ) THEN
    errcode = -101 ! warning
    CALL ereport(RoutineName, errcode,                                       &
                 'vcmax_psi_model = 2 with psi_vcmax_fmin_io = 0: ' //       &
                 'Vcmax and Jmax are 0 while the root zone is drier ' //     &
                 'than psi_vcmax_tlp_io.')
  END IF
END IF

! The sink feedback's time and floor (MDK, 31/10/26)
IF ( l_nsc_sink_feedback .AND. ( ANY(nsc_sink_days(:) < 0.0) .OR.              &
                                 ANY(nsc_sink_beta_min(:) < 0.0) .OR.        &
                                 ANY(nsc_sink_beta_min(:) > 1.0) ) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'l_nsc_sink_feedback needs nsc_sink_days_io >= 0 and '  //      &
               '0 <= nsc_sink_beta_min_io <= 1.')
END IF
! mmol m-2 leaf MPa-1 -> mol m-2 leaf Pa-1, as for kmax_pft.
cap_stem(:)         = cap_stem_io(1:npft) * 1.0e-9
! The plant capacitance needs a store: with cap_stem = 0, psi = W / C is
! undefined.
!
! MDK, 23/10/26
IF ( l_som_capacitance_on .AND. ANY(cap_stem_io(1:npft) <= 0.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                         &
               'l_som_capacitance needs cap_stem_io > 0.')
END IF
min_rootc_pft(:)    = min_rootc_pft_io(1:npft) ! JBaguley
psi_close(:)        = mpa_to_pa(psi_close_io(1:npft))
psi_open(:)         = mpa_to_pa(psi_open_io(1:npft))
root_psi_crit(:)    = mpa_to_pa(root_psi_crit_io(1:npft)) ! JBaguley
root_radi_pft(:)    = root_radi_pft_io(1:npft) ! JBaguley
rootc_density_pft(:)= rootc_density_pft_io(1:npft) ! JBaguley
#endif
catch0(:)       = catch0_io(1:npft)
dcatch_dlai(:)  = dcatch_dlai_io(1:npft)
dust_veg_scj(:) = dust_veg_scj_io(1:npft)
dz0v_dh(:)      = dz0v_dh_io(1:npft)
emis_pft(:)     = emis_pft_io(1:npft)
fsmc_p0(:)      = fsmc_p0_io(1:npft)
glmin(:)        = glmin_io(1:npft)
gsoil_f(:)      = gsoil_f_io(1:npft)
infil_f(:)      = infil_f_io(1:npft)
irrig_tile(1:npft)      = irrig_pft_io(1:npft)
rootd_ft(:)     = rootd_ft_io(1:npft)
! Maximum rooting depth: unset (-1e30) unless given.
!
! MDK, 03/11/26
DO i = 1,npft
  IF (ABS(rootd_max_ft_io(i) - rmdi) > EPSILON(1.0))                           &
    rootd_max_ft(i) = rootd_max_ft_io(i)
END DO
z0v(:)          = z0v_io(1:npft)
z0h_z0m(1:npft) = z0hm_pft_io(1:npft)
z0h_z0m_classic(1:npft) = z0hm_classic_pft_io(1:npft)


! Ozone damage parameters.
dfp_dcuo(:)     = dfp_dcuo_io(1:npft)
fl_o3_ct(:)     = fl_o3_ct_io(1:npft)

! BVOC emission parameters.
aef(:)          = aef_io(1:npft)
ci_st(:)        = ci_st_io(1:npft)
gpp_st(:)       = gpp_st_io(1:npft)
ief(:)          = ief_io(1:npft)
mef(:)          = mef_io(1:npft)
tef(:)          = tef_io(1:npft)

! INFERNO combustion parameters
avg_ba(:)       = avg_ba_io(1:npft)
ccleaf_max(:)   = ccleaf_max_io(1:npft)
ccleaf_min(:)   = ccleaf_min_io(1:npft)
ccwood_max(:)   = ccwood_max_io(1:npft)
ccwood_min(:)   = ccwood_min_io(1:npft)
fire_mort(:)  = fire_mort_io(1:npft)

! INFERNO emission parameters
fef_bc(:)       = fef_bc_io(1:npft)
fef_ch4(:)      = fef_ch4_io(1:npft)
fef_co(:)       = fef_co_io(1:npft)
fef_co2(:)      = fef_co2_io(1:npft)
fef_nox(:)      = fef_nox_io(1:npft)
fef_oc(:)       = fef_oc_io(1:npft)
fef_so2(:)      = fef_so2_io(1:npft)
fef_c2h4(:)     = fef_c2h4_io(1:npft)
fef_c2h6(:)     = fef_c2h6_io(1:npft)
fef_c3h8(:)     = fef_c3h8_io(1:npft)
fef_hcho(:)     = fef_hcho_io(1:npft)
fef_mecho(:)    = fef_mecho_io(1:npft)
fef_nh3(:)      = fef_nh3_io(1:npft)
fef_dms(:)      = fef_dms_io(1:npft)

! SUGAR parameters
sug_g0(:)       = sug_g0_io(1:npft)
sug_grec(:)     = sug_grec_io(1:npft)
sug_yg(:)       = sug_yg_io(1:npft)

! stomatal optimisation model JBaguley
leaf_crit(:)    = leaf_crit_io(1:npft)
pft_conductance_model(:) = pft_conductance_model_io(1:npft)
! The SOX curve needs the lookup-table solver: its series for the supply
! function (SOX_2F1_multiple_cf) loses a few per cent of E near kcrit. Points
! whose curve differs from the PFT's still use the series.
! MDK, 11/12/26
IF ( leaf_flux_mod == leaf_flux_stom_opt .AND.                                 &
     ANY(pft_conductance_model(:) == SOX_conductance) .AND.                    &
     som_psi_solver /= psi_solver_lut ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'pft_conductance_model_io = 2 (SOX) needs som_psi_solver = 3.')
END IF
! The store's flow is taken from the soil layers by the root weights only
! without soil tiling (sf_evap).
! MDK, 11/12/26
IF ( l_som_capacitance_on .AND. l_tile_soil ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'Plant capacitance (l_som_capacitance or ' //                   &
               'som_cuticular_leak > 0) does not work with l_tile_soil.')
END IF
! Impairment is off (pftparm_alloc default 0) unless given in the namelist.
WHERE (pft_xylem_impairment_model_io(1:npft) /= imdi)                          &
  pft_xylem_impairment_model(:) = pft_xylem_impairment_model_io(1:npft)
kcrit_fractional_loss(:) = kcrit_fractional_loss_io(1:npft)
! kmax_pft_io is in mmol m-2 s-1 MPa-1; the model works in
! mol m-2 s-1 Pa-1: x 1e-3 (mmol -> mol) x 1e-6 (MPa-1 -> Pa-1)
kmax_pft(:)     = kmax_pft_io(1:npft) * 1.0e-9
P50(:)          = mpa_to_pa(p50_io(1:npft))
P88(:)          = mpa_to_pa(p88_io(1:npft))
! SOX parameters
sox_a(:)        = sox_a_io(1:npft)
sox_p50(:)      = sox_p50_io(1:npft)
sox_rp_min(:)   = sox_rp_min_io(1:npft)
! kmax-impaired model (pft_xylem_impairment_model = 1). The threshold is
! given as a fraction of kmax and kept in model units.
ximpair_leaf_weight(:)     = ximpair_leaf_weight_io(1:npft)
ximpair_new_kmax_weight(:) = ximpair_new_kmax_weight_io(1:npft)
ximpair_threshold(:)       = ximpair_threshold_fraction_io(1:npft)             &
                             * kmax_pft(1:npft)
! Embolism memory impairment model: keep the pftparm_alloc defaults for any
! item not given in the namelist.
DO i = 1, npft
  IF (ximpair_psi_driver_io(i) /= imdi)                                        &
    ximpair_psi_driver(i) = ximpair_psi_driver_io(i)
  IF (ABS(ximpair_tau_leaf_io(i) - rmdi) > EPSILON(1.0))                       &
    ximpair_tau_leaf(i) = ximpair_tau_leaf_io(i)
  IF (ABS(ximpair_lai_min_io(i) - rmdi) > EPSILON(1.0))                        &
    ximpair_lai_min(i) = ximpair_lai_min_io(i)
  ! MDK, 17/10/26
  IF (ABS(nsc_flush_io(i) - rmdi) > EPSILON(1.0))                              &
    nsc_flush(i) = nsc_flush_io(i)
  IF (ABS(nsc_kc_io(i) - rmdi) > EPSILON(1.0))                                 &
    nsc_kc(i) = nsc_kc_io(i)
  IF (ABS(nsc_reserve_frac_io(i) - rmdi) > EPSILON(1.0))                       &
    nsc_reserve_frac(i) = nsc_reserve_frac_io(i)
  IF (ABS(nsc_tau_load_io(i) - rmdi) > EPSILON(1.0))                           &
    nsc_tau_load(i) = nsc_tau_load_io(i)
  IF (ABS(nsc_wmax_fac_io(i) - rmdi) > EPSILON(1.0))                           &
    nsc_wmax_fac(i) = nsc_wmax_fac_io(i)
  IF (ABS(nsc_g_starv_io(i) - rmdi) > EPSILON(1.0))                            &
    nsc_g_starv(i) = nsc_g_starv_io(i)
  IF (ABS(hydmort_mu_io(i) - rmdi) > EPSILON(1.0))                             &
    hydmort_mu(i) = hydmort_mu_io(i)
  IF (ABS(hydmort_width_io(i) - rmdi) > EPSILON(1.0))                          &
    hydmort_width(i) = hydmort_width_io(i)
  IF (ABS(hydmort_plc_bg_io(i) - rmdi) > EPSILON(1.0))                         &
    hydmort_plc_bg(i) = hydmort_plc_bg_io(i)
  IF (ABS(nsc_psi_turg_full_io(i) - rmdi) > EPSILON(1.0))                      &
    nsc_psi_turg_full(i) = nsc_psi_turg_full_io(i)
  IF (ABS(nsc_psi_turg_zero_io(i) - rmdi) > EPSILON(1.0))                      &
    nsc_psi_turg_zero(i) = nsc_psi_turg_zero_io(i)
  IF (ABS(wood_density_io(i) - rmdi) > EPSILON(1.0))                           &
    wood_density(i) = wood_density_io(i)
  IF (ABS(xyl_lumen_frac_io(i) - rmdi) > EPSILON(1.0))                         &
    xyl_lumen_frac(i) = xyl_lumen_frac_io(i)
  IF (ABS(leaf_width_io(i) - rmdi) > EPSILON(1.0))                             &
    leaf_width(i) = leaf_width_io(i)
  IF (ABS(vcmax_ont_kd_io(i) - rmdi) > EPSILON(1.0))                           &
    vcmax_ont_kd(i) = vcmax_ont_kd_io(i)
  IF (ABS(vcmax_ont_t90_io(i) - rmdi) > EPSILON(1.0))                          &
    vcmax_ont_t90(i) = vcmax_ont_t90_io(i)
  IF (ABS(vcmax_ont_phi0_io(i) - rmdi) > EPSILON(1.0))                         &
    vcmax_ont_phi0(i) = vcmax_ont_phi0_io(i)
  IF (ABS(vcmax_ont_chl_io(i) - rmdi) > EPSILON(1.0))                          &
    vcmax_ont_chl(i) = vcmax_ont_chl_io(i)
  IF (vcmax_ont_pft_io(i) /= imdi) vcmax_ont_pft(i) = vcmax_ont_pft_io(i)
  IF (ABS(rd_r0_io(i) - rmdi) > EPSILON(1.0)) rd_r0(i) = rd_r0_io(i)
  IF (ABS(nsc_t_grow_zero_io(i) - rmdi) > EPSILON(1.0))                        &
    nsc_t_grow_zero(i) = nsc_t_grow_zero_io(i)
  IF (ABS(nsc_t_grow_full_io(i) - rmdi) > EPSILON(1.0))                        &
    nsc_t_grow_full(i) = nsc_t_grow_full_io(i)
  IF (ABS(nsc_grow_start_doy_io(i) - rmdi) > EPSILON(1.0))                     &
    nsc_grow_start_doy(i) = nsc_grow_start_doy_io(i)
  IF (ABS(nsc_grow_end_doy_io(i) - rmdi) > EPSILON(1.0))                       &
    nsc_grow_end_doy(i) = nsc_grow_end_doy_io(i)
  IF (ABS(nsc_flush_start_doy_io(i) - rmdi) > EPSILON(1.0))                    &
    nsc_flush_start_doy(i) = nsc_flush_start_doy_io(i)
  IF (ABS(nsc_flush_days_io(i) - rmdi) > EPSILON(1.0))                         &
    nsc_flush_days(i) = nsc_flush_days_io(i)
  IF (ABS(nsc_overflow_resp_io(i) - rmdi) > EPSILON(1.0))                      &
    nsc_overflow_resp(i) = nsc_overflow_resp_io(i)
  IF (ABS(nsc_cmax_io(i) - rmdi) > EPSILON(1.0)) nsc_cmax(i) = nsc_cmax_io(i)
  ! Ring renewal's conductance ratio.
  !
  ! MDK, 25/10/26
  IF (ABS(nsc_xylem_cond_ratio_io(i) - rmdi) > EPSILON(1.0))                   &
    nsc_xylem_cond_ratio(i) = nsc_xylem_cond_ratio_io(i)
  ! Sapwood pool and the store's growth threshold.
  !
  ! MDK, 29/10/26
  IF (ABS(nsc_heartwood_rate_io(i) - rmdi) > EPSILON(1.0))                     &
    nsc_heartwood_rate(i) = nsc_heartwood_rate_io(i)
  IF (ABS(nsc_grow_thresh_io(i) - rmdi) > EPSILON(1.0))                        &
    nsc_grow_thresh(i) = nsc_grow_thresh_io(i)
  IF (ABS(nsc_sink_days_io(i) - rmdi) > EPSILON(1.0))                          &
    nsc_sink_days(i) = nsc_sink_days_io(i)
  IF (ABS(nsc_sink_beta_min_io(i) - rmdi) > EPSILON(1.0))                      &
    nsc_sink_beta_min(i) = nsc_sink_beta_min_io(i)
  IF (ABS(nsc_ring_cond_efold_io(i) - rmdi) > EPSILON(1.0))                    &
    nsc_ring_cond_efold(i) = nsc_ring_cond_efold_io(i)
  IF (ABS(nsc_ring_func_doy_io(i) - rmdi) > EPSILON(1.0))                      &
    nsc_ring_func_doy(i) = nsc_ring_func_doy_io(i)
  ! Earlywood and latewood (l_nsc_ring_earlywood).
  !
  ! MDK, 17/11/26
  IF (ABS(nsc_earlywood_carbon_frac_io(i) - rmdi) > EPSILON(1.0))              &
    nsc_earlywood_carbon_frac(i) = nsc_earlywood_carbon_frac_io(i)
  IF (ABS(nsc_earlywood_cond_frac_io(i) - rmdi) > EPSILON(1.0))                &
    nsc_earlywood_cond_frac(i) = nsc_earlywood_cond_frac_io(i)
  IF (ABS(nsc_earlywood_winter_frac_io(i) - rmdi) > EPSILON(1.0))              &
    nsc_earlywood_winter_frac(i) = nsc_earlywood_winter_frac_io(i)
  IF (ABS(nsc_earlywood_mature_days_io(i) - rmdi) > EPSILON(1.0))              &
    nsc_earlywood_mature_days(i) = nsc_earlywood_mature_days_io(i)
  IF (ABS(phen_psi_tlp_io(i) - rmdi) > EPSILON(1.0))                           &
    phen_psi_tlp(i) = phen_psi_tlp_io(i)
  IF (ABS(phen_dfbleaf_io(i) - rmdi) > EPSILON(1.0))                           &
    phen_dfbleaf(i) = phen_dfbleaf_io(i)
  IF (ABS(phen_ndays_io(i) - rmdi) > EPSILON(1.0)) phen_ndays(i) = phen_ndays_io(i)
  ! MDK, 09/11/26
  IF (ABS(shed_la50_io(i) - rmdi) > EPSILON(1.0)) shed_la50(i) = shed_la50_io(i)
  IF (ABS(shed_la_width_io(i) - rmdi) > EPSILON(1.0))                          &
    shed_la_width(i) = shed_la_width_io(i)
  IF (ABS(shed_fmin_io(i) - rmdi) > EPSILON(1.0)) shed_fmin(i) = shed_fmin_io(i)
  IF (ABS(ctmax_1h_io(i) - rmdi) > EPSILON(1.0)) ctmax_1h(i) = ctmax_1h_io(i)
  IF (ABS(z_tdt_io(i) - rmdi) > EPSILON(1.0)) z_tdt(i) = z_tdt_io(i)
  IF (ABS(tcrit_heat_io(i) - rmdi) > EPSILON(1.0))                             &
    tcrit_heat(i) = tcrit_heat_io(i)
  IF (ABS(krep_ref_io(i) - rmdi) > EPSILON(1.0)) krep_ref(i) = krep_ref_io(i)
  IF (ABS(krep_dec_io(i) - rmdi) > EPSILON(1.0)) krep_dec(i) = krep_dec_io(i)
  IF (ABS(krep_t_hi_io(i) - rmdi) > EPSILON(1.0)) krep_t_hi(i) = krep_t_hi_io(i)
  IF (ABS(shed_heat_sens_io(i) - rmdi) > EPSILON(1.0))                         &
    shed_heat_sens(i) = shed_heat_sens_io(i)
  IF (ABS(heat_loss_slope_io(i) - rmdi) > EPSILON(1.0))                        &
    heat_loss_slope(i) = heat_loss_slope_io(i)
  IF (ABS(heat_acclim_slope_io(i) - rmdi) > EPSILON(1.0))                      &
    heat_acclim_slope(i) = heat_acclim_slope_io(i)
  IF (ABS(heat_acclim_tref_io(i) - rmdi) > EPSILON(1.0))                       &
    heat_acclim_tref(i) = heat_acclim_tref_io(i)
  ! MDK, 20/10/26
  IF (ABS(phen_bb_doy_io(i) - rmdi) > EPSILON(1.0))                            &
    phen_bb_doy(i) = phen_bb_doy_io(i)
  IF (ABS(phen_bb_gdd_io(i) - rmdi) > EPSILON(1.0))                            &
    phen_bb_gdd(i) = phen_bb_gdd_io(i)
  IF (ABS(phen_bb_tbase_io(i) - rmdi) > EPSILON(1.0))                          &
    phen_bb_tbase(i) = phen_bb_tbase_io(i)
  IF (ABS(phen_bb_min_days_io(i) - rmdi) > EPSILON(1.0))                       &
    phen_bb_min_days(i) = phen_bb_min_days_io(i)
  ! MDK, 07/12/26
  IF (ABS(phen_sen_pstart_io(i) - rmdi) > EPSILON(1.0))                       &
    phen_sen_pstart(i) = phen_sen_pstart_io(i)
  IF (ABS(phen_sen_tb_io(i) - rmdi) > EPSILON(1.0))                           &
    phen_sen_tb(i) = phen_sen_tb_io(i)
  IF (ABS(phen_sen_x_io(i) - rmdi) > EPSILON(1.0))                            &
    phen_sen_x(i) = phen_sen_x_io(i)
  IF (ABS(phen_sen_y_io(i) - rmdi) > EPSILON(1.0))                            &
    phen_sen_y(i) = phen_sen_y_io(i)
  IF (ABS(phen_sen_fp_io(i) - rmdi) > EPSILON(1.0))                           &
    phen_sen_fp(i) = phen_sen_fp_io(i)
  IF (ABS(phen_sen_ycrit_io(i) - rmdi) > EPSILON(1.0))                        &
    phen_sen_ycrit(i) = phen_sen_ycrit_io(i)
  IF (ABS(phen_sen_fall_days_io(i) - rmdi) > EPSILON(1.0))                    &
    phen_sen_fall_days(i) = phen_sen_fall_days_io(i)
END DO

! Budburst for deciduous phenology: one of a fixed day or degree-days.
!
! MDK, 20/10/26
IF ( ANY(is_set(phen_bb_doy(:)) .AND. is_set(phen_bb_gdd(:))) .OR.             &
     ANY(is_set(phen_bb_doy(:)) .AND.                                          &
         (phen_bb_doy(:) < 1.0 .OR. phen_bb_doy(:) > 366.0)) .OR.            &
     ANY(is_set(phen_bb_gdd(:)) .AND. phen_bb_gdd(:) <= 0.0) .OR.              &
     ANY(phen_bb_min_days(:) < 0.0) .OR. ANY(phen_bb_min_days(:) > 366.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'Set one of phen_bb_doy_io (a day of the year, 1-366) and ' // &
               'phen_bb_gdd_io (> 0 degC d) per PFT, not both; '        // &
               'phen_bb_min_days_io 0-366.')
END IF

! One-way senescence (vcmax_ontogeny = 1) for PFTs with budburst: it acts
! in phenol, and it needs the Delpierre et al. (2009) parameters and the
! fall duration.
!
! MDK, 08/12/26
IF ( vcmax_ontogeny == vcmax_ontogeny_on ) THEN
  DO i = 1,npft
    IF ( .NOT. (is_set(phen_bb_doy(i)) .OR. is_set(phen_bb_gdd(i))) ) CYCLE
    IF ( .NOT. l_phenol ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'vcmax_ontogeny = 1 with a PFT with budburst needs '     // &
                   'l_phenol = .TRUE.')
    END IF

    IF ( phen_sen_pstart(i) <= 0.0 .OR. phen_sen_pstart(i) >= 24.0 .OR.       &
         phen_sen_ycrit(i) <= 0.0 .OR. phen_sen_x(i) < 0.0 .OR.               &
         phen_sen_y(i) < 0.0 .OR. phen_sen_fall_days(i) < 1.0 .OR.            &
         ( ABS(phen_sen_fp(i) - 1.0) > EPSILON(1.0) .AND.                     &
           ABS(phen_sen_fp(i) - 2.0) > EPSILON(1.0) ) ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'vcmax_ontogeny = 1: set phen_sen_pstart_io (0-24 h), '  // &
                   'phen_sen_ycrit_io (> 0), phen_sen_x_io and '            // &
                   'phen_sen_y_io (>= 0), phen_sen_fp_io (1 or 2) and '     // &
                   'phen_sen_fall_days_io (>= 1) for each PFT with budburst.')
    END IF

  END DO
END IF

! TRIFFID store (l_triffid_nsc): parameter ranges and switch consistency.
!
! MDK, 04/11/26
IF ( l_triffid_nsc ) THEN
  IF ( ANY(nsc_flush(:) <= 0.0) .OR. ANY(nsc_kc(:) <= 0.0) .OR.               &
       ANY(nsc_reserve_frac(:) < 0.0) .OR. ANY(nsc_reserve_frac(:) >= 1.0) .OR. &
       ANY(nsc_tau_load(:) <= 0.0) .OR. ANY(nsc_wmax_fac(:) < 0.0) .OR.       &
       ANY(nsc_g_starv(:) < 0.0) .OR. ANY(nsc_cmax(:) < 0.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_triffid_nsc needs nsc_flush_io, nsc_kc_io, '            // &
                 'nsc_tau_load_io > 0, 0 <= nsc_reserve_frac_io < 1, '      // &
                 'nsc_wmax_fac_io, nsc_g_starv_io and nsc_cmax_io >= 0.')
  END IF
  IF ( ANY(nsc_g_starv(:) > 0.0) .AND. .NOT. l_veg_compete ) THEN
    errcode = -101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_g_starv_io > 0 has no effect without l_veg_compete ' // &
                 '(the PFT fractions are fixed).')
  END IF
  ! MDK, 18/10/26
  IF ( ANY(is_set(nsc_psi_turg_zero(:)) .AND.                                  &
           nsc_psi_turg_full(:) <= nsc_psi_turg_zero(:)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'The turgor-limited sink needs nsc_psi_turg_full_io > '   // &
                 'nsc_psi_turg_zero_io.')
  END IF
  IF ( ANY(is_set(nsc_t_grow_zero(:)) .AND.                                    &
           nsc_t_grow_full(:) <= nsc_t_grow_zero(:)) .OR.                     &
       ANY(nsc_overflow_resp(:) < 0.0) .OR. ANY(nsc_overflow_resp(:) > 1.0) ) &
  THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'The cold limit needs nsc_t_grow_full_io > '              // &
                 'nsc_t_grow_zero_io, and 0 <= nsc_overflow_resp_io <= 1.')
  END IF
  ! Growing season: days of the year, the end after the start.
  !
  ! MDK, 20/10/26
  IF ( ANY(is_set(nsc_grow_start_doy(:)) .AND.                                 &
           (nsc_grow_start_doy(:) < 1.0 .OR. nsc_grow_start_doy(:) > 366.0))  &
       .OR. ANY(is_set(nsc_grow_end_doy(:)) .AND.                              &
           (nsc_grow_end_doy(:) < 1.0 .OR. nsc_grow_end_doy(:) > 366.0))      &
       .OR. ANY(is_set(nsc_grow_start_doy(:)) .AND.                            &
           is_set(nsc_grow_end_doy(:)) .AND.                                   &
           nsc_grow_end_doy(:) <= nsc_grow_start_doy(:)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_grow_start_doy_io and nsc_grow_end_doy_io must be '  // &
                 'days of the year (1-366), with the end after the start.')
  END IF
  ! Leaf flush: a day of the year and a positive duration.
  !
  ! MDK, 20/10/26
  IF ( ANY(is_set(nsc_flush_start_doy(:)) .AND.                                &
           (nsc_flush_start_doy(:) < 1.0 .OR. nsc_flush_start_doy(:) > 366.0  &
            .OR. nsc_flush_days(:) < 1.0 .OR. nsc_flush_days(:) > 366.0)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_flush_start_doy_io must be a day of the year (1-366) '// &
                 'and nsc_flush_days_io 1-366 days.')
  END IF
  ! Ring renewal: the new ring's conductance ratio is >= 0.
  !
  ! MDK, 26/10/26
  IF ( ANY(nsc_xylem_cond_ratio(:) < 0.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_xylem_cond_ratio_io must be >= 0.')
  END IF
  ! Leaf flush: a whole number of days.
  IF ( ANY(is_set(nsc_flush_start_doy(:)) .AND.                                &
           ABS(nsc_flush_days(:) - ANINT(nsc_flush_days(:))) > 1.0e-6) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_flush_days_io must be a whole number of days.')
  END IF
  ! Growth threshold: a fraction of C_max, above the reserve to act.
  !
  ! MDK, 29/10/26
  IF ( ANY(is_set(nsc_grow_thresh(:)) .AND.                                    &
           (nsc_grow_thresh(:) < 0.0 .OR. nsc_grow_thresh(:) >= 1.0)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_grow_thresh_io must be a fraction of C_max, 0-1.')
  END IF
  IF ( ANY(is_set(nsc_grow_thresh(:)) .AND.                                    &
           nsc_grow_thresh(:) <= nsc_reserve_frac(:)) ) THEN
    errcode = -101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_grow_thresh_io is at or below nsc_reserve_frac_io: '  // &
                 'it has no effect there.')
  END IF
END IF
! Sapwood pool: the heartwood rate set (> 0) for the PFTs with the memory
! model.
!
! MDK, 31/10/26
IF ( l_nsc_sapwood_pool ) THEN
  IF ( ANY(pft_xylem_impairment_model(1:npft) == xylem_impairment_memory      &
           .AND. nsc_heartwood_rate(1:npft) <= 0.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_nsc_sapwood_pool needs nsc_heartwood_rate_io > 0 '    //   &
                 '(per year) for the memory-model PFTs.')
  END IF
END IF
! Pipe-model target: TRIFFID's live stemwood is the wood / a_ws, so with
! a_ws below 1 the target exceeds the wood, is capped there and leaves no
! heartwood. Lowering eta_sl_io alone changes the balanced LAI and the
! wood; scale a_ws_io up by the same factor to keep a_ws_io * eta_sl_io.
!
! MDK, 04/11/26
IF ( l_nsc_pipe_target ) THEN
  IF ( ANY(pft_xylem_impairment_model(1:npft) == xylem_impairment_memory      &
           .AND. a_ws(1:npft) < 1.0) ) THEN
    errcode = -101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_nsc_pipe_target with a_ws_io < 1 for a memory-model '  //  &
                 'PFT: the target exceeds the wood. Lower eta_sl_io and '  //  &
                 'raise a_ws_io by the same factor.')
  END IF
END IF
! Ring cohorts: the conductivity's e-folding (years) is > 0 if set. With
! the cohorts the new ring's conductance ratio does not act on the stem
! (the radial profile replaces it), so setting it gives a warning.
!
! MDK, 05/11/26
IF ( ANY(is_set(nsc_ring_cond_efold(:)) .AND.                                 &
         nsc_ring_cond_efold(:) <= 0.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'nsc_ring_cond_efold_io must be > 0 (years) if set.')
END IF
IF ( l_nsc_sapwood_rings .AND.                                                 &
     ANY(ABS(nsc_xylem_cond_ratio_io(1:npft) - rmdi) > EPSILON(1.0)) ) THEN
  errcode = -101
  CALL ereport(RoutineName, errcode,                                           &
               'nsc_xylem_cond_ratio_io does not act on the stem with the ' // &
               'ring cohorts (l_nsc_sapwood_rings): set the radial '       //  &
               'profile with nsc_ring_cond_efold_io.')
END IF
! Ring cohorts by season: the ring-porous day of year 1-366 if set.
!
! MDK, 04/11/26
IF ( ANY(is_set(nsc_ring_func_doy(1:npft)) .AND.                              &
         (nsc_ring_func_doy(1:npft) < 1.0 .OR.                                 &
          nsc_ring_func_doy(1:npft) > 366.0)) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'nsc_ring_func_doy_io must be 1-366 if set.')
END IF
IF ( .NOT. l_nsc_sapwood_rings .AND.                                           &
     ANY(is_set(nsc_ring_func_doy(1:npft))) ) THEN
  errcode = -101
  CALL ereport(RoutineName, errcode,                                           &
               'nsc_ring_func_doy_io acts only with the ring cohorts '     //  &
               '(l_nsc_sapwood_rings).')
END IF
! The ring cohorts' settings that would do nothing or contradict: a
! ring-porous earlywood that keeps its conductivity (no efold) is never
! lost; the earlywood must conduct before its ring year ends; and the
! rings should outnumber those in the sapwood, 1 / nsc_heartwood_rate.
!
! MDK, 04/11/26
IF ( l_nsc_sapwood_rings ) THEN
  IF ( ANY(is_set(nsc_ring_func_doy(1:npft)) .AND.                            &
           .NOT. is_set(nsc_ring_cond_efold(1:npft))) ) THEN
    errcode = -101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_ring_func_doy_io set without nsc_ring_cond_efold_io: '// &
                 'the earlywood is not lost.')
  END IF
  IF ( ANY(is_set(nsc_ring_func_doy(1:npft)) .AND.                            &
           is_set(nsc_grow_end_doy(1:npft)) .AND.                              &
           nsc_ring_func_doy(1:npft) >= nsc_grow_end_doy(1:npft)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_ring_func_doy_io must be before nsc_grow_end_doy_io.')
  END IF
  IF ( ANY(pft_xylem_impairment_model(1:npft) == xylem_impairment_memory      &
           .AND. nsc_heartwood_rate(1:npft) > 0.0 .AND.                        &
           REAL(nsc_n_ring) < 1.0 / MAX(nsc_heartwood_rate(1:npft),            &
                                        TINY(1.0)) - 0.5) ) THEN
    errcode = -101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_n_ring is below 1 / nsc_heartwood_rate_io: the last '//  &
                 'ring merges much of the sapwood.')
  END IF
END IF
! Earlywood and latewood (l_nsc_ring_earlywood): a PFT has them when it has
! the earlywood's share of a ring's carbon set (0-1, both ends excluded);
! the others keep plain rings. A PFT with them needs the memory impairment
! model, the earlywood's share of the ring's conductance (0-1) and no
! nsc_ring_func_doy_io. The earlywood's winter share is 0-1 and the
! maturation days are >= 0. A conductance share of 1 needs a winter share
! above 0, as otherwise a ring older than a year conducts nothing. Without
! the switch the four parameters do nothing.
!
! MDK, 17/11/26
IF ( l_nsc_ring_earlywood ) THEN
  IF ( ANY(is_set(nsc_earlywood_carbon_frac(1:npft)) .AND.                     &
           (nsc_earlywood_carbon_frac(1:npft) <= 0.0 .OR.                      &
            nsc_earlywood_carbon_frac(1:npft) >= 1.0)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_earlywood_carbon_frac_io must be between 0 and 1 (both '   //  &
                 'excluded) where it is set.')
  END IF
  IF ( ANY(is_set(nsc_earlywood_carbon_frac(1:npft)) .AND.                     &
           pft_xylem_impairment_model(1:npft) /= xylem_impairment_memory) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_earlywood_carbon_frac_io is set for a PFT without the '    //  &
                 'memory impairment model, which has no rings.')
  END IF
  IF ( ANY(is_set(nsc_earlywood_carbon_frac(1:npft)) .AND.                     &
           (nsc_earlywood_cond_frac(1:npft) < 0.0 .OR.                         &
            nsc_earlywood_cond_frac(1:npft) > 1.0)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_earlywood_cond_frac_io must be 0-1 for each PFT with '   //  &
                 'nsc_earlywood_carbon_frac_io set.')
  END IF
  IF ( ANY(nsc_earlywood_winter_frac(1:npft) < 0.0 .OR.                        &
           nsc_earlywood_winter_frac(1:npft) > 1.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_earlywood_winter_frac_io must be 0-1.')
  END IF
  IF ( ANY(is_set(nsc_earlywood_carbon_frac(1:npft)) .AND.                     &
           nsc_earlywood_cond_frac(1:npft) >= 1.0                              &
           .AND. nsc_earlywood_winter_frac(1:npft) <= 0.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_earlywood_cond_frac_io = 1 needs nsc_earlywood_winter_frac_io ' //  &
                 '> 0: otherwise a ring older than a year conducts '      //  &
                 'nothing.')
  END IF
  IF ( ANY(nsc_earlywood_mature_days(1:npft) < 0.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_earlywood_mature_days_io must be >= 0.')
  END IF
  IF ( ANY(is_set(nsc_earlywood_carbon_frac(1:npft)) .AND.                     &
           is_set(nsc_ring_func_doy(1:npft))) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_ring_func_doy_io is not used with '                 //  &
                 'nsc_earlywood_carbon_frac_io set (the earlywood conducts as '  //  &
                 'its vessels mature): unset it.')
  END IF
  ! With s < 1 the earlywood's winter loss comes from s; the age curve c(a)
  ! (nsc_ring_cond_efold_io) acts on the whole ring as well, so it should
  ! describe only the latewood's decline with age, or be unset.
  IF ( ANY(is_set(nsc_earlywood_carbon_frac(1:npft)) .AND.                     &
           nsc_earlywood_winter_frac(1:npft) < 1.0                             &
           .AND. is_set(nsc_ring_cond_efold(1:npft))) ) THEN
    errcode = -101
    CALL ereport(RoutineName, errcode,                                         &
                 'nsc_earlywood_winter_frac_io < 1 with nsc_ring_cond_efold_io ' //  &
                 'set: both reduce an older ring''s conductance, so the ' //  &
                 'earlywood''s winter loss is counted twice unless the '  //  &
                 'age curve describes the latewood only.')
  END IF
ELSE IF ( ANY(is_set(nsc_earlywood_carbon_frac(1:npft)) .OR.                   &
              is_set(nsc_earlywood_cond_frac(1:npft)) .OR.                     &
              ABS(nsc_earlywood_winter_frac(1:npft) - 1.0) > 0.0 .OR.          &
              ABS(nsc_earlywood_mature_days(1:npft)) > 0.0) ) THEN
  errcode = -101
  CALL ereport(RoutineName, errcode,                                           &
               'nsc_earlywood_carbon_frac_io, nsc_earlywood_cond_frac_io, '           //  &
               'nsc_earlywood_winter_frac_io and nsc_earlywood_mature_days_io '    //  &
               'act only with l_nsc_ring_earlywood.')
END IF
! Maximum rooting depth (rootd_max_ft_io): must be > 0. Deeper than the
! soil column it removes no roots, so the run warns.
!
! MDK, 03/11/26
IF ( ANY(is_set(rootd_max_ft(1:npft)) .AND. rootd_max_ft(1:npft) <= 0.0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'rootd_max_ft_io must be > 0 (or unset for no maximum '    //  &
               'rooting depth).')
END IF
IF ( ASSOCIATED(dzsoil) ) THEN
  IF ( ANY(is_set(rootd_max_ft(1:npft)) .AND.                                  &
           rootd_max_ft(1:npft) >= SUM(dzsoil)) ) THEN
    errcode = -101
    CALL ereport(RoutineName, errcode,                                         &
                 'rootd_max_ft_io is at or below the bottom of the soil ' //  &
                 'column, so it removes no roots.')
  END IF
END IF
! Stem recovery (l_ximpair_rec_nsc) is ring renewal by TRIFFID wood
! growth, which only natural PFTs have: a crop PFT (index > nnpft) with
! the memory impairment model would never recover, so the run stops.
! (TRIFFID runs only the natural PFTs, 1:nnpft, and leaves crop cover
! to the crop model, so a crop PFT gets no ring renewal even with
! l_triffid.)
!
! MDK, 26/10/26
IF ( l_ximpair_rec_nsc .AND. npft > nnpft ) THEN
  IF ( ANY(pft_xylem_impairment_model(nnpft+1:npft) ==                         &
           xylem_impairment_memory) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_ximpair_rec_nsc (stem recovery by ring renewal, '      // &
                 'TRIFFID wood growth) with the memory impairment model '  // &
                 'on a crop PFT (index > nnpft): crops have no TRIFFID '   // &
                 'wood growth, so the stem would never recover.')
  END IF
END IF
! Ring renewal dilutes the memory model's stem loss by TRIFFID's wood
! growth: without the store (l_triffid_nsc) or without dynamic TRIFFID
! (l_triffid, not l_trif_eq) it would do nothing, so the run stops. The
! stem cap is renewed only by the rings: no other recovery (the annual
! reset) may raise it. (It needs a memory-model PFT: checked below.)
! nsc_xylem_cond_ratio_io acts only with stem recovery (warning).
!
! MDK, 26/10/26
IF ( l_ximpair_rec_nsc .AND.                                                   &
     ( .NOT. l_triffid_nsc .OR. .NOT. l_triffid .OR. l_trif_eq ) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'l_ximpair_rec_nsc (stem recovery by ring renewal, '        //  &
               'TRIFFID wood growth) needs l_triffid_nsc=T, l_triffid=T '  //  &
               'and l_trif_eq=F; without them the stem would never '       //  &
               'recover.')
END IF
! The water released by cavitation (l_ximpair_cav_water) needs the wood
! density of each PFT on the memory impairment model, and a lumen fraction,
! where given, between 0 and 1.
!
! MDK, 12/11/26
IF ( l_ximpair_cav_water ) THEN
  DO i = 1,npft
    IF ( pft_xylem_impairment_model(i) == xylem_impairment_memory .AND.        &
         wood_density(i) <= 0.0 ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'l_ximpair_cav_water needs wood_density_io for the ' //     &
                   'PFTs on the memory impairment model.')
    END IF
    IF ( ABS(xyl_lumen_frac_io(i) - rmdi) > EPSILON(1.0) .AND.                 &
         ( xyl_lumen_frac_io(i) <= 0.0 .OR. xyl_lumen_frac_io(i) > 1.0 ) ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'xyl_lumen_frac_io must be > 0 and <= 1.')
    END IF
  END DO
END IF

! The leaf width of a PFT, where given, is above 0 (m).
!
! MDK, 24/11/26
DO i = 1,npft
  IF ( ABS(leaf_width_io(i) - rmdi) > EPSILON(1.0) .AND.                       &
       leaf_width_io(i) <= 0.0 ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode, 'leaf_width_io must be > 0.')
  END IF
END DO

! Vcmax dynamics during ontogeny parameters (vcmax_ontogeny).
!
! MDK, 08/12/26
DO i = 1,npft
  IF ( ( ABS(vcmax_ont_kd_io(i) - rmdi) > EPSILON(1.0) .AND.                   &
         vcmax_ont_kd_io(i) < 0.0 ) .OR.                                       &
       ( ABS(vcmax_ont_t90_io(i) - rmdi) > EPSILON(1.0) .AND.                  &
         vcmax_ont_t90_io(i) <= 0.0 ) .OR.                                     &
       ( ABS(vcmax_ont_phi0_io(i) - rmdi) > EPSILON(1.0) .AND.                 &
         ( vcmax_ont_phi0_io(i) < 0.0 .OR. vcmax_ont_phi0_io(i) > 1.0 ) ) .OR. &
       ( ABS(vcmax_ont_chl_io(i) - rmdi) > EPSILON(1.0) .AND.                  &
         vcmax_ont_chl_io(i) <= 0.0 ) .OR.                                     &
       ( vcmax_ont_pft_io(i) /= imdi .AND. vcmax_ont_pft_io(i) /= 0 .AND.      &
         vcmax_ont_pft_io(i) /= 1 ) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode, 'vcmax_ont_*_io: kd >= 0, t90 > 0, ' // &
                 '0 <= phi0 <= 1, chl > 0, pft 0 or 1.')
  END IF
END DO

! The GlobResp leaf dark respiration (leaf_resp_model 2) needs the offset r0
! of every C3 PFT.
!
! MDK, 15/11/26
IF ( leaf_resp_model == leaf_resp_globresp ) THEN
  DO i = 1,npft
    IF ( c3(i) == 1 .AND. ABS(rd_r0_io(i) - rmdi) <= EPSILON(1.0) ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'leaf_resp_model = 2 needs rd_r0_io for every C3 PFT.')
    END IF
  END DO
END IF
! The retired annual reset of the embolism (ximpair_reset_mmdd_io): it
! refilled the embolised xylem, which the model does not do. Old namelists
! are read; a date set stops the run.
!
! MDK, 12/11/26
IF ( ANY(ximpair_reset_mmdd_io(1:npft) /= imdi .AND.                           &
         ximpair_reset_mmdd_io(1:npft) > 0) ) THEN
  errcode = 101
  CALL ereport(RoutineName, errcode,                                           &
               'ximpair_reset_mmdd_io is retired: embolised xylem is not ' //  &
               'refilled.')
END IF
IF ( .NOT. l_ximpair_rec_nsc .AND.                                             &
     ANY(ABS(nsc_xylem_cond_ratio_io(1:npft) - rmdi) > EPSILON(1.0)) ) THEN
  errcode = -101
  CALL ereport(RoutineName, errcode,                                           &
               'nsc_xylem_cond_ratio_io is set without stem recovery '     //  &
               '(l_ximpair_rec_nsc=F): it has no effect.')
END IF
! Hydraulic mortality (l_trif_hydmort): parameter ranges and the damage
! state it is driven by.
!
! MDK, 21/10/26
IF ( l_trif_hydmort ) THEN
  IF ( ANY(hydmort_mu(:) <= 0.0) .OR. ANY(hydmort_width(:) <= 0.0) .OR.     &
       ANY(hydmort_plc_bg(:) < 0.0) .OR.                                      &
       ANY(hydmort_plc_bg(:) >= hydmort_mu(:)) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_trif_hydmort needs hydmort_mu_io > 0, '                // &
                 'hydmort_width_io > 0 and '                               // &
                 '0 <= hydmort_plc_bg_io < hydmort_mu_io.')
  END IF
  IF ( .NOT. ANY(pft_xylem_impairment_model(:) == xylem_impairment_memory) ) &
  THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_trif_hydmort needs pft_xylem_impairment_model = 3 '    // &
                 '(memory) for at least one PFT.')
  END IF
END IF
IF ( l_ximpair_rec_nsc ) THEN
  IF ( .NOT. ANY(pft_xylem_impairment_model(:) == xylem_impairment_memory) ) &
  THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_ximpair_rec_nsc needs pft_xylem_impairment_model = 3 ' // &
                 '(memory) for at least one PFT.')
  END IF
END IF
! Equilibrium TRIFFID changes the cover without the dilution of the
! memory model's damage (ximpair_dilute_area runs after lotka, not
! lotka_eq), so cover gained keeps the old damage.
!
! MDK, 25/10/26
IF ( l_trif_eq .AND. l_veg_compete .AND.                                       &
     ANY(pft_xylem_impairment_model(:) == xylem_impairment_memory) ) THEN
  errcode = -101
  CALL ereport(RoutineName, errcode,                                           &
               'l_trif_eq: xylem damage is not diluted when the ' //           &
               'equilibrium solve gains PFT cover.')
END IF

! ---------------------------------------------------------------------
! The conductance model parameters and critical conductance while not
!  input by the user are constant through out the simulation. To save
!  repeated calculations they are calculated here. JBaguley
! ---------------------------------------------------------------------
DO i = 1, npft

  ! kcrit_fractional_loss = 1 gives kcrit = 0: the curve fit below takes
  ! LOG(0), and the memory impairment divides by kcrit once the cap reaches
  ! it.
  !
  ! MDK, 22/10/26
  IF ( kcrit_fractional_loss(i) >= 1.0 ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'kcrit_fractional_loss_io must be below 1.')
  END IF

  ! The stomatal optimisation runs the plant hydraulics for every PFT, so
  ! each needs a conductance model and a critical loss: unset, they would
  ! be copied as imdi and rmdi (psi_crit then NaN) and the run would go
  ! on. It also takes the root-zone psi and the soil-to-root link from
  ! fsmc_mod = 2, so 0 or 1 stops the run.
  !
  ! MDK, 25/10/26
  IF ( leaf_flux_mod == leaf_flux_stom_opt ) THEN
    IF ( pft_conductance_model(i) /= 1 .AND.                                   &
         pft_conductance_model(i) /= 2 ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'The stomatal optimisation needs ' //                       &
                   'pft_conductance_model_io = 1 or 2 for every PFT.')
    END IF
    IF ( kcrit_fractional_loss(i) < 0.0 ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'The stomatal optimisation needs ' //                       &
                   'kcrit_fractional_loss_io (0 to 1) for every PFT.')
    END IF
#if !defined(UM_JULES)
    IF ( fsmc_mod(i) /= 2 ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'The stomatal optimisation needs fsmc_mod_io = 2 for ' //   &
                   'every PFT (root-zone psi and soil-to-root conductance).')
    END IF
#endif
  END IF

  ! Calculate critical conductance
  kcrit(i) = (1-kcrit_fractional_loss(i))*kmax_pft(i)

  ! First check that the input values of P50 and P88 are valid if a
  ! conductance model has been chosen (pft_conductance_model = 1 or 2).
  ! The values of P50 and P88 must satisfy the following condition:
  !   0.0 > P50 > P88
  SELECT CASE (pft_conductance_model(i))
  CASE (1,2)
    ! kmax_pft_io is in mmol m-2 s-1 MPa-1 (plant values ~0.1-10). A value
    ! below 1e-4 is almost certainly in mol m-2 s-1 Pa-1 (e.g. 0.4e-9),
    ! which would silently mean ~no conductance.
    IF (kmax_pft_io(i) <= 0.0 .OR. kmax_pft_io(i) < 1.0e-4) THEN
      errcode = 101  !  a hard error
      CALL ereport(RoutineName, errcode,                                       &
               'kmax_pft_io must be > 1e-4, in mmol m-2 s-1 MPa-1 (e.g. ' //   &
               '0.9), not mol m-2 s-1 Pa-1 (e.g. 0.9e-9).')
    END IF
    ! P50 and P88 must be set (unset, rmdi would pass the tests below).
    !
    ! MDK, 25/10/26
    IF ( ABS(P50(i) - rmdi) < EPSILON(1.0) .OR.                                &
         ABS(P88(i) - rmdi) < EPSILON(1.0) ) THEN
      errcode = 101  !  a hard error
      CALL ereport(RoutineName, errcode,                                       &
               'p50_io and p88_io must be set (MPa) with ' //                  &
               'pft_conductance_model_io = 1 or 2.')
    END IF
    ! Raise error if P50 is not less than zero.
    IF (0.0 <= P50(i)) THEN
      errcode = 101  !  a hard error
      CALL ereport(RoutineName, errcode,                                       &
               'P50 must be less than zero.')
    ! Raise error if P88 is not less than P50.
    ELSE IF (P50(i) <= P88(i)) THEN
      errcode = 101  !  a hard error
      CALL ereport(RoutineName, errcode,                                       &
               'P88 must be less than P50 (and zero).')
    END IF
  CASE DEFAULT
    ! No conductance model selected so no need to test parameters.
  END SELECT

  SELECT CASE (pft_conductance_model(i))
  CASE (1) ! Cumulative Weibull xylem conductance model
    ! Model equation:
    !   k(psi) = kmax * exp(-(psi/b)^c)

    ! Equation for the shape parameter c:
    !      ln(ln(1-0.5)/ln(1-0.88))
    ! c = --------------------------
    !          (ln(P50/P88))
    ! The numerator is -1.11805: P88 at 88% loss of conductivity (12%
    ! conductance remaining).
    conductance_c_pft(i) = LOG( LOG(1.0 - 0.5)/LOG(1.0 - 0.88) )/LOG( P50(i)/P88(i) )

    ! Equation for the sensitivity parameter b:
    !             P50                 P50
    ! b = ------------------ = -----------------
    !      (-ln(0.5))^(1/c)     (0.69315)^(1/c)
    conductance_b_pft(i) = P50(i)/( 0.69315**(1/conductance_c_pft(i)) )

    ! Equation for the critical conductance:
    ! psi_crit = b * (-ln(1 - kcrit/kmax))^(1/c)
    psi_crit(i) = conductance_b_pft(i)                                         &
                  * (-LOG(1 - kcrit_fractional_loss(i)))                       &
                     **(1/conductance_c_pft(i))

  CASE (2) ! SOX xylem conductance model
    ! Model equation:
    !   k(psi) = kmax / (1 + (psi/P50)^c)

    ! By the definition of the conductance model used by SOX, the
    !  sensitivity parameter b is equal to the P50 parameter.
    conductance_b_pft(i) = P50(i)

    ! Equation for the shape parameter c:
    !      ln(1/0.12 - 1)
    ! c = ----------------
    !       ln(P88/P50)
    ! with P88 at 88% loss of conductivity (12% remaining).
    conductance_c_pft(i) = LOG( 1.0/0.12 - 1.0 )/LOG( P88(i)/P50(i) )

    ! Equation for the critical water potential, where k/kmax has fallen
    ! to (1 - kcrit_fractional_loss):
    !                            1
    ! psi_crit = P50 * ( ------------------------ - 1)^(1/c)
    !                     1 - kcrit_fractional_loss
    psi_crit(i) = P50(i)                                                      &
                  * ( (1.0/(1 - kcrit_fractional_loss(i))) - 1 )              &
                     **(1/conductance_c_pft(i))

  CASE DEFAULT
    ! No conductance model selected so leave the parameters set to 0.0.
  END SELECT
ENDDO

! ---------------------------------------------------------------------
! Root / stem / leaf segments (l_som_plant_segments), as in GDAY
! (gs_opt.c setup_plant). The segments share the whole-plant resistance in
! proportion to seg_frac, so segment s has maximum conductance
! kmax * sum(seg_frac) / seg_frac(s) and the three in series give kmax when
! well watered. Each segment has its own cumulative Weibull curve from its
! P50/P88, defaulting to the PFT's (one set of traits for the whole plant).
! Only used with pft_conductance_model = 1 (checked in jules_vegetation).
! ---------------------------------------------------------------------
DO i = 1, npft
  seg_frac(:) = [ seg_frac_root_io(i), seg_frac_stem_io(i),                   &
                  seg_frac_leaf_io(i) ]
  p50_seg(:)  = mpa_to_pa([ p50_root_io(i), p50_stem_io(i), p50_leaf_io(i) ])
  p88_seg(:)  = mpa_to_pa([ p88_root_io(i), p88_stem_io(i), p88_leaf_io(i) ])
  IF ( l_som_plant_segments .AND. pft_conductance_model(i) /= 1 ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_som_plant_segments needs pft_conductance_model = 1.')
  END IF
  ! The capacitance store (l_som_capacitance, or the leak that turns it on)
  ! always works on the segment curves, which are Weibull: with the SOX
  ! curve they would hold SOX b and c used in the Weibull formulas.
  ! MDK, 03/11/26
  IF ( l_som_capacitance_on .AND. pft_conductance_model(i) /= 1 ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_som_capacitance (or som_cuticular_leak > 0) needs ' //     &
                 'pft_conductance_model = 1.')
  END IF
  IF ( l_som_plant_segments .AND. pft_xylem_impairment_model(i) /= 0 .AND.   &
       pft_xylem_impairment_model(i) /= xylem_impairment_memory ) THEN
    ! With segments only the memory model is coded: its cap is applied to
    ! the stem and leaf segments (the PFT curve), not the root segment.
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'l_som_plant_segments can only be combined with ' //          &
                 'pft_xylem_impairment_model = 0 or 3 (memory).')
  END IF
  ! The kmax-impaired model needs its three parameters, and works with
  ! neither the plant capacitance nor the cuticular loss, whose store follows
  ! the capped curve.
  !
  ! MDK, 11/12/26
  IF ( pft_xylem_impairment_model(i) == xylem_impairment_kmax ) THEN
    IF ( ANY( ABS( [ ximpair_leaf_weight(i), ximpair_new_kmax_weight(i),      &
                     ximpair_threshold_fraction_io(i) ] - rmdi )               &
              < EPSILON(1.0) ) ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'pft_xylem_impairment_model = 1 (kmax) needs ' //           &
                   'ximpair_leaf_weight_io, ximpair_new_kmax_weight_io ' //    &
                   'and ximpair_threshold_fraction_io.')
    END IF
    IF ( l_som_capacitance_on ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode,                                       &
                   'pft_xylem_impairment_model = 1 (kmax) does not work ' //   &
                   'with l_som_capacitance or som_cuticular_leak > 0.')
    END IF
  END IF
  IF ( pft_xylem_impairment_model(i) == xylem_impairment_memory .AND.         &
       ximpair_psi_driver(i) == ximpair_driver_stem .AND.                      &
       .NOT. l_som_plant_segments ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'ximpair_psi_driver = 4 (stem) needs l_som_plant_segments.')
  END IF
  ! SOX_opt with xylem impairment needs the bounded search, which returns
  ! the stem water potential for the stem damage; the flat search does not.
  !
  ! MDK, 15/11/26
  IF ( ( pft_xylem_impairment_model(i) /= 0 .OR. l_ximpair_seg_memory ) .AND.  &
       stomata_model == stomata_sox_opt .AND.                                  &
       som_ci_search /= som_ci_bounded ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'SOX_opt (stomata_model = 5) with xylem impairment ' //       &
                 'needs som_ci_search = 2 (bounded).')
  END IF
  ! A list of the models it works with, not of those it doesn't: Jacobs,
  ! Medlyn and SOX-analytical never see the impaired curve, so
  ! impairment would silently do nothing with them.
  !
  ! The models on the plant hydraulics all take their supply from the
  ! impaired path. The costs: profit max and CGain are relative to the
  ! intact plant (kl_hc_max, kmax_ref), so the stored damage counts; CMax
  ! is per unit of intact leaf area; ProfitMax2 takes E_crit from the path
  ! the search runs on, so damage shrinks E_crit with
  ! ximpair_damage_lowers_psi_leaf (Wang et al. 2020: drought history
  ! reduces E_crit); SOX_opt's factor is on the impaired path. With
  ! ximpair_damage_lowers_e the search is on the intact path.
  ! CAP has no cost and supply-loss no optimisation: both see the damage
  ! through the supply alone.
  !
  ! MDK, 15/11/26
  IF ( pft_xylem_impairment_model(i) /= 0 .AND.                                &
       stomata_model /= stomata_profit_max .AND.                               &
       stomata_model /= stomata_sox_opt .AND.                                  &
       stomata_model /= stomata_cmax .AND.                                     &
       stomata_model /= stomata_cgain .AND.                                    &
       stomata_model /= stomata_supply_loss .AND.                              &
       stomata_model /= stomata_cap .AND.                                      &
       stomata_model /= stomata_pm2 ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'pft_xylem_impairment_model /= 0 needs stomata_model = 4 ' // &
                 'to 7 or 9 to 11 (a model on the plant hydraulics).')
  END IF
  IF ( ANY(seg_frac(:) <= 0.0) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'seg_frac_root_io/stem/leaf must all be > 0.')
  END IF
  ! Segments given for the plant capacitance with l_som_plant_segments off
  ! (l_som_seg_whole): all three on the PFT curve, so the segment curves
  ! may not be set.
  !
  ! MDK, 26/10/26
  IF ( l_som_seg_whole .AND.                                                   &
       ( ANY(ABS([ p50_root_io(i), p50_stem_io(i), p50_leaf_io(i),             &
                   p88_root_io(i), p88_stem_io(i), p88_leaf_io(i) ]            &
                 - rmdi) >= EPSILON(1.0)) .OR. seg_root_vc_io(i) /= 0 ) ) THEN
    errcode = 101
    CALL ereport(RoutineName, errcode,                                         &
                 'Plant capacitance with l_som_plant_segments=F puts the ' // &
                 'segments on the PFT curve: p50/p88_root/stem/leaf_io '    // &
                 'must be unset and seg_root_vc_io = 0.')
  END IF
  DO iseg = 1,3
    seg_kfac(i,iseg) = SUM(seg_frac(:)) / seg_frac(iseg)
    ! Root curve from P50 alone (seg_root_vc_io = 1; see its declaration).
    IF ( iseg == 1 .AND. ( seg_root_vc_io(i) == 1 .OR.                         &
                           seg_root_vc_io(i) == 2 ) ) THEN
      IF ( ABS(p50_seg(1) - rmdi) < EPSILON(1.0) .OR.                          &
           ABS(p88_seg(1) - rmdi) >= EPSILON(1.0) ) THEN
        errcode = 101
        CALL ereport(RoutineName, errcode,                                     &
                     'seg_root_vc_io = 1 or 2 needs p50_root_io set and '   // &
                     'p88_root_io unset.')
      END IF
      IF ( seg_root_vc_io(i) == 1 ) THEN
        ! Christoffersen et al. (2016)
        a_root = 2.176 * ( ABS(p50_seg(1)) * 1.0e-6 )**(-0.17)
        p88_seg(1) = p50_seg(1) * ( 1.0 / 0.12 - 1.0 )**( 1.0 / a_root )
      ELSE
        ! XFT root fit, |P88| = 2.61 * |P50|^0.70 (MPa)
        p88_seg(1) = -2.61e6 * ( ABS(p50_seg(1)) * 1.0e-6 )**0.70
      END IF
    ELSE IF ( iseg == 1 .AND. seg_root_vc_io(i) /= 0 ) THEN
      errcode = 101
      CALL ereport(RoutineName, errcode, 'seg_root_vc_io should be 0, 1 or 2.')
    END IF
    IF ( ABS(p50_seg(iseg) - rmdi) < EPSILON(1.0) ) p50_seg(iseg) = P50(i)
    IF ( ABS(p88_seg(iseg) - rmdi) < EPSILON(1.0) ) p88_seg(iseg) = P88(i)
    IF ( pft_conductance_model(i) == 1 ) THEN
      IF ( 0.0 <= p50_seg(iseg) .OR. p50_seg(iseg) <= p88_seg(iseg) ) THEN
        errcode = 101
        CALL ereport(RoutineName, errcode,                                     &
                     'segment P50/P88 must satisfy 0 > P50 > P88.')
      END IF
      conductance_c_seg(i,iseg) = LOG( LOG(1.0 - 0.5)/LOG(1.0 - 0.88) )      &
                                  / LOG( p50_seg(iseg)/p88_seg(iseg) )
      conductance_b_seg(i,iseg) = p50_seg(iseg)                               &
                                  / ( 0.69315**(1/conductance_c_seg(i,iseg)) )
    ELSE
      conductance_b_seg(i,iseg) = conductance_b_pft(i)
      conductance_c_seg(i,iseg) = conductance_c_pft(i)
    END IF
  END DO
END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
RETURN
END SUBROUTINE init_pftparm_allocated

! *****************************************************************************
! A water potential read in MPa, in Pa for the model; unset (rmdi) stays
! unset.
!
! MDK, 25/10/26
! *****************************************************************************
ELEMENTAL FUNCTION mpa_to_pa( psi_mpa ) RESULT( psi_pa )

USE missing_data_mod, ONLY: rmdi

REAL(KIND=real_jlslsm), INTENT(IN) :: psi_mpa
REAL(KIND=real_jlslsm) :: psi_pa

IF ( ABS(psi_mpa - rmdi) > EPSILON(1.0) ) THEN
  psi_pa = psi_mpa * 1.0e6
ELSE
  psi_pa = rmdi
END IF

END FUNCTION mpa_to_pa

! *****************************************************************************
! Stops the run if a water potential that is set is 1000 or more in size:
! it is in Pa, not MPa (e.g. P50 -2.5e6 instead of -2.5). Unset is rmdi, or
! below -1e29 (the "not set" of nsc_psi_turg_* and phen_psi_tlp).
!
! MDK, 25/10/26
! *****************************************************************************
SUBROUTINE check_mpa( name, psi_mpa )

USE missing_data_mod, ONLY: rmdi
USE ereport_mod, ONLY: ereport

CHARACTER(LEN=*), INTENT(IN) :: name
REAL(KIND=real_jlslsm), INTENT(IN) :: psi_mpa(:)

INTEGER :: errcode

IF ( ANY( ABS(psi_mpa(:) - rmdi) > EPSILON(1.0) .AND.                         &
          psi_mpa(:) > -1.0e29 .AND. ABS(psi_mpa(:)) >= 1000.0 ) ) THEN
  errcode = 101
  CALL ereport('CHECK_MPA', errcode,                                           &
               TRIM(name) // ' is read in MPa (e.g. -2.5), not Pa '   //  &
               '(-2.5e6); utils/upgrade_nml_gce.py converts old namelists.')
END IF

END SUBROUTINE check_mpa

END MODULE pftparm_io
