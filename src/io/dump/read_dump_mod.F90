#if !defined(RIVERS_ONLY)
! *****************************COPYRIGHT**************************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT**************************************

MODULE read_dump_mod

IMPLICIT NONE

CONTAINS

SUBROUTINE read_dump(file_name, identifiers)

USE trifctl, ONLY: asteps_since_triffid
  ! MDK, 24/10/26
USE trifctl, ONLY: asteps_phen
USE sf_stom_state_mod, ONLY: sf_stom_state_alloc, f_vcmax_psi_state, cpl_state
USE plant_water_store_mod, ONLY: store_state_alloc, store_w, store_c,          &
                                 store_q, store_w_xyl, store_q_frac
USE sf_stom_state_mod, ONLY: store_e_prev, shared_e_shd_prev,                &
                             shared_amax_shd_prev
USE jules_fields_mod, ONLY: crop_vars, psparms, toppdm, ainfo, trif_vars,      &
                            soilecosse, progs, progs_data, trifctltype,        &
                            jules_vars, fluxes, rivers, water_resources
USE imgn_vars_mod, ONLY: imgn_vars
! MDK, 30/10/26
USE xylem_impairment_memory_mod, ONLY: ximpair_memory_alloc, ximpair_lock,     &
    ximpair_repair_pend, ximpair_area_w
USE phen_budburst_mod, ONLY: phen_bb_alloc, phen_gdd, phen_bb_day,             &
                             phen_dormant
USE phen_budburst_mod, ONLY: phen_sen_s, phen_sen_day, phen_sen_phen0
USE triffid_nsc_mod, ONLY: triffid_nsc_alloc, nsc_pft, nsc_npp_mean, nsc_npp_wt, &
    nsc_npp_day, nsc_turg_acc, nsc_t_run, nsc_ft_mean, nsc_regrow_acc
USE leaf_shed_mod, ONLY: leaf_shed_alloc, phen_nlow, phen_nhigh, phen_fbleaf,  &
    shed_f_psi, shed_nup, shed_psi_pd, shed_psi_md, heat_dam_pft,              &
    phen_shed_debt, heat_live, shed_cold_steps   ! MDK, 19/12/26
USE leaf_trim_mod, ONLY: leaf_trim_alloc, trim_anet_sum, trim_time_leaf,       &
                         trim_time, trim_share, trim_anet_yr
USE triffid_nsc_mod, ONLY: nsc_cmax_pft, nsc_wpot_pft, nsc_resp_pft,          &
                           nsc_season_factor_acc
USE triffid_nsc_mod, ONLY: nsc_wood_lost, nsc_sapwood
USE triffid_nsc_mod, ONLY: nsc_net_wood_growth
USE triffid_nsc_mod, ONLY: nsc_xylem_prod_pft   ! MDK, 09/11/26
USE triffid_nsc_mod, ONLY: nsc_sapwood_target, nsc_lai_peak, nsc_lai_peak_prev
USE xylem_impairment_memory_mod, ONLY: ximpair_ring_frac, ximpair_ring_loss
! The rings' two parts.
!
! MDK, 05/11/26
USE xylem_impairment_memory_mod, ONLY: ximpair_ring_damaged_share,             &
    ximpair_ring_loss_low
USE xylem_impairment_memory_mod, ONLY: ximpair_ring_year, ximpair_ring_peak
USE xylem_impairment_memory_mod, ONLY: ximpair_heartwood_rate_mean
! The rings' earlywood.
!
! MDK, 17/11/26
USE xylem_impairment_memory_mod, ONLY: ximpair_ring_earlywood_c_frac,     &
                                       ximpair_earlywood_start_doy,            &
                                       earlywood_start_none
! The store's earlywood loan.
!
! MDK, 17/11/26
USE triffid_nsc_mod, ONLY: nsc_earlywood_loan
USE jules_vegetation_mod, ONLY: l_nsc_sapwood_rings, nsc_n_ring
USE xylem_impairment_seg_state_mod, ONLY: ximpair_seg_state_alloc,             &
    ximpair_kcap_leaf, ximpair_psi_stem
USE triffid_hydmort_mod, ONLY: hydmort_alloc, hydmort_pref, hydmort_dead_pft,  &
    hydmort_plc_peak
USE vcmax_ontogeny_mod, ONLY: vont_alloc, vont_phi, vont_an, vont_lai
USE leaf_turnover_growth_mod, ONLY: ltg_alloc, ltg_sig, ltg_sum, ltg_wt
                                    ! MDK, 18/12/26


USE model_grid_mod, ONLY:                                                      &
  global_land_pts, grid_area_ij

USE ancil_info, ONLY:                                                          &
  land_pts, dim_cs1, dim_soil_n_pool, nsurft, nsoilt, dim_cslayer, nsoilt,     &
  nmasst

USE jules_surface_types_mod, ONLY:                                             &
  npft, ntype, ncpft

USE imogen_constants, ONLY:                                                    &
  n_olevs, nfarray

USE prognostics, ONLY:                                                         &
  l_broadcast_soilt

USE jules_irrig_mod, ONLY: frac_irrig_all_tiles, set_irrfrac_on_irrtiles

USE jules_snow_mod, ONLY:                                                      &
  nsmax

USE jules_soil_mod, ONLY:                                                      &
  sm_levels, ns_deep, l_tile_soil

USE jules_soil_biogeochem_mod, ONLY:                                           &
  dim_ch4layer

USE fire_mod, ONLY:                                                            &
  fire_prog

USE metstats_mod, ONLY:                                                        &
  metstats_prog

USE aero, ONLY:                                                                &
  co2_mmr

!Others
USE mpi, ONLY: mpi_real, mpi_logical, mpi_integer
USE jules_vars_mod, ONLY: mpi_local_comm

USE parallel_mod, ONLY:                                                        &
  master_task_id, is_master_task, scatter_land_field

USE file_mod, ONLY:                                                            &
  file_handle, file_read_var, file_close

USE dump_mod,         ONLY: ancil_dump_read
USE logging_mod,      ONLY: log_fatal

USE read_dump_shared_mod,     ONLY: read_dump_shared
USE read_dump_var_rivers_mod, ONLY: read_dump_var_rivers

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Description:
!   Check that the given file is a JULES dump compatible with the current
!   run, and read the given identifiers from it.
!   Note that the reading of the dump is done by the master task and the
!   results scattered to other tasks. This means that dumps written with
!   different amounts of tasks should be interchangable.
!
! Code Owner: Please refer to ModuleLeaders.txt
! This file belongs in TECHNICAL
!
! Code Description:
!   Language: Fortran 90.
!   This code is written to JULES coding standards v1.
!-----------------------------------------------------------------------------
! Argument types
CHARACTER(LEN=*) :: file_name  ! The dump file
CHARACTER(LEN=*) :: identifiers(:)  ! The model identifiers for the
                                    ! variables to define

! Work variables
TYPE(file_handle) :: FILE
  ! The opened file

INTEGER :: nvars
  ! The number of variables we are processing

INTEGER :: var_ids(SIZE(identifiers))
  ! The ids of the variables in the dump file

REAL :: frac_irrig_all_tiles_real
REAL :: set_irrfrac_irrtiles_real
REAL :: irrtiles_real(npft)
REAL :: nirrtile_real

! Real versions of integer valued variables
REAL :: nsnow_real(land_pts, nsurft)
REAL :: harvest_doy_real(land_pts, npft)
REAL :: years_since_harvest_real(land_pts, npft)
REAL, ALLOCATABLE :: seed_rain_real(:)
! The number of elements of the "seed_rain" array
INTEGER :: seed_rain_len

INTEGER :: i, j, m, n, s  ! Loop counters

REAL :: trif_asteps_r   ! TRIFFID timer from the dump
REAL :: phen_asteps_r   ! Phenology step count from the dump
                        !
                        ! MDK, 24/10/26
INTEGER :: ERROR  ! Variable to collect MPI errors - most MPI
                  ! implementations bail on error, so this is not checked.


! Arrays to hold global land points version of data read in master task
! before scattering
REAL, ALLOCATABLE :: global_data_1d(:)     ! Data with no vertical levels
REAL, ALLOCATABLE :: global_data_2d(:,:)   ! With one vertical level
REAL, ALLOCATABLE :: global_data_3d(:,:,:) ! With two "vertical" levels
                                             ! e.g. snow variables
REAL, ALLOCATABLE :: global_data_4d(:,:,:,:) ! With 3 "vertical" levels
INTEGER :: n_ring_dump
    ! Ring dimension of the 3D buffer: nsc_n_ring with the ring cohorts,
    ! otherwise 1.
    !
    ! MDK, 30/10/26

!-----------------------------------------------------------------------------

IF (ALLOCATED(progs_data%seed_rain)) THEN
  seed_rain_len = SIZE(progs_data%seed_rain)
ELSE
  seed_rain_len = 0
END IF

! Check that the given file is a dump compatible with the current
! run, and read the given identifiers from it.
CALL read_dump_shared(file_name, identifiers, nvars, FILE, var_ids)

!-----------------------------------------------------------------------------
! Set the requested variables from the file
!
! This is done by reading the value of the variable on global land points
! in the master task, then scattering it to the other tasks
!
! We assume that if the file passed all the checks on dimensions above, then
! it will be fine to fill variables here (i.e. we don't check the dimensions
! associated with the variables)
!-----------------------------------------------------------------------------
! Allocate the global data arrays
IF ( is_master_task() ) THEN
  ALLOCATE(global_data_1d(global_land_pts))
  ALLOCATE(global_data_2d(global_land_pts, MAX(npft, dim_cs1, sm_levels,       &
                                               nsurft, ntype, ns_deep,         &
                                               nsoilt, dim_ch4layer)))
  ! The ring cohorts' dimension only with them.
  !
  ! MDK, 30/10/26
  n_ring_dump = 1
  IF ( l_nsc_sapwood_rings ) n_ring_dump = nsc_n_ring
  ALLOCATE(global_data_3d(global_land_pts,                                     &
                          MAX(nsurft, dim_cslayer, nsoilt, npft),              &
                          MAX(nsmax, dim_cs1, sm_levels, nmasst, n_ring_dump)))
  ALLOCATE(global_data_4d(global_land_pts, nsoilt,                             &
                          MAX(nsurft, dim_cslayer),                            &
                          MAX(nsmax, dim_cs1)))
ELSE
  ALLOCATE(global_data_1d(1))
  ALLOCATE(global_data_2d(1,1))
  ALLOCATE(global_data_3d(1,1,1))
  ALLOCATE(global_data_4d(1,1,1,1))
END IF

DO i = 1,nvars

  !---------------------------------------------------------------------------
  ! In the master task, read the global data
  !---------------------------------------------------------------------------
  IF ( is_master_task() ) THEN
    SELECT CASE ( identifiers(i) )

      !----------------------------------------------------------------------
      ! If it is a land_pts array with no levels associated, read into the
      ! global_data_1d array.
      !----------------------------------------------------------------------
    CASE ( 'gs', 't_growth_gb', 'sthzw', 'zw', 'cv',                           &
           'frac_agr_prev', 'frac_past_prev',                                  &
           'frac_biocrop_prev',                                                &
           'wood_prod_fast', 'wood_prod_med', 'wood_prod_slow',                &
           'temp_max_00h_r', 'temp_ave_00h_r', 'prec_tot_00h_r',               &
           'prec_tot_12h_r', 'rhum_min_00h_r', 'dewp_ave_00h_r',               &
           'wind_ave_00h_r', 'temp_max_00h',   'temp_ave_00h',                 &
           'temp_ave_nday',                                                    &
           'temp_pnt_12h',   'prec_tot_00h',   'prec_tot_12h',                 &
           'rhum_min_00h',   'rhum_pnt_12h',   'dewp_ave_00h',                 &
           'wind_ave_00h',   'wind_pnt_12h',                                   &
           'fire_mcarthur_r_dr', 'fire_mcarthur_n_dr',                         &
           'fire_canadian_ffmc', 'fire_canadian_ffmc_mois',                    &
           'fire_canadian_dmc',  'fire_canadian_dc',                           &
           'fire_nesterov')
      CALL file_read_var(FILE, var_ids(i), global_data_1d)

      !----------------------------------------------------------------------
      ! If it is a variable with one or more levels,
      ! read the appropriate number of levels into global_data_2d/3d/4d.
      !----------------------------------------------------------------------
    CASE ( 'toppdm%sthzw_soilt', 'toppdm%zw_soilt' )
      CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:nsoilt))

    CASE ( 'canht', 'lai', 'years_since_harvest' , 'f_nsc',                    &
           'kmax_impaired',                                                    &
           'psi_leaf_extreme', 'psi_root_extreme', 'ximpair_lock',             &
           'ximpair_kcap_leaf', 'ximpair_psi_stem', 'ximpair_area_w',          &
           'ximpair_repair_pend', 'nsc_store', 'nsc_npp_mean', 'nsc_npp_wt',   &
           'npp_acc', 'resp_w_acc', 'g_leaf_acc', 'g_leaf_phen_acc',           &
           'gpp_acc', 'hydmort_pref', 'hydmort_dead', 'hydmort_plc_peak',      &
           'nsc_npp_day',                                                      &
           'fvcmax_psi_state', 'cpl_gl_sun', 'cpl_gl_shd', 'cpl_gbw_sun',      &
           'cpl_gbw_shd', 'cpl_ra_ca',                                         &
           'nsc_turg_acc', 'nsc_t_run',                                        &
           'nsc_store_capacity', 'nsc_release_potential', 'nsc_resp',          &
           'nsc_season_factor_acc',                                            &
           'nsc_ft_mean', 'phen_nlow', 'phen_nhigh',                           &
           'nsc_wood_lost', 'nsc_sapwood', 'nsc_net_wood_growth',              &
           'nsc_sapwood_target', 'nsc_lai_peak', 'nsc_lai_peak_prev',          &
           'ximpair_ring_year', 'ximpair_ring_peak',                           &
               'ximpair_heartwood_rate_mean',                                  &
           'ximpair_earlywood_start_doy', 'nsc_earlywood_loan',                &
           'nsc_xylem_prod',                                                   &
           'phen_fbleaf', 'nsc_regrow_acc',                                    &
           'shed_f_psi', 'shed_nup', 'shed_psi_pd', 'shed_psi_md',             &
           'heat_dam', 'heat_live', 'phen_shed_debt',                          &
           'shed_cold_steps',                                                  &
           'phen_gdd', 'phen_bb_day', 'phen_dormant',                          &
           'phen_sen_s', 'phen_sen_day', 'phen_sen_phen0',                    &
           'store_w', 'store_c', 'store_w_xyl', 'store_q_frac',                &
           'store_q', 'store_e_prev',                                          &
           'shared_e_shd_prev', 'shared_amax_shd_prev',                        &
           't_leaf_sun_pft', 't_leaf_shd_pft',                                 &
           'vcmax_ont_phi', 'vcmax_ont_an', 'vcmax_ont_lai',                   &
           'leaf_turn_sig', 'leaf_turn_sum', 'leaf_turn_wt',                   &
           'leaf_trim_anet_sum', 'leaf_trim_time_leaf', 'leaf_trim_share',     &
           'leaf_trim_time', 'leaf_trim_anet_yr' )
      IF ( var_ids(i) > 0 ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:npft))
      ELSE
        ! TRIFFID store state not in a dump written without the store: start
        ! from the "not yet set" values (read_dump_shared warns).
        !
        ! MDK, 23/10/26
        SELECT CASE ( identifiers(i) )
        CASE ( 'nsc_store', 'nsc_t_run', 'nsc_ft_mean', 'nsc_sapwood',         &
               'nsc_lai_peak_prev', 'ximpair_ring_year',                       &
               'ximpair_heartwood_rate_mean',                                  &
               'fvcmax_psi_state', 'cpl_gl_sun', 'cpl_gl_shd',                 &
               'cpl_gbw_sun', 'cpl_gbw_shd', 'cpl_ra_ca',                      &
               'phen_bb_day', 'vcmax_ont_an', 'phen_sen_day',                  &
               'phen_sen_phen0' )
          ! sf_stom state: -1 = not yet set. vcmax_ont_an: no antecedent
          ! marginal photosynthesis yet. phen_sen_day, phen_sen_phen0: not
          ! committed.
          ! MDK, 08/12/26
          global_data_2d(:,1:npft) = -1.0
        ! Cold steps since the last phenology call: none.
        !
        ! MDK, 18/12/26
        CASE ( 'shed_cold_steps' )
          global_data_2d(:,1:npft) = 0.0
        ! Day the youngest ring's earlywood started: none yet.
        !
        ! MDK, 17/11/26
        CASE ( 'ximpair_earlywood_start_doy' )
          global_data_2d(:,1:npft) = earlywood_start_none
        ! Hydraulic mortality: not set (the damage at the first TRIFFID
        ! step).
        CASE ( 'hydmort_pref', 'hydmort_plc_peak' )
          global_data_2d(:,1:npft) = -1.0
        CASE ( 'nsc_turg_acc', 'nsc_season_factor_acc' )
          global_data_2d(:,1:npft) = -1.0e30
        ! The store's capacity at the last store step: not yet set, so no
        ! sink feedback until the first store step.
        !
        ! MDK, 01/11/26
        CASE ( 'nsc_store_capacity' )
          global_data_2d(:,1:npft) = -1.0
        CASE ( 'phen_fbleaf', 'ximpair_area_w', 'shed_f_psi',                  &
               'vcmax_ont_phi', 'leaf_trim_share' )
          ! vcmax_ont_phi: mature photosynthetic N. leaf_trim_share: the full
          ! canopy allowed.
          ! MDK, 19/12/26
          global_data_2d(:,1:npft) = 1.0
        ! Fuse: no value yet today.
        !
        ! MDK, 09/11/26
        CASE ( 'shed_psi_pd' )
          global_data_2d(:,1:npft) = -1.0e30
        CASE ( 'shed_psi_md' )
          global_data_2d(:,1:npft) = 1.0e30
        CASE ( 'store_w' )
          ! Capacitance store: not yet set (> 0), so it starts at the first
          ! step's psi (in balance with it).
          global_data_2d(:,1:npft) = 1.0
        CASE DEFAULT
          global_data_2d(:,1:npft) = 0.0
        END SELECT
      END IF

    CASE ( 'plantNumDensity' )
      CALL file_read_var(FILE, var_ids(i), global_data_3d(:,1:npft,1:nmasst))

    ! The sapwood's ring cohorts. A dump written without them (no ring
    ! dimension; read_dump_shared warns) starts them 'not yet set', so
    ! the first update or TRIFFID step sets them from the stem's loss.
    !
    ! MDK, 30/10/26
    CASE ( 'ximpair_ring_frac', 'ximpair_ring_loss',                           &
        'ximpair_ring_damaged_share',                                          &
           'ximpair_ring_loss_low', 'ximpair_ring_earlywood_c_frac' )
      IF ( var_ids(i) > 0 ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_3d(:,1:npft,1:nsc_n_ring))
      ELSE IF ( identifiers(i) == 'ximpair_ring_frac' .OR.                     &
                identifiers(i) == 'ximpair_ring_earlywood_c_frac' ) THEN
        global_data_3d(:,1:npft,1:nsc_n_ring) = -1.0
      ELSE IF ( identifiers(i) == 'ximpair_ring_damaged_share' ) THEN
        ! The rings' two parts: one part, as the old rings were.
        !
        ! MDK, 05/11/26
        global_data_3d(:,1:npft,1:nsc_n_ring) = 1.0
      ELSE
        global_data_3d(:,1:npft,1:nsc_n_ring) = 0.0
      END IF

    CASE ( 'cropdvi', 'croprootc', 'cropharvc', 'cropreservec',                &
           'croplai', 'cropcanht' )
      CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:ncpft))

    CASE ( 'sthuf', 't_soil', 'sthu_irr' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_2d(:,1:sm_levels))

    CASE ( 'smcl' )
      ! A dump without smcl: -1 = rebuild from sthuf (init_ic).
      !
      ! MDK, 17/10/26
      IF ( var_ids(i) > 0 ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_2d(:,1:sm_levels))
      ELSE
        global_data_2d(:,1:sm_levels) = -1.0
      END IF

    CASE ( 'sthu_exact', 'sthf_exact' )
      ! A dump without them: -1 = split smcl by freeze_soil (init_ic).
      !
      ! MDK, 18/12/26
      IF ( var_ids(i) > 0 ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_2d(:,1:sm_levels))
      ELSE
        global_data_2d(:,1:sm_levels) = -1.0
      END IF

    CASE ( 'sthuf_soilt', 't_soil_soilt', 'sthu_irr_soilt')
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_3d(:,1:nsoilt,1:sm_levels))

    CASE ( 'n_inorg' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_2d(:,1:dim_cslayer))

    CASE ( 'n_inorg_soilt' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_3d(:,1:nsoilt,1:dim_cslayer))

    CASE ( 'substr_ch4','mic_ch4','mic_act_ch4','acclim_ch4' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_2d(:,1:dim_ch4layer))

    CASE ( 'tsoil_deep' )
      CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:ns_deep))

    CASE ( 'canopy', 'nsnow', 'rgrain', 'rho_snow', 'snow_tile',               &
           'snow_depth', 'snow_grnd', 'tstar_tile', 'tsurf_elev_surft' )
      CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:nsurft))

    CASE ( 'rgrainl', 'snow_ds', 'snow_ice', 'snow_liq', 'tsnow' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_3d(:,1:nsurft,1:nsmax))

    CASE ( 'cs','ns', 'frac_c_label_pool' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_3d(:,1:dim_cslayer,1:dim_cs1))

    ! Dumps written without it: an empty sum.
    !
    ! MDK, 22/10/26
    CASE ( 'resp_s_acc' )
      IF ( var_ids(i) > 0 ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_3d(:,1:dim_cslayer,1:dim_cs1))
      ELSE
        global_data_3d(:,1:dim_cslayer,1:dim_cs1) = 0.0
      END IF

    CASE ( 'cs_soilt', 'ns_soilt', 'frac_c_label_pool_soilt' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_4d(:,1:nsoilt,1:dim_cslayer,1:dim_cs1))

    CASE ( 'n_soil' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_3d(:,1:dim_cslayer,1:dim_soil_n_pool))

    CASE ( 'n_soil_soilt' )
      CALL file_read_var(FILE, var_ids(i),                                     &
                         global_data_4d(:,1:nsoilt,1:dim_cslayer,              &
                                        1:dim_soil_n_pool))

      ! Cases for IMOGEN variables
      ! Each task runs its own version of IMOGEN - these variables are
      ! broadcast to all tasks below.
    CASE ( 'co2_ppmv' )
      CALL file_read_var(FILE, var_ids(i), imgn_vars%co2_ppmv)

    CASE ( 'co2_change_ppmv' )
      CALL file_read_var(FILE, var_ids(i), imgn_vars%co2_change_ppmv)

    CASE ( 'dtemp_o' )
      CALL file_read_var(FILE, var_ids(i), imgn_vars%dtemp_o)

    CASE ( 'fa_ocean' )
      CALL file_read_var(FILE, var_ids(i), imgn_vars%fa_ocean)

    CASE ( 'seed_rain' )
      IF (ALLOCATED(progs_data%seed_rain)) THEN
        ALLOCATE(seed_rain_real(seed_rain_len))
        CALL file_read_var(FILE, var_ids(i), seed_rain_real)
      ELSE
        CALL log_fatal("read_dump",                                            &
                       "seed_rain needs to be allocated before use")
      END IF


    CASE ( 'ch4_ppbv' )
      CALL file_read_var(FILE, var_ids(i), imgn_vars%ch4_ppbv)

      !----------------------------------------------------------------------
      ! Ancillary variables
      !----------------------------------------------------------------------

      ! latlon ancil namelist
    CASE ( 'grid_area' )
      IF ( ancil_dump_read%latlon ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_1d)
      END IF

      !Frac ancil namelist
    CASE ( 'frac' )
      IF ( ancil_dump_read%frac ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:ntype))
      END IF

      ! Vegetation properties ancil namelist
    CASE ( 't_home_gb' )
      IF ( ancil_dump_read%vegetation_props ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_1d)
      END IF

      !Soil properties ancil namelist
    CASE ( 'b      ', 'sathh  ', 'satcon ', 'sm_sat ', 'sm_crit',              &
           'sm_wilt', 'hcap   ', 'hcon   ' )
      IF ( ancil_dump_read%soil_props ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_2d(:,1:sm_levels))
      END IF

    CASE ( 'b_soilt', 'sathh_soilt', 'satcon_soilt', 'sm_sat_soilt',           &
           'sm_crit_soilt', 'sm_wilt_soilt', 'hcap_soilt', 'hcon_soilt' )
      IF ( ancil_dump_read%soil_props ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_3d(:,1:nsoilt,1:sm_levels))
      END IF

    CASE ( 'albsoil' )
      IF ( ancil_dump_read%soil_props ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_1d)
      END IF

    CASE ( 'albsoil_soilt' )
      IF ( ancil_dump_read%soil_props ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:nsoilt))
      END IF

    CASE ( 'clay', 'soil_ph' )
      IF ( ancil_dump_read%soil_props ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_2d(:,1:dim_cslayer))
      END IF

    CASE ( 'clay_soilt', 'soil_ph_soilt' )
      IF ( ancil_dump_read%soil_props ) THEN
        CALL file_read_var(FILE, var_ids(i),                                   &
                           global_data_3d(:,1:nsoilt,1:dim_cslayer))
      END IF

      !Topmodel ancil namelist
    CASE ( 'fexp   ', 'ti_mean', 'ti_sig ' )
      IF ( ancil_dump_read%top ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_1d)
      END IF

    CASE ( 'toppdm%fexp_soilt', 'toppdm%ti_mean_soilt', 'toppdm%ti_sig_soilt' )
      IF ( ancil_dump_read%top ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:nsoilt))
      END IF

      !Agric ancil namelist
    CASE ( 'frac_agr', 'frac_past', 'frac_biocrop' )
      IF ( ancil_dump_read%agric ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_1d)
      END IF

      !Crop props ancillaries namelist
    CASE ( 'cropsowdate', 'cropttveg  ', 'cropttrep  ','croplatestharvdate')
      IF ( ancil_dump_read%crop_props ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:ncpft))
      END IF

    CASE ( 'harvest_doy' )
      IF ( ancil_dump_read%biocrop ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_2d(:,1:npft))
      END IF

      !Irrigation ancillaries namelist
    CASE ( 'frac_irrig', 'irrfrac_irrtiles' )
      IF ( ancil_dump_read%irrig ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_1d)
      END IF

    CASE ( 'frac_irr_all_tiles' )
      IF ( ancil_dump_read%irrig ) THEN
        CALL file_read_var(FILE, var_ids(i), frac_irrig_all_tiles_real)
      END IF

    CASE ( 'irrtiles' )
      IF ( ancil_dump_read%irrig ) THEN
        CALL file_read_var(FILE, var_ids(i), irrtiles_real)
      END IF

    CASE ( 'nirrtile' )
      IF ( ancil_dump_read%irrig ) THEN
        CALL file_read_var(FILE, var_ids(i), nirrtile_real)
      END IF

    CASE ( 'set_irrfrac_on_irrtiles' )
      IF ( ancil_dump_read%irrig ) THEN
        CALL file_read_var(FILE, var_ids(i), set_irrfrac_irrtiles_real)
      END IF

      ! Water resources properties ancil namelist
    CASE ( 'conv_loss_frac', 'sfc_water_frac' )
      IF ( ancil_dump_read%water_resources_props ) THEN
        CALL file_read_var(FILE, var_ids(i), global_data_1d)
      END IF

      ! TRIFFID's period timer.
      !
      ! MDK, 22/10/26
    CASE ( 'trif_asteps' )
      ! < 0: not in the dump, so the timer keeps its start-of-run value.
      trif_asteps_r = -1.0
      IF ( var_ids(i) > 0 ) CALL file_read_var(FILE, var_ids(i), trif_asteps_r)

      ! The phenology step count, as trif_asteps.
      !
      ! MDK, 24/10/26
    CASE ( 'phen_asteps' )
      phen_asteps_r = -1.0
      IF ( var_ids(i) > 0 ) CALL file_read_var(FILE, var_ids(i), phen_asteps_r)

      !CO2 ancil namelist
    CASE ( 'co2_mmr' )
      IF ( ancil_dump_read%co2 ) THEN
        CALL file_read_var(FILE, var_ids(i), co2_mmr)
      END IF

    CASE DEFAULT
      ! Cases for river routing variables plus log fatal for unknown identifier
      CALL read_dump_var_rivers( identifiers(i), FILE, var_ids(i) )
    END SELECT
  END IF  ! MASTER TASK

  !---------------------------------------------------------------------------
  ! Now scatter the variables into their final destinations.
  ! Note that scatter_land_field can only scatter one land_pts array at a time
  ! so to scatter variables with multiple levels we must loop
  !---------------------------------------------------------------------------
  SELECT CASE ( identifiers(i) )
  CASE ( 'gs' )
    CALL scatter_land_field(global_data_1d, progs%gs_gb)

  CASE ( 't_growth_gb' )
    CALL scatter_land_field(global_data_1d, progs%t_growth_gb)

  CASE ( 'sthzw' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO m = 1, nsoilt
        CALL scatter_land_field(global_data_1d, toppdm%sthzw_soilt(:,m))
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      CALL scatter_land_field(global_data_1d, toppdm%sthzw_soilt(:,1))
    END IF

  CASE ( 'toppdm%sthzw_soilt' )
    DO m = 1, nsoilt
      CALL scatter_land_field(global_data_2d(:,m), toppdm%sthzw_soilt(:,m))
    END DO

  CASE ( 'zw' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO m = 1, nsoilt
        CALL scatter_land_field(global_data_1d, toppdm%zw_soilt(:,m))
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      CALL scatter_land_field(global_data_1d, toppdm%zw_soilt(:,1))
    END IF

  CASE ( 'toppdm%zw_soilt' )
    DO m = 1,nsoilt
      CALL scatter_land_field(global_data_2d(:,m), toppdm%zw_soilt(:,m))
    END DO

  CASE ( 'cv' )
    CALL scatter_land_field(global_data_1d, trifctltype%cv_gb)

  CASE ( 'frac_agr_prev' )
    CALL scatter_land_field(global_data_1d, progs%frac_agr_prev_gb)

  CASE ( 'frac_past_prev' )
    CALL scatter_land_field(global_data_1d, progs%frac_past_prev_gb)

  CASE ( 'frac_biocrop_prev' )
    CALL scatter_land_field(global_data_1d, progs%frac_biocrop_prev_gb)

  CASE ( 'wood_prod_fast' )
    CALL scatter_land_field(global_data_1d, progs%wood_prod_fast_gb)

  CASE ( 'wood_prod_med' )
    CALL scatter_land_field(global_data_1d, progs%wood_prod_med_gb)

  CASE ( 'wood_prod_slow' )
    CALL scatter_land_field(global_data_1d, progs%wood_prod_slow_gb)

  CASE ( 'n_inorg' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO m = 1, nsoilt
        DO n = 1,dim_cslayer
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  progs%n_inorg_soilt_lyrs(:,m,n))
        END DO
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      DO n = 1,dim_cslayer
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                progs%n_inorg_soilt_lyrs(:,1,n))
      END DO
    END IF

  CASE ( 'n_inorg_soilt' )
    DO m = 1, nsoilt
      DO n = 1,dim_cslayer
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                progs%n_inorg_soilt_lyrs(:,m,n))
      END DO
    END DO

  CASE ( 'substr_ch4' )
    DO n = 1,dim_ch4layer
      CALL scatter_land_field(global_data_2d(:,n), progs%substr_ch4(:,n))
    END DO

  CASE ( 'mic_ch4' )
    DO n = 1,dim_ch4layer
      CALL scatter_land_field(global_data_2d(:,n), progs%mic_ch4(:,n))
    END DO

  CASE ( 'mic_act_ch4' )
    DO n = 1,dim_ch4layer
      CALL scatter_land_field(global_data_2d(:,n), progs%mic_act_ch4(:,n))
    END DO

  CASE ( 'acclim_ch4' )
    DO n = 1,dim_ch4layer
      CALL scatter_land_field(global_data_2d(:,n), progs%acclim_ch4(:,n))
    END DO

  CASE ( 'canht' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), progs%canht_pft(:,n))
    END DO

  CASE ( 'lai' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), progs%lai_pft(:,n))
    END DO

  CASE ( 'f_nsc' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), progs%f_nsc_pft(:,n))
    END DO

  CASE ( 'kmax_impaired' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), psparms%kmax_impaired_pft(:,n))
    END DO

  CASE ( 'psi_leaf_extreme' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), psparms%psi_leaf_extreme_pft(:,n))
    END DO

  CASE ( 'psi_root_extreme' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), psparms%psi_root_extreme_pft(:,n))
    END DO

  CASE ( 'ximpair_lock' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ximpair_lock(:,n))
    END DO

  CASE ( 'ximpair_kcap_leaf' )
    CALL ximpair_seg_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ximpair_kcap_leaf(:,n))
    END DO

  ! MDK, 25/10/26
  CASE ( 'ximpair_psi_stem' )
    CALL ximpair_seg_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ximpair_psi_stem(:,n))
    END DO

  CASE ( 'ximpair_area_w' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ximpair_area_w(:,n))
    END DO

  ! MDK, 17/10/26
  CASE ( 'ximpair_repair_pend' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ximpair_repair_pend(:,n))
    END DO

  CASE ( 'nsc_npp_day' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_npp_day(:,n))
    END DO

  CASE ( 'nsc_turg_acc' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_turg_acc(:,n))
    END DO

  CASE ( 'nsc_t_run' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_t_run(:,n))
    END DO

  ! The store's capacity and release for growth at the last store step (sink
  ! feedback) and its overflow respiration.
  !
  ! MDK, 01/11/26
  CASE ( 'nsc_store_capacity' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_cmax_pft(:,n))
    END DO

  CASE ( 'nsc_release_potential' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_wpot_pft(:,n))
    END DO

  CASE ( 'nsc_resp' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_resp_pft(:,n))
    END DO

  CASE ( 'nsc_season_factor_acc' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_season_factor_acc(:,n))
    END DO

  ! sf_stom state (sf_stom_state_mod).
  !
  ! MDK, 22/10/26
  CASE ( 'fvcmax_psi_state' )
    CALL sf_stom_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), f_vcmax_psi_state(:,n))
    END DO
  ! Plant capacitance store (plant_water_store_mod).
  !
  ! MDK, 05/11/26
  CASE ( 'store_w' )
    CALL store_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), store_w(:,n))
    END DO
  CASE ( 'store_c' )
    CALL store_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), store_c(:,n))
    END DO
  ! Water in the stem's conduits (l_ximpair_cav_water).
  !
  ! MDK, 12/11/26
  CASE ( 'store_w_xyl' )
    CALL store_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), store_w_xyl(:,n))
    END DO
  ! The water to exchange with the soil after a change of fractions.
  !
  ! MDK, 11/12/26
  CASE ( 'store_q_frac' )
    CALL store_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), store_q_frac(:,n))
    END DO
  ! The store's flow and the canopy transpiration of the last timestep,
  ! the next step's first guess.
  !
  ! MDK, 04/11/26
  CASE ( 'store_q' )
    CALL store_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), store_q(:,n))
    END DO
  CASE ( 'store_e_prev' )
    IF ( .NOT. ALLOCATED(store_e_prev) ) THEN
      ALLOCATE( store_e_prev(land_pts, npft) )
      store_e_prev(:,:) = 0.0
    END IF
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), store_e_prev(:,n))
    END DO
  ! The shaded leaves' transpiration and A of the last timestep, the
  ! shared root and stem's first guess.
  !
  ! MDK, 04/11/26
  CASE ( 'shared_e_shd_prev' )
    IF ( .NOT. ALLOCATED(shared_e_shd_prev) ) THEN
      ALLOCATE( shared_e_shd_prev(land_pts, npft) )
      ALLOCATE( shared_amax_shd_prev(land_pts, npft) )
      shared_e_shd_prev(:,:) = 0.0
      shared_amax_shd_prev(:,:) = 0.0
    END IF
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), shared_e_shd_prev(:,n))
    END DO
  CASE ( 'shared_amax_shd_prev' )
    IF ( .NOT. ALLOCATED(shared_e_shd_prev) ) THEN
      ALLOCATE( shared_e_shd_prev(land_pts, npft) )
      ALLOCATE( shared_amax_shd_prev(land_pts, npft) )
      shared_e_shd_prev(:,:) = 0.0
      shared_amax_shd_prev(:,:) = 0.0
    END IF
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), shared_amax_shd_prev(:,n))
    END DO
  ! Leaf temperatures of the last timestep (l_leaf_temp).
  !
  ! MDK, 24/10/26
  CASE ( 't_leaf_sun_pft' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), psparms%t_leaf_sun_pft(:,n))
    END DO
  CASE ( 't_leaf_shd_pft' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), psparms%t_leaf_shd_pft(:,n))
    END DO
  CASE ( 'cpl_gl_sun' )
    CALL sf_stom_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), cpl_state(:,n,1))
    END DO
  CASE ( 'cpl_gl_shd' )
    CALL sf_stom_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), cpl_state(:,n,2))
    END DO
  CASE ( 'cpl_gbw_sun' )
    CALL sf_stom_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), cpl_state(:,n,3))
    END DO
  CASE ( 'cpl_gbw_shd' )
    CALL sf_stom_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), cpl_state(:,n,4))
    END DO
  CASE ( 'cpl_ra_ca' )
    CALL sf_stom_state_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), cpl_state(:,n,5))
    END DO

  CASE ( 'nsc_ft_mean' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_ft_mean(:,n))
    END DO

  ! MDK, 30/10/26
  CASE ( 'nsc_wood_lost' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_wood_lost(:,n))
    END DO

  CASE ( 'nsc_net_wood_growth' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_net_wood_growth(:,n))
    END DO

  ! MDK, 09/11/26
  CASE ( 'nsc_xylem_prod' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_xylem_prod_pft(:,n))
    END DO

  CASE ( 'nsc_sapwood' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_sapwood(:,n))
    END DO

  ! The pipe-model target: the target sapwood and the peak LAI of this
  ! and last ring year; the sapwood's ring cohorts' growth year.
  !
  ! MDK, 31/10/26
  CASE ( 'nsc_sapwood_target' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_sapwood_target(:,n))
    END DO

  CASE ( 'nsc_lai_peak' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_lai_peak(:,n))
    END DO

  CASE ( 'nsc_lai_peak_prev' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_lai_peak_prev(:,n))
    END DO

  CASE ( 'ximpair_ring_year' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ximpair_ring_year(:,n))
    END DO

  ! MDK, 04/11/26
  CASE ( 'ximpair_ring_peak' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ximpair_ring_peak(:,n))
    END DO
  CASE ( 'ximpair_heartwood_rate_mean' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n),                             &
          ximpair_heartwood_rate_mean(:,n))
    END DO

  CASE ( 'phen_nlow' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_nlow(:,n))
    END DO

  CASE ( 'phen_nhigh' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_nhigh(:,n))
    END DO

  CASE ( 'phen_fbleaf' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_fbleaf(:,n))
    END DO

  ! MDK, 09/11/26
  CASE ( 'shed_f_psi' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), shed_f_psi(:,n))
    END DO

  CASE ( 'shed_nup' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), shed_nup(:,n))
    END DO

  CASE ( 'shed_psi_pd' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), shed_psi_pd(:,n))
    END DO

  CASE ( 'shed_psi_md' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), shed_psi_md(:,n))
    END DO

  CASE ( 'heat_dam' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), heat_dam_pft(:,n))
    END DO

  CASE ( 'heat_live' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), heat_live(:,n))
    END DO

  ! MDK, 19/12/26
  CASE ( 'leaf_trim_anet_sum' )
    CALL leaf_trim_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trim_anet_sum(:,n))
    END DO

  CASE ( 'leaf_trim_time_leaf' )
    CALL leaf_trim_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trim_time_leaf(:,n))
    END DO

  CASE ( 'leaf_trim_share' )
    CALL leaf_trim_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trim_share(:,n))
    END DO

  CASE ( 'leaf_trim_time' )
    CALL leaf_trim_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trim_time(:,n))
    END DO

  CASE ( 'leaf_trim_anet_yr' )
    CALL leaf_trim_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trim_anet_yr(:,n))
    END DO

  CASE ( 'phen_shed_debt' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_shed_debt(:,n))
    END DO

  ! MDK, 18/12/26
  CASE ( 'shed_cold_steps' )
    CALL leaf_shed_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), shed_cold_steps(:,n))
    END DO

  ! MDK, 20/10/26
  CASE ( 'phen_gdd' )
    CALL phen_bb_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_gdd(:,n))
    END DO

  CASE ( 'phen_bb_day' )
    CALL phen_bb_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_bb_day(:,n))
    END DO

  CASE ( 'phen_dormant' )
    CALL phen_bb_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_dormant(:,n))
    END DO

  ! One-way senescence: the senescence sum, the commitment day and the
  ! canopy fraction at commitment.
  !
  ! MDK, 07/12/26
  CASE ( 'phen_sen_s' )
    CALL phen_bb_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_sen_s(:,n))
    END DO

  CASE ( 'phen_sen_day' )
    CALL phen_bb_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_sen_day(:,n))
    END DO

  CASE ( 'phen_sen_phen0' )
    CALL phen_bb_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), phen_sen_phen0(:,n))
    END DO

  ! The store's earlywood loan.
  !
  ! MDK, 17/11/26
  CASE ( 'nsc_earlywood_loan' )
    CALL triffid_nsc_alloc( land_pts )

    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_earlywood_loan(:,n))
    END DO

  CASE ( 'nsc_regrow_acc' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_regrow_acc(:,n))
    END DO

  CASE ( 'nsc_store' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_pft(:,n))
    END DO

  CASE ( 'nsc_npp_mean' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_npp_mean(:,n))
    END DO

  ! MDK, 21/10/26
  CASE ( 'hydmort_pref' )
    CALL hydmort_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), hydmort_pref(:,n))
    END DO

  CASE ( 'hydmort_dead' )
    CALL hydmort_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), hydmort_dead_pft(:,n))
    END DO

  CASE ( 'hydmort_plc_peak' )
    CALL hydmort_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), hydmort_plc_peak(:,n))
    END DO

  CASE ( 'nsc_npp_wt' )
    CALL triffid_nsc_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), nsc_npp_wt(:,n))
    END DO

  CASE ( 'plantNumDensity' )
    DO n = 1,npft
      DO m = 1,nmasst
        CALL scatter_land_field(global_data_3d(:,n,m),                         &
                                progs%plantNumDensity(:,n,m))
      END DO
    END DO

  ! The sapwood's ring cohorts.
  !
  ! MDK, 30/10/26
  CASE ( 'ximpair_ring_frac' )
    CALL ximpair_memory_alloc( land_pts )

    DO n = 1,npft
      DO m = 1,nsc_n_ring
        CALL scatter_land_field(global_data_3d(:,n,m),                         &
                                ximpair_ring_frac(:,n,m))
      END DO
    END DO

  CASE ( 'ximpair_ring_loss' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      DO m = 1,nsc_n_ring
        CALL scatter_land_field(global_data_3d(:,n,m),                         &
                                ximpair_ring_loss(:,n,m))
      END DO
    END DO

  ! The rings' two parts.
  !
  ! MDK, 05/11/26
  CASE ( 'ximpair_ring_damaged_share' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      DO m = 1,nsc_n_ring
        CALL scatter_land_field(global_data_3d(:,n,m),                         &
                                ximpair_ring_damaged_share(:,n,m))
      END DO
    END DO

  CASE ( 'ximpair_ring_loss_low' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      DO m = 1,nsc_n_ring
        CALL scatter_land_field(global_data_3d(:,n,m),                         &
                                ximpair_ring_loss_low(:,n,m))
      END DO
    END DO

  ! The rings' earlywood.
  !
  ! MDK, 17/11/26
  CASE ( 'ximpair_earlywood_start_doy' )
    CALL ximpair_memory_alloc( land_pts )

    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n),                             &
                              ximpair_earlywood_start_doy(:,n))
    END DO

  CASE ( 'ximpair_ring_earlywood_c_frac' )
    CALL ximpair_memory_alloc( land_pts )
    DO n = 1,npft
      DO m = 1,nsc_n_ring
        CALL scatter_land_field(global_data_3d(:,n,m),                         &
                                ximpair_ring_earlywood_c_frac(:,n,m))
      END DO
    END DO

  CASE ( 'vcmax_ont_phi' )
    CALL vont_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), vont_phi(:,n))
    END DO

  CASE ( 'vcmax_ont_an' )
    CALL vont_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), vont_an(:,n))
    END DO

  CASE ( 'vcmax_ont_lai' )
    CALL vont_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), vont_lai(:,n))
    END DO

  ! Leaf turnover in proportion to growth.
  ! MDK, 18/12/26
  CASE ( 'leaf_turn_sig' )
    CALL ltg_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ltg_sig(:,n))
    END DO

  CASE ( 'leaf_turn_sum' )
    CALL ltg_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ltg_sum(:,n))
    END DO

  CASE ( 'leaf_turn_wt' )
    CALL ltg_alloc( land_pts )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), ltg_wt(:,n))
    END DO

  CASE ( 'years_since_harvest' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n),                             &
                              years_since_harvest_real(:,n))
    END DO
    progs%years_since_harvest(:,:) = NINT(years_since_harvest_real(:,:))

  CASE ( 'cropdvi' )
    DO n = 1,ncpft
      CALL scatter_land_field(global_data_2d(:,n), crop_vars%dvi_cpft(:,n))
    END DO

  CASE ( 'croprootc' )
    DO n = 1,ncpft
      CALL scatter_land_field(global_data_2d(:,n), crop_vars%rootc_cpft(:,n))
    END DO

  CASE ( 'cropharvc' )
    DO n = 1,ncpft
      CALL scatter_land_field(global_data_2d(:,n), crop_vars%harvc_cpft(:,n))
    END DO

  CASE ( 'cropreservec' )
    DO n = 1,ncpft
      CALL scatter_land_field(global_data_2d(:,n), crop_vars%reservec_cpft(:,n))
    END DO

  CASE ( 'croplai' )
    DO n = 1,ncpft
      CALL scatter_land_field(global_data_2d(:,n), crop_vars%croplai_cpft(:,n))
    END DO

  CASE ( 'cropcanht' )
    DO n = 1,ncpft
      CALL scatter_land_field(global_data_2d(:,n), crop_vars%cropcanht_cpft(:,n))
    END DO

  CASE ( 'cs' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO s = 1,nsoilt !using s rather than m as usual
        DO n = 1,dim_cs1
          DO m = 1,dim_cslayer
            CALL scatter_land_field(global_data_3d(:,m,n),                     &
                                    progs%cs_pool_soilt(:,s,m,n))
          END DO
        END DO
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      DO n = 1,dim_cs1
        DO m = 1,dim_cslayer
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  progs%cs_pool_soilt(:,1,m,n))
        END DO
      END DO
    END IF

  CASE ( 'frac_c_label_pool' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO s = 1,nsoilt !using s rather than m as usual
        DO n = 1,dim_cs1
          DO m = 1,dim_cslayer
            CALL scatter_land_field(global_data_3d(:,m,n),                     &
                                    progs%frac_c_label_pool_soilt(:,s,m,n))
          END DO
        END DO
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      DO n = 1,dim_cs1
        DO m = 1,dim_cslayer
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  progs%frac_c_label_pool_soilt(:,1,m,n))
        END DO
      END DO
    END IF

  CASE ( 'cs_soilt' )
    DO s = 1,nsoilt !using s rather than m as usual
      DO n = 1,dim_cs1
        DO m = 1,dim_cslayer
          CALL scatter_land_field(global_data_4d(:,s,m,n),                     &
                                  progs%cs_pool_soilt(:,s,m,n))
        END DO
      END DO
    END DO

  CASE ( 'frac_c_label_pool_soilt' )
    DO s = 1,nsoilt !using s rather than m as usual
      DO n = 1,dim_cs1
        DO m = 1,dim_cslayer
          CALL scatter_land_field(global_data_4d(:,s,m,n),                     &
                                  progs%frac_c_label_pool_soilt(:,s,m,n))
        END DO
      END DO
    END DO

  CASE ( 'ns' )
    DO n = 1,dim_cs1
      DO m = 1,dim_cslayer
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                progs%ns_pool_gb(:,m,n))
      END DO
    END DO

  CASE ( 'sthuf' )
    ! sthuf is held in sthu until it is processed
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  jules_vars%sthuf_soilt(:,m,n))
        END DO
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      DO n = 1,sm_levels
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                jules_vars%sthuf_soilt(:,1,n))
      END DO
    END IF

  CASE ( 'sthuf_soilt' )
    ! sthuf is held in sthu until it is processed
    DO m = 1,nsoilt
      DO n = 1,sm_levels
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                jules_vars%sthuf_soilt(:,m,n))
      END DO
    END DO

  ! MDK, 17/10/26
  CASE ( 'smcl' )
    DO n = 1,sm_levels
      CALL scatter_land_field(global_data_2d(:,n), progs%smcl_soilt(:,1,n))
    END DO

  ! The unfrozen and frozen soil water as the run held them, so a restart
  ! does not split smcl again by freeze_soil.
  !
  ! MDK, 18/12/26
  CASE ( 'sthu_exact' )
    DO n = 1,sm_levels
      CALL scatter_land_field(global_data_2d(:,n), psparms%sthu_soilt(:,1,n))
    END DO

  CASE ( 'sthf_exact' )
    DO n = 1,sm_levels
      CALL scatter_land_field(global_data_2d(:,n), psparms%sthf_soilt(:,1,n))
    END DO

  CASE ( 't_soil' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  progs%t_soil_soilt(:,m,n))
        END DO
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      DO n = 1,sm_levels
        CALL scatter_land_field(global_data_2d(:,n), progs%t_soil_soilt(:,1,n))
      END DO
    END IF

  CASE ( 't_soil_soilt' )
    DO m = 1,nsoilt
      DO n = 1,sm_levels
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                progs%t_soil_soilt(:,m,n))
      END DO
    END DO

  CASE ( 'tsoil_deep' )
    DO n = 1,ns_deep
      CALL scatter_land_field(global_data_2d(:,n), progs%tsoil_deep_gb(:,n))
    END DO

  CASE ( 'sthu_irr' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  crop_vars%sthu_irr_soilt(:,m,n))
        END DO
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      DO n = 1,sm_levels
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                crop_vars%sthu_irr_soilt(:,1,n))
      END DO
    END IF

  CASE ( 'sthu_irr_soilt' )
    DO m = 1,nsoilt
      DO n = 1,sm_levels
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                crop_vars%sthu_irr_soilt(:,m,n))
      END DO
    END DO

  CASE ( 'canopy' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n), progs%canopy_surft(:,n))
    END DO

  CASE ( 'nsnow' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n), nsnow_real(:,n))
    END DO
    progs%nsnow_surft(:,:) = NINT(nsnow_real(:,:))

  CASE ( 'rgrain' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n), progs%rgrain_surft(:,n))
    END DO

  CASE ( 'rho_snow' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n),                             &
                              progs%rho_snow_grnd_surft(:,n))
    END DO

  CASE ( 'snow_tile' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n), progs%snow_surft(:,n))
    END DO

  CASE ( 'snow_depth' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n),                             &
                              progs%snowdepth_surft(:,n))
    END DO

  CASE ( 'snow_grnd' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n), progs%snow_grnd_surft(:,n))
    END DO

  CASE ( 'tstar_tile' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n), progs%tstar_surft(:,n))
    END DO

  CASE ( 'tsurf_elev_surft' )
    DO n = 1,nsurft
      CALL scatter_land_field(global_data_2d(:,n),                             &
                              progs%tsurf_elev_surft(:,n))
    END DO

  CASE ( 'rgrainl' )
    DO n = 1,nsmax
      DO m = 1,nsurft
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                progs%rgrainl_surft(:,m,n))
      END DO
    END DO

  CASE ( 'snow_ds' )
    DO n = 1,nsmax
      DO m = 1,nsurft
        CALL scatter_land_field(global_data_3d(:,m,n), progs%ds_surft(:,m,n))
      END DO
    END DO

  CASE ( 'snow_ice' )
    DO n = 1,nsmax
      DO m = 1,nsurft
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                progs%sice_surft(:,m,n))
      END DO
    END DO


  CASE ( 'snow_liq' )
    DO n = 1,nsmax
      DO m = 1,nsurft
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                progs%sliq_surft(:,m,n))
      END DO
    END DO


  CASE ( 'tsnow' )
    DO n = 1,nsmax
      DO m = 1,nsurft
        CALL scatter_land_field(global_data_3d(:,m,n),                         &
                                progs%tsnow_surft(:,m,n))
      END DO
    END DO

    ! Fire and metstats
  CASE ( 'temp_max_00h_r' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%temp_max_00h%run)

  CASE ( 'temp_ave_00h_r' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%temp_ave_00h%run)

  CASE ( 'prec_tot_00h_r' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%prec_tot_00h%run)

  CASE ( 'prec_tot_12h_r' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%prec_tot_12h%run)

  CASE ( 'rhum_min_00h_r' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%rhum_min_00h%run)

  CASE ( 'dewp_ave_00h_r' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%dewp_ave_00h%run)

  CASE ( 'wind_ave_00h_r' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%wind_ave_00h%run)

  CASE ( 'temp_max_00h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%temp_max_00h%fin)

  CASE ( 'temp_ave_00h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%temp_ave_00h%fin)

  CASE ( 'temp_ave_nday' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%temp_ave_nday%fin)

  CASE ( 'temp_pnt_12h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%temp_pnt_12h%fin)

  CASE ( 'prec_tot_00h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%prec_tot_00h%fin)

  CASE ( 'prec_tot_12h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%prec_tot_12h%fin)

  CASE ( 'rhum_min_00h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%rhum_min_00h%fin)

  CASE ( 'rhum_pnt_12h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%rhum_pnt_12h%fin)

  CASE ( 'dewp_ave_00h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%dewp_ave_00h%fin)

  CASE ( 'wind_ave_00h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%wind_ave_00h%fin)

  CASE ( 'wind_pnt_12h' )
    CALL scatter_land_field(global_data_1d,                                    &
                            metstats_prog(:)%wind_pnt_12h%fin)

    ! Fire module variables- land points only
  CASE ( 'fire_mcarthur_r_dr' )
    CALL scatter_land_field(global_data_1d, fire_prog(:)%mcarthur%r_dr)

  CASE ( 'fire_mcarthur_n_dr' )
    CALL scatter_land_field(global_data_1d, fire_prog(:)%mcarthur%n_dr)

  CASE ( 'fire_canadian_ffmc' )
    CALL scatter_land_field(global_data_1d, fire_prog(:)%canadian%ffmc)

  CASE ( 'fire_canadian_ffmc_mois' )
    CALL scatter_land_field(global_data_1d,                                    &
                            fire_prog(:)%canadian%ffmc_mois)

  CASE ( 'fire_canadian_dmc' )
    CALL scatter_land_field(global_data_1d, fire_prog(:)%canadian%dmc)

  CASE ( 'fire_canadian_dc' )
    CALL scatter_land_field(global_data_1d, fire_prog(:)%canadian%dc)

  CASE ( 'fire_nesterov' )
    CALL scatter_land_field(global_data_1d, fire_prog(:)%nesterov%findex)

    ! ECOSSE variables.
  CASE ( 'n_soil' )
    IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
      DO s = 1,nsoilt !using s rather than m as usual
        DO n = 1,dim_soil_n_pool
          DO m = 1,dim_cslayer
            CALL scatter_land_field(global_data_3d(:,m,n),                     &
                                    soilecosse%n_soil_pool_soilt(:,s,m,n))
          END DO
        END DO
      END DO
    ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
      DO n = 1,dim_soil_n_pool
        DO m = 1,dim_cslayer
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  soilecosse%n_soil_pool_soilt(:,1,m,n))
        END DO
      END DO
    END IF

  CASE ( 'n_soil_soilt' )
    DO s = 1,nsoilt !using s rather than m as usual
      DO n = 1,dim_soil_n_pool
        DO m = 1,dim_cslayer
          CALL scatter_land_field(global_data_4d(:,s,m,n),                     &
                                  soilecosse%n_soil_pool_soilt(:,s,m,n))
        END DO
      END DO
    END DO

    ! IMOGEN variables are just broadcast to all tasks
  CASE ( 'co2_ppmv' )
    CALL mpi_bcast(imgn_vars%co2_ppmv, 1, mpi_real,                            &
                   master_task_id, mpi_local_comm, ERROR)

  CASE ( 'co2_change_ppmv' )
    CALL mpi_bcast(imgn_vars%co2_change_ppmv, 1, mpi_real,                     &
                   master_task_id, mpi_local_comm, ERROR)

  CASE ( 'dtemp_o' )
    CALL mpi_bcast(imgn_vars%dtemp_o, n_olevs, mpi_real,                       &
                   master_task_id, mpi_local_comm, ERROR)

  CASE ( 'fa_ocean' )
    CALL mpi_bcast(imgn_vars%fa_ocean, nfarray, mpi_real,                      &
                   master_task_id, mpi_local_comm, ERROR)

  CASE ( 'seed_rain' )
    IF (ALLOCATED(progs_data%seed_rain)) THEN
      ! The _real version should be allocated on the "master" task but not
      ! the other tasks.
      IF ( .NOT. ALLOCATED(seed_rain_real)) THEN
        ALLOCATE(seed_rain_real(seed_rain_len))
      END IF
      ! The "master" task has read the field into seed_rain_real
      CALL mpi_bcast(seed_rain_real, seed_rain_len, mpi_real,                  &
                     master_task_id, mpi_local_comm, ERROR)
      progs_data%seed_rain(:) = NINT(seed_rain_real(:))
      DEALLOCATE(seed_rain_real)
    ELSE
      CALL log_fatal("read_dump",                                              &
          "Tried to read seed_rain but internal array was not allocated")
    END IF
  CASE ( 'ch4_ppbv' )
    CALL mpi_bcast(imgn_vars%ch4_ppbv, 1, mpi_real,                            &
                   master_task_id, mpi_local_comm, ERROR)

    ! River routing variables
  CASE ( 'flood_flow', 'flood_flow_prev', 'flood_storage',                     &
         'flood_storage_prev', 'rfm_bflowin_rp', 'rfm_flowin_rp',              &
         'rfm_substore_rp', 'rfm_surfstore_rp', 'river_channel_storage',       &
         'river_channel_flow', 'river_depth_prev', 'river_flow_prev',          &
         'rivers_outflow_rp', 'rivers_sto_rp', 'inland_outflow_rp' )
    ! nothing to do

    !-------------------------------------------------------------------------
    ! Ancillary variables
    !-------------------------------------------------------------------------

    ! latlon ancil namelist
  CASE ( 'grid_area' )
    IF ( ancil_dump_read%latlon ) THEN
      CALL scatter_land_field(global_data_1d, grid_area_ij)
    END IF

    !Frac ancil namelist
  CASE ( 'frac' )
    IF ( ancil_dump_read%frac ) THEN
      DO n = 1,ntype
        CALL scatter_land_field(global_data_2d(:,n), ainfo%frac_surft(:,n))
      END DO
    END IF

    ! Vegetation properties ancil namelist
  CASE ( 't_home_gb' )
    IF ( ancil_dump_read%vegetation_props ) THEN
      CALL scatter_land_field(global_data_1d, progs%t_home_gb)
    END IF

    !Soil properties ancil namelist
    !Cases if nsoilt == 1, so it is OK to hardwire the 2nd dimension to 1

  CASE ( 'b      ' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%bexp_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%bexp_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'b_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%bexp_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'sathh  ' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%sathh_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%sathh_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'sathh_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%sathh_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'satcon ' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%satcon_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%satcon_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'satcon_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%satcon_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'sm_sat ' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%smvcst_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%smvcst_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'sm_sat_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%smvcst_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'sm_crit' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%smvccl_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%smvccl_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'sm_crit_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%smvccl_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'sm_wilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%smvcwt_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%smvcwt_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'sm_wilt_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%smvcwt_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'hcap   ' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%hcap_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%hcap_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'hcap_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%hcap_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'hcon   ' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          DO n = 1,sm_levels
            CALL scatter_land_field(global_data_2d(:,n),                       &
                                    psparms%hcon_soilt(:,m,n))
          END DO
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_2d(:,n),                         &
                                  psparms%hcon_soilt(:,1,n))
        END DO
      END IF
    END IF

  CASE ( 'hcon_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,sm_levels
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%hcon_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'albsoil' )
    IF ( ancil_dump_read%soil_props ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          CALL scatter_land_field(global_data_1d, psparms%albsoil_soilt(:,m))
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        CALL scatter_land_field(global_data_1d, psparms%albsoil_soilt(:,1))
      END IF
    END IF

  CASE ( 'albsoil_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        CALL scatter_land_field(global_data_2d(:,m), psparms%albsoil_soilt(:,m))
      END DO
    END IF

  CASE ( 'clay' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO n = 1,dim_cslayer
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                psparms%clay_soilt(:,1,n))
      END DO
    END IF

  CASE ( 'clay_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,dim_cslayer
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%clay_soilt(:,m,n))
        END DO
      END DO
    END IF

  CASE ( 'soil_ph' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO n = 1,dim_cslayer
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                psparms%soil_ph_soilt(:,1,n))
      END DO
    END IF

  CASE ( 'soil_ph_soilt' )
    IF ( ancil_dump_read%soil_props ) THEN
      DO m = 1,nsoilt
        DO n = 1,dim_cslayer
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  psparms%soil_ph_soilt(:,m,n))
        END DO
      END DO
    END IF

    !Topmodel ancil namelist
  CASE ( 'fexp   ' )
    IF ( ancil_dump_read%top ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          CALL scatter_land_field(global_data_1d, toppdm%fexp_soilt(:,m))
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        CALL scatter_land_field(global_data_1d, toppdm%fexp_soilt(:,1))
      END IF
    END IF

  CASE ( 'toppdm%fexp_soilt' )
    IF ( ancil_dump_read%top ) THEN
      DO m = 1,nsoilt
        CALL scatter_land_field(global_data_2d(:,m), toppdm%fexp_soilt(:,m))
      END DO
    END IF

    !Case if nsoilt == 1, so it is OK to hardwire the 2nd dimension to 1
  CASE ( 'ti_mean' )
    IF ( ancil_dump_read%top ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          CALL scatter_land_field(global_data_1d, toppdm%ti_mean_soilt(:,m))
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        CALL scatter_land_field(global_data_1d, toppdm%ti_mean_soilt(:,1))
      END IF
    END IF

  CASE ( 'toppdm%ti_mean_soilt' )
    IF ( ancil_dump_read%top ) THEN
      DO m = 1,nsoilt
        CALL scatter_land_field(global_data_2d(:,m), toppdm%ti_mean_soilt(:,m))
      END DO
    END IF

    !Case if nsoilt == 1, so it is OK to hardwire the 2nd dimension to 1
  CASE ( 'ti_sig ' )
    IF ( ancil_dump_read%top ) THEN
      IF ( l_tile_soil .AND. l_broadcast_soilt ) THEN
        DO m = 1,nsoilt
          CALL scatter_land_field(global_data_1d, toppdm%ti_sig_soilt(:,m))
        END DO
      ELSE !Case if nsoilt == 1, so OK to hardwire the 2nd dimension to 1
        CALL scatter_land_field(global_data_1d, toppdm%ti_sig_soilt(:,1))
      END IF
    END IF

  CASE ( 'toppdm%ti_sig_soilt' )
    IF ( ancil_dump_read%top ) THEN
      DO m = 1,nsoilt
        CALL scatter_land_field(global_data_2d(:,m), toppdm%ti_sig_soilt(:,m))
      END DO
    END IF

    !Agric ancil namelist
  CASE ( 'frac_agr' )
    IF ( ancil_dump_read%agric ) THEN
      CALL scatter_land_field(global_data_1d, trifctltype%frac_agr_gb)
    END IF

  CASE ( 'frac_past' )
    IF ( ancil_dump_read%agric ) THEN
      CALL scatter_land_field(global_data_1d, trif_vars%frac_past_gb)
    END IF

  CASE ( 'frac_biocrop' )
    IF ( ancil_dump_read%agric ) THEN
      CALL scatter_land_field(global_data_1d, trif_vars%frac_biocrop_gb)
    END IF

    !Biocrop ancillaries namelist
  CASE ( 'harvest_doy' )
    IF ( ancil_dump_read%biocrop ) THEN
      DO n = 1,npft
        CALL scatter_land_field(global_data_2d(:,n), harvest_doy_real(:,n))
      END DO
      trif_vars%harvest_doy(:,:) = NINT(harvest_doy_real(:,:))
    END IF

    !Crop props ancillaries namelist
  CASE ( 'cropsowdate       ' )
    IF ( ancil_dump_read%crop_props ) THEN
      DO n = 1,ncpft
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                crop_vars%sow_date_cpft(:,n))
      END DO
    END IF

  CASE ( 'croplatestharvdate' )
    IF ( ancil_dump_read%crop_props ) THEN
      DO n = 1,ncpft
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                crop_vars%latestharv_date_cpft(:,n))
      END DO
    END IF

  CASE ( 'cropttveg         ' )
    IF ( ancil_dump_read%crop_props ) THEN
      DO n = 1,ncpft
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                crop_vars%tt_veg_cpft(:,n))
      END DO
    END IF

  CASE ( 'cropttrep         ' )
    IF ( ancil_dump_read%crop_props ) THEN
      DO n = 1,ncpft
        CALL scatter_land_field(global_data_2d(:,n),                           &
                                crop_vars%tt_rep_cpft(:,n))
      END DO
    END IF

    !Irrigation ancillaries namelist
  CASE ( 'frac_irrig' )
    IF ( ancil_dump_read%irrig ) THEN
      CALL scatter_land_field(global_data_1d,                                  &
                              crop_vars%frac_irr_all(:,1))
    END IF

  CASE ( 'frac_irr_all_tiles' )
    IF ( ancil_dump_read%irrig ) THEN
      IF ( frac_irrig_all_tiles_real > 0.5 ) THEN
        frac_irrig_all_tiles = .TRUE.
      ELSE
        frac_irrig_all_tiles = .FALSE.
      END IF
      CALL mpi_bcast(frac_irrig_all_tiles, 1, mpi_logical,                     &
           master_task_id, mpi_local_comm, ERROR)
    END IF

  CASE ( 'irrfrac_irrtiles' )
    IF ( ancil_dump_read%irrig ) THEN
      CALL scatter_land_field(global_data_1d, crop_vars%irrfrac_irrtiles(:,1))
    END IF

  CASE ( 'set_irrfrac_on_irrtiles' )
    IF ( ancil_dump_read%irrig ) THEN
      IF ( set_irrfrac_irrtiles_real > 0.5 ) THEN
        set_irrfrac_on_irrtiles = .TRUE.
      ELSE
        set_irrfrac_on_irrtiles = .FALSE.
      END IF
      CALL mpi_bcast(set_irrfrac_on_irrtiles, 1, mpi_logical,                  &
           master_task_id, mpi_local_comm, ERROR)
    END IF

  CASE ( 'irrtiles' )
    IF ( ancil_dump_read%irrig ) THEN
      CALL mpi_bcast(NINT(irrtiles_real), npft, mpi_integer,                   &
           master_task_id, mpi_local_comm, ERROR)
    END IF

  CASE ( 'nirrtile' )
    IF ( ancil_dump_read%irrig ) THEN
      CALL mpi_bcast(NINT(nirrtile_real), 1, mpi_integer,                      &
           master_task_id, mpi_local_comm, ERROR)
    END IF

    ! Water resources properties ancil namelist
  CASE ( 'conv_loss_frac' )
    IF ( ancil_dump_read%water_resources_props ) THEN
      CALL scatter_land_field(global_data_1d, water_resources%conv_loss_frac)
    END IF

  CASE ( 'sfc_water_frac' )
    IF ( ancil_dump_read%water_resources_props ) THEN
      CALL scatter_land_field(global_data_1d, water_resources%sfc_water_frac)
    END IF

  ! TRIFFID's period timer and accumulators, and the phenology step count.
  !
  ! MDK, 24/10/26
  CASE ( 'trif_asteps' )
    CALL mpi_bcast(trif_asteps_r, 1, mpi_real,                                 &
         master_task_id, mpi_local_comm, ERROR)
    IF ( trif_asteps_r >= 0.0 ) asteps_since_triffid = NINT(trif_asteps_r)

  CASE ( 'phen_asteps' )
    CALL mpi_bcast(phen_asteps_r, 1, mpi_real,                                 &
         master_task_id, mpi_local_comm, ERROR)
    IF ( phen_asteps_r >= 0.0 ) asteps_phen = NINT(phen_asteps_r)

  CASE ( 'npp_acc' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trifctltype%npp_acc_pft(:,n))
    END DO

  CASE ( 'resp_w_acc' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trifctltype%resp_w_acc_pft(:,n))
    END DO

  CASE ( 'g_leaf_acc' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trifctltype%g_leaf_acc_pft(:,n))
    END DO

  CASE ( 'g_leaf_phen_acc' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trifctltype%g_leaf_phen_acc_pft(:,n))
    END DO

  CASE ( 'gpp_acc' )
    DO n = 1,npft
      CALL scatter_land_field(global_data_2d(:,n), trif_vars%gpp_pft_acc(:,n))
    END DO

  CASE ( 'resp_s_acc' )
    DO s = 1,nsoilt
      DO n = 1,dim_cs1
        DO m = 1,dim_cslayer
          CALL scatter_land_field(global_data_3d(:,m,n),                       &
                                  trifctltype%resp_s_acc_soilt(:,s,m,n))
        END DO
      END DO
    END DO

    !CO2 ancil namelist
  CASE ( 'co2_mmr' )
    IF ( ancil_dump_read%co2 ) THEN
      CALL mpi_bcast(co2_mmr, 1, mpi_real,                                     &
           master_task_id, mpi_local_comm, ERROR)
    END IF

  CASE DEFAULT
    CALL log_fatal("read_dump",                                                &
                   "Unexpected variable in dump - " //                         &
                   TRIM(identifiers(i)))
  END SELECT

END DO

! We are done with the file
IF ( is_master_task() ) CALL file_close(FILE)

IF ( ALLOCATED(global_data_1d) ) DEALLOCATE(global_data_1d)
IF ( ALLOCATED(global_data_2d) ) DEALLOCATE(global_data_2d)
IF ( ALLOCATED(global_data_3d) ) DEALLOCATE(global_data_3d)
IF ( ALLOCATED(global_data_4d) ) DEALLOCATE(global_data_4d)

RETURN

END SUBROUTINE read_dump
END MODULE read_dump_mod
#endif
