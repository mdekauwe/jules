! *****************************COPYRIGHT**************************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT**************************************

MODULE read_dump_shared_mod

IMPLICIT NONE

CONTAINS

SUBROUTINE read_dump_shared(file_name, identifiers, nvars, FILE, var_ids)

!Others
USE io_constants, ONLY:                                                        &
  mode_read, max_dim_var, max_sdf_name_len

USE parallel_mod, ONLY:                                                        &
  is_master_task

USE string_utils_mod, ONLY:                                                    &
  to_string

USE file_mod, ONLY:                                                            &
  file_handle, file_open, file_introspect,                                     &
  file_inquire_dim, file_inquire_var

USE logging_mod,      ONLY: log_fatal, log_warn
USE get_dim_info_mod, ONLY: get_dim_info

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Description:
!   Check that the given file is a dump compatible with the current
!   run, and read the given identifiers from it. This is code shared by both
!   standalone JULES & Rivers.
!   Note that the reading of the JULES dump is done by the master task and the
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
INTEGER :: nvars
  ! The number of variables we are processing

TYPE(file_handle) :: FILE
  ! The opened file

INTEGER :: var_ids(SIZE(identifiers))
  ! The ids of the variables in the dump file

! Local parameters.
LOGICAL, PARAMETER :: l_reading_true = .TRUE.
  ! A value of .TRUE. that is passed to argument l_reading of subroutine
  ! get_dim_info to show that it is being called in connection with reading
  ! (rather than writing) a dump.

! Work variables
INTEGER :: dim_size_file
  ! The size of the dimension currently being
  ! processed in the file

! Used when defining dimensions and variables
INTEGER :: ndims
  ! The number of dimensions the current variable has
CHARACTER(LEN=max_sdf_name_len) :: dim_names(max_dim_var)
  ! The dimension names the current variable should use
INTEGER :: dim_sizes(max_dim_var)
  ! The dimension sizes for the current variable
INTEGER :: dim_ids(max_dim_var)
  ! The dimension ids for the current variable as
  ! calculated from file_inquire_dim
LOGICAL :: is_record_dim
  ! Detects if the current dimension is a record dim
INTEGER :: ndims_file
  ! The number of dimensions the variable has in file
  ! Compared to ndims above for each variable
INTEGER :: dim_ids_file(max_dim_var)
  ! The ids of the dimensions the variable has in the file
  ! Compared to dim_ids above to verify the variable has the
  ! correct dimensions

LOGICAL :: is_record_var
  ! Indicates if a variable uses the record dimension

LOGICAL :: l_read_from_dump
  ! Used to bypass checking the dimensions of ancil variables that are
  ! not to be read from the dump.

INTEGER :: i, j  ! Loop counters

CHARACTER(LEN=max_sdf_name_len) :: old_name
  ! The plant capacitance store's name for a variable in older dumps.
  !
  ! MDK, 05/11/26

nvars = SIZE(identifiers)

!-----------------------------------------------------------------------------
! In the master task only, we open the file and check that the correct
! dimensions exist and are of a size compatible with this run
!-----------------------------------------------------------------------------
IF ( is_master_task() ) THEN
  !-----------------------------------------------------------------------------
  ! We use the lowest level file API here, as we don't want to impose the input
  ! grid
  !-----------------------------------------------------------------------------
  FILE=file_open(file_name, mode_read)

  ! We want to auto-detect the dimensions and variables in the file
  CALL file_introspect(FILE)

  DO i = 1,nvars

    !-----------------------------------------------------------------------
    ! Get information about the dimensions used by the variable.
    ! The argument l_reading_true shows that we are reading (not writing) a
    ! dump.
    !-----------------------------------------------------------------------
    CALL get_dim_info( l_reading_true, identifiers(i), ndims,  dim_sizes,      &
                       dim_names, l_read_from_dump )

    !-------------------------------------------------------------------------
    ! Check the dimensions exist and have the correct size
    !-------------------------------------------------------------------------
    IF ( l_read_from_dump ) THEN
      DO j = 1,ndims
        ! Retrive information about the dimension from the file we store the id
        ! for use outside this loop
        CALL file_inquire_dim(                                                 &
          FILE, dim_names(j), dim_ids(j), dim_size_file, is_record_dim         &
        )

        ! Check that we found a dimension. A dump written without the ring
        ! cohorts has no ring dimension: their variables are then missing
        ! (below), and start from the stem's loss.
        !
        ! MDK, 30/10/26
        IF ( dim_ids(j) < 0 ) THEN
          SELECT CASE ( identifiers(i) )
          CASE ( 'ximpair_ring_frac', 'ximpair_ring_loss',                     &
              'ximpair_ring_damaged_share',                                    &
                 'ximpair_ring_loss_low', 'ximpair_ring_earlywood_c_frac' )
            CYCLE
          ! A dump written without vcmax_opt has no candidate dimension:
          ! vopt_asum then starts empty.
          ! MDK, 06/12/26
          CASE ( 'vopt_asum' )
            CYCLE
          END SELECT
          CALL log_fatal("read_dump_shared",                                   &
                         "Could not find expected dimension '" //              &
                         TRIM(dim_names(j)) // "' in dump file")
        END IF

        ! Check that the dimension is not a record dimension (there shouldn't
        ! be one in dump files).
        IF ( is_record_dim )                                                   &
          CALL log_fatal("read_dump_shared",                                   &
                         "Dimension '" // TRIM(dim_names(j)) // "' is a " //   &
                         "record dimension - should not exist in dump file")

        ! Check that the dimension has the correct size
        IF ( dim_size_file /= dim_sizes(j) )                                   &
          CALL log_fatal("read_dump_shared",                                   &
                         "Dimension '" // TRIM(dim_names(j)) // "' has " //    &
                         "size incompatible with current run (required: " //   &
                         TRIM(to_string(dim_sizes(j))) // ", found: " //       &
                         TRIM(to_string(dim_size_file)) // ")")
      END DO  ! dims

      !-----------------------------------------------------------------------
      ! Check that the variable exists and has the correct dimensions
      !-----------------------------------------------------------------------
      ! Retrieve information about the variable from the file
      ! (missing_ok: the variables that may be missing are handled below.)
      !
      ! MDK, 18/10/26
      CALL file_inquire_var(                                                   &
        FILE, identifiers(i), var_ids(i), ndims_file, dim_ids_file,            &
        is_record_var, missing_ok = .TRUE.                                     &
      )

      ! Dumps written before the plant capacitance store's variables were
      ! renamed hold them under the old names.
      !
      ! MDK, 05/11/26
      IF ( var_ids(i) < 1 ) THEN
        old_name = ''
        SELECT CASE ( identifiers(i) )
        CASE ( 'store_w' )
          old_name = 'cut_w_store'
        CASE ( 'store_c' )
          old_name = 'cut_c_store'
        CASE ( 'store_q' )
          old_name = 'cut_q_store'
        END SELECT
        IF ( LEN_TRIM(old_name) > 0 )                                          &
          CALL file_inquire_var(                                               &
            FILE, old_name, var_ids(i), ndims_file, dim_ids_file,              &
            is_record_var, missing_ok = .TRUE.                                 &
          )
      END IF

      ! Check that we found a variable
      IF ( var_ids(i) < 1 ) THEN
        SELECT CASE ( identifiers(i) )
        CASE ( 'rivers_outflow_rp' )
          CALL log_warn("read_dump_shared",                                    &
             "rivers_outflow_rp is not in the dump so will be initialised " // &
             "to zero.")
        CASE ( 'sthu_exact', 'sthf_exact' )
          ! Dumps written without them: freeze_soil splits smcl.
          !
          ! MDK, 18/12/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so soil water " //   &
             "is split by freeze_soil (restart exact only to rounding).")
        CASE ( 'smcl' )
          ! Dumps written without smcl: smcl is rebuilt from sthuf.
          !
          ! MDK, 17/10/26
          CALL log_warn("read_dump_shared",                                    &
             "smcl is not in the dump so will be calculated from sthuf " //    &
             "(restart exact only to rounding).")
        CASE ( 'phen_asteps' )
          ! Dumps written without it: phenology counts from the restart.
          !
          ! MDK, 24/10/26
          CALL log_warn("read_dump_shared",                                    &
             "phen_asteps is not in the dump: phenology steps count " //       &
             "from the restart (restart not exact).")
        CASE ( 'trif_asteps', 'npp_acc', 'resp_w_acc', 'g_leaf_acc',         &
               'g_leaf_phen_acc', 'gpp_acc', 'resp_s_acc' )
          ! TRIFFID's timer and accumulators: dumps written without them. The
          ! TRIFFID steps then count from the restart.
          !
          ! MDK, 22/10/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump: TRIFFID steps " //  &
             "count from the restart (restart not exact).")
        CASE ( 'vopt_jv', 'vopt_tsince', 'vopt_asum', 'vcmax_ont_phi',        &
               'vcmax_ont_an', 'vcmax_ont_lai', 'leaf_turn_sig',               &
               'leaf_turn_sum', 'leaf_turn_wt', 'leaf_trim_anet_sum',          &
               'leaf_trim_time_leaf', 'leaf_trim_share', 'leaf_trim_time',     &
               'leaf_trim_anet_yr' )
          ! Optimal capacity, Vcmax ontogeny, growth turnover and leaf
          ! trimming state: dumps written without it start from the PFT
          ! values (J25:V25), empty means and sums, mature photosynthetic N,
          ! no growth signal and the full canopy.
          !
          ! MDK, 18/12/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts " //       &
             "from its defaults (restart not exact).")
        CASE ( 'fvcmax_psi_state', 'cpl_gl_sun', 'cpl_gl_shd',                &
               'cpl_gbw_sun', 'cpl_gbw_shd', 'cpl_ra_ca',                     &
               't_leaf_sun_pft', 't_leaf_shd_pft' )
          ! sf_stom state: dumps written without it start from 'not yet set'
          ! (the restart is then not exact). t_leaf_*: the leaf temperatures'
          ! first guess, l_leaf_temp; 0 = not yet set, so the first step
          ! starts from tstar.
          !
          ! MDK, 24/10/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts " //       &
             "'not yet set' (restart not exact).")
        CASE ( 'nsc_store', 'nsc_npp_mean', 'nsc_npp_wt', 'nsc_npp_day',      &
               'nsc_turg_acc', 'nsc_season_factor_acc', 'nsc_t_run',           &
                   'nsc_ft_mean',                                              &
               'ximpair_repair_pend',                                          &
               'phen_nlow', 'phen_nhigh', 'phen_fbleaf',                       &
               'shed_f_psi', 'shed_nup', 'shed_psi_pd', 'shed_psi_md',         &
               'heat_dam', 'heat_live', 'phen_shed_debt',                      &
               'shed_cold_steps',                                              &
               'nsc_regrow_acc', 'hydmort_pref', 'hydmort_dead',               &
               'hydmort_plc_peak' )
          ! TRIFFID store state: dumps written without the store.
          ! Hydraulic mortality state: dumps written without it (the stand
          ! is taken to have withstood its current damage).
          !
          ! MDK, 21/10/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts from " //  &
             "its 'not yet set' value (store filled at the first step).")
        CASE ( 'nsc_store_capacity', 'nsc_release_potential', 'nsc_resp' )
          ! Store step values: dumps written without them start with no
          ! sink feedback and no overflow respiration until the first store
          ! step (restart not exact).
          !
          ! MDK, 01/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts " //       &
             "'not yet set' until the first store step (restart not exact).")
        CASE ( 'nsc_wood_lost', 'nsc_net_wood_growth' )
          ! Ring renewal: dumps written without them start with no wood
          ! lost and no net wood growth in the ring year (a restart is
          ! then not exact within a ring year).
          !
          ! MDK, 30/10/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts at 0 " //  &
             "(restart not exact within a ring year).")
        CASE ( 'nsc_sapwood' )
          ! Sapwood pool: dumps written without it start it at the first
          ! ring step, at the pipe-model target (l_nsc_pipe_target) or at
          ! its steady state.
          !
          ! MDK, 05/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts at " //    &
             "the first ring step (target or steady state).")
        CASE ( 'nsc_sapwood_target', 'nsc_lai_peak', 'nsc_lai_peak_prev',   &
               'ximpair_ring_year' )
          ! Pipe-model target and ring cohorts: dumps written without these
          ! start them not yet set: the target at the first ring step, the
          ! peak LAI from the balanced LAI until a ring year has ended, the
          ! youngest ring growing in the current year (a restart is then
          ! not exact).
          !
          ! MDK, 31/10/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts " //       &
             "'not yet set' (restart not exact).")
        CASE ( 'ximpair_heartwood_rate_mean' )
          ! The stand's mean heartwood rate: dumps written without it
          ! start it at nsc_heartwood_rate (restart not exact).
          !
          ! MDK, 04/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts at " //    &
             "nsc_heartwood_rate (restart not exact).")
        CASE ( 'ximpair_ring_peak' )
          ! Xylem repair's peak imposed loss: dumps written without it
          ! start at 0, so the first TRIFFID step's repair is not limited
          ! by the drought (restart not exact).
          !
          ! MDK, 04/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts at 0 " //  &
             "(restart not exact).")
        CASE ( 'nsc_xylem_prod' )
          ! The last ring production, which caps the xylem repair: dumps
          ! written without it start at 0, so there is no repair until the
          ! first TRIFFID step (restart not exact).
          !
          ! MDK, 09/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts at 0 " //  &
             "(restart not exact).")
        CASE ( 'ximpair_ring_frac', 'ximpair_ring_loss' )
          ! Ring cohorts: dumps written without them start them at the
          ! first update, all rings with the stem's loss.
          !
          ! MDK, 30/10/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump: the rings " //      &
             "start at the first update with the stem's loss.")
        CASE ( 'ximpair_ring_damaged_share', 'ximpair_ring_loss_low' )
          ! The rings' two parts: dumps written without them start each
          ! ring as one part with its loss (restart not exact).
          !
          ! MDK, 05/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump: each ring " //      &
             "starts as one part (restart not exact).")
        CASE ( 'ximpair_ring_earlywood_c_frac',                           &
            'ximpair_earlywood_start_doy' )
          ! The rings' earlywood: dumps written without it start it at the
          ! first update or ring step as in a steady stand: every older ring
          ! with a full earlywood, the youngest ring's as far as the season
          ! has gone.
          !
          ! MDK, 17/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump: the rings' " //     &
             "earlywood starts as in a steady stand.")
        CASE ( 'nsc_earlywood_loan' )
          ! The store's earlywood loan: dumps written without it start
          ! with none (a restart is then not exact within a ring year).
          !
          ! MDK, 17/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts at 0 " //  &
             "(restart not exact within a ring year).")
        CASE ( 'ximpair_psi_stem', 'ximpair_area_w' )
          ! Dumps written without them: the stem psi of the PLC output is
          ! unset until the first update, and the area dilution of the
          ! impaired kmax since the last update is lost (restart not exact
          ! with l_veg_compete).
          !
          ! MDK, 25/10/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts " //       &
             "'not yet set' (restart not exact).")
        CASE ( 'store_q', 'store_e_prev', 'shared_e_shd_prev',                 &
               'shared_amax_shd_prev', 'store_q_frac' )
          ! The capacitance store's flow and the canopy transpiration of
          ! the last timestep, and the shared stem's shaded-leaf flow and
          ! A: dumps written without them start at 0 (restart not exact
          ! when the dump falls in daylight).
          !
          ! MDK, 04/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts at 0 " //  &
             "(restart not exact in daylight).")
        CASE ( 'store_w_xyl' )
          ! Water in the stem's conduits: dumps written without it start
          ! with the conduits not lost full.
          !
          ! MDK, 12/11/26
          CALL log_warn("read_dump_shared",                                    &
             "store_w_xyl is not in the dump so the conduits not lost " //   &
             "start full.")
        CASE ( 'store_w', 'store_c' )
          ! Plant capacitance store: dumps written without it start it at
          ! the first step's stem psi (the restart is then not exact).
          !
          ! MDK, 05/11/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so the store " //    &
             "starts at the first step's psi (restart not exact).")
        CASE ( 'phen_gdd', 'phen_bb_day', 'phen_dormant', 'phen_sen_s',      &
               'phen_sen_day', 'phen_sen_phen0' )
          ! Budburst and one-way senescence state: dumps written without
          ! them.
          !
          ! MDK, 07/12/26
          CALL log_warn("read_dump_shared",                                    &
             TRIM(identifiers(i)) // " is not in the dump so starts from " //  &
             "its 'not yet set' value (no budburst yet this year).")
        CASE DEFAULT
          CALL log_fatal("read_dump_shared",                                   &
                         "Failed to find requested variable '" //              &
                         TRIM(identifiers(i)) // "' in dump file")
        END SELECT
      ELSE
          ! Check that the number of dimensions match
        IF ( ndims_file /= ndims )                                             &
           CALL log_fatal("read_dump_shared",                                  &
                          "Variable '" // TRIM(identifiers(i)) // "' has " //  &
                          "incorrect number of dimensions in dump file (" //   &
                          "expected: " // TRIM(to_string(ndims)) // ", " //    &
                          "found: " // TRIM(to_string(ndims_file)) // ")")

        ! Check that the dimension ids match
        IF ( .NOT. ALL(dim_ids(1:ndims) == dim_ids_file(1:ndims)) )            &
           CALL log_fatal("read_dump_shared",                                  &
                          "Variable '" // TRIM(identifiers(i)) // "' has " //  &
                          "incorrect dimensions in dump file")
      END IF ! ( var_ids(i) < 1 )
    END IF  !  l_read_from_dump

  END DO  ! vars

END IF  ! MASTER TASK

RETURN

END SUBROUTINE read_dump_shared
END MODULE read_dump_shared_mod
