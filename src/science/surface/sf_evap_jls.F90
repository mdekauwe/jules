! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
MODULE sf_evap_mod

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='SF_EVAP_MOD'

CONTAINS
!  SUBROUTINE SF_EVAP------------------------------------------------

!  Purpose: Calculate surface evaporation and sublimation amounts
!           (without applying them to the surface stores).

!  Suitable for single column usage.

!  Documentation: UMDP 24

!--------------------------------------------------------------------
SUBROUTINE sf_evap (                                                           &
 land_pts,nsurft,                                                              &
 land_index,surft_index,surft_pts,sm_levels,fland,                             &
 ashtf_prime_surft,canopy,dtrdz_1,flake,fracaero_t,fracaero_s,snow_surft,resfs,&
 resft,rhokh_1,tile_frac,non_irrig_frac,                                       &
 smc_soilt,wt_ext_surft,timestep,r_gamma,                                      &
 fqw_1,fqw_surft,ftl_1,ftl_surft,tstar_surft,                                  &
 ecan,ecan_surft,elake_surft,esoil_soilt,esoil_surft,ei_surft,ext_soilt,       &
 sf_diag, non_lake_frac,                                                       &
 !New arguments replacing USE statements
 ! crop_vars_mod (IN)
 frac_irr_soilt, frac_irr_surft, wt_ext_irr_surft, resfs_irr_surft,            &
 ! crop_vars_mod (IN OUT)
 smc_irr_soilt,                                                                &
 ! crop_vars_mod (OUT)
 ext_irr_soilt)

USE atm_fields_bounds_mod, ONLY: tdims
USE theta_field_sizes, ONLY: t_i_length

USE planet_constants_mod, ONLY: cp
USE water_constants_mod, ONLY: lc, lf, tm

USE ancil_info, ONLY: nsoilt

USE jules_irrig_mod, ONLY: l_irrig_dmd

USE jules_surface_mod, ONLY: l_aggregate, l_flake_model
USE jules_surface_types_mod, ONLY: lake, npft, soil
USE jules_hydrology_mod, ONLY: l_soil_evap_or
USE soil_evap_or_mod, ONLY: w_layer1_evap_or
USE jules_vegetation_mod, ONLY: l_som_capacitance_on   ! MDK, 04/11/26
USE jules_vegetation_mod, ONLY: l_som_hydraulic_redistribution   ! MDK, 15/11/26
USE plant_hydraulic_path_mod, ONLY: redist_pft, layer_water,                   &
                                    layer_space   ! MDK, 16/11/26
USE plant_water_store_mod, ONLY: store_q_xyl
USE plant_water_store_mod, ONLY: store_q_frac   ! MDK, 11/12/26
USE plant_water_store_mod, ONLY: store_q, store_return, store_wt_root,         &
                                 store_w_soil, store_w_root_avail
USE ereport_mod, ONLY: ereport

USE jules_science_fixes_mod, ONLY: l_fix_neg_snow

USE sf_diags_mod, ONLY: strnewsfdiag

USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
IMPLICIT NONE

INTEGER ::                                                                     &
 land_pts                                                                      &
                       ! IN Number of land points to be processed.
,nsurft                                                                        &
                       ! IN Number of tiles per land point.
,land_index(land_pts)                                                          &
                       ! IN Index of land points.
,surft_index(land_pts,nsurft)                                                  &
!                            ! IN Index of tile points.
,surft_pts(nsurft)                                                             &
                       ! IN Number of tile points.
,sm_levels                 ! IN Number of soil moisture levels.


REAL(KIND=real_jlslsm) ::                                                      &
 fland(land_pts)                                                               &
                       ! IN Fraction of gridbox which is land.
,ashtf_prime_surft(land_pts,nsurft)                                            &
!                            ! IN Adjusted SEB coefficient
,canopy(land_pts,nsurft)                                                       &
!                            ! IN Surface/canopy water on land
!                            !    tiles (kg/m2).
,dtrdz_1(tdims%i_start:tdims%i_end,tdims%j_start:tdims%j_end)                  &
!                            ! IN -g.dt/dp for surface layer
,flake(land_pts,nsurft)                                                        &
                       ! IN Lake fraction.
,fracaero_t(land_pts,nsurft)                                                   &
                       ! IN Total fractions of surface moisture flux
!                            !    with only aerodynamic resistance
!                            !    for land tiles
,fracaero_s(land_pts,nsurft)                                                   &
                       ! IN Fractions of surface moisture flux
!                            !    with only aerodynamic resistance
!                            !    for land tiles from the frozen part of the
!                            !    surface alone
,snow_surft(land_pts,nsurft)                                                   &
!                            ! IN Lying snow amount on tiles (kg/m2).
,resfs(land_pts,nsurft)                                                        &
                       ! IN Combined soil, stomatal and aerodynam.
!                            !    resistance factor for fraction 1-fracaero_t
!                            !    of land tiles.
,resft(land_pts,nsurft)                                                        &
                       ! IN Total resistance factor
!                            !    fracaero_t+(1-fracaero_t)*resfs.
,rhokh_1(land_pts,nsurft)                                                      &
!                            ! IN Surface exchange coefficients.
,tile_frac(land_pts,nsurft)                                                    &
!                            ! IN Tile fractions.
,non_irrig_frac(land_pts)                                                      &
                             ! IN Fraction of non-irrigated tiles.
,smc_soilt(land_pts,nsoilt)                                                    &
                       ! IN Available soil moisture (kg/m2).
,wt_ext_surft(land_pts,sm_levels,nsurft)                                       &
!                            ! IN Fraction of transpiration
!                            !    extracted from each soil layer
!                            !    by each tile.
,timestep                                                                      &
                       ! IN Timestep in seconds.
,r_gamma                                                                       &
!                      ! IN implicit weight in level 1
,non_lake_frac(land_pts)
!                      ! IN Sum of fractions of non-FLake surface tiles

REAL(KIND=real_jlslsm) ::                                                      &
 fqw_1(tdims%i_start:tdims%i_end,tdims%j_start:tdims%j_end)                    &
                       ! INOUT Surface moisture flux (kg/m2/s).
,fqw_surft(land_pts,nsurft)                                                    &
!                            ! INOUT Local FQW_1 for tiles.
,ftl_1(tdims%i_start:tdims%i_end,tdims%j_start:tdims%j_end)                    &
                       ! INOUT Surface sensible heat flux (W/m2).
,ftl_surft(land_pts,nsurft)                                                    &
!                            ! INOUT Local FTL_1 for tiles.
,tstar_surft(land_pts,nsurft)
!                            ! INOUT Tile surface temperatures (K).

TYPE (strnewsfdiag), INTENT(IN OUT) :: sf_diag

REAL(KIND=real_jlslsm) ::                                                      &
 ecan(tdims%i_start:tdims%i_end,tdims%j_start:tdims%j_end)                     &
                       ! OUT Gridbox mean evaporation from canopy/
!                            !     surface store (kg per sq m per s).
!                            !     Zero over sea and sea-ice.
,ecan_surft(land_pts,nsurft)                                                   &
!                            ! OUT ECAN for land tiles.
,elake_surft(land_pts,nsurft)                                                  &
!                            ! OUT Lake evaporation.
,esoil_soilt(tdims%i_start:tdims%i_end,tdims%j_start:tdims%j_end,nsoilt)       &
                       ! OUT Gridbox mean evapotranspiration from
!                            !     soil moisture (kg per sq m per s).
!                            !     Zero over sea and sea-ice.
,esoil_surft(land_pts,nsurft)                                                  &
!                            ! OUT ESOIL for land tiles.
,ei_surft(land_pts,nsurft)                                                     &
!                            ! OUT Sublimation from snow or land-ice
!                            !     (kg per sq m per s).
,ext_soilt(land_pts,nsoilt,sm_levels)
                             ! OUT Extraction of water from each
                             !     soil layer (kg/m2/s).
                             !     of land tiles.


!New arguments replacing USE statements
! crop_vars_mod (IN)
REAL(KIND=real_jlslsm), INTENT(IN) :: frac_irr_soilt(land_pts,nsoilt)
REAL(KIND=real_jlslsm), INTENT(IN) :: frac_irr_surft(land_pts,nsurft)
REAL(KIND=real_jlslsm), INTENT(IN) :: wt_ext_irr_surft(land_pts,sm_levels,nsurft)
REAL(KIND=real_jlslsm), INTENT(IN) :: resfs_irr_surft(land_pts,nsurft)

! crop_vars_mod (IN OUT)
REAL(KIND=real_jlslsm), INTENT(IN OUT) :: smc_irr_soilt(land_pts,nsoilt)
! crop_vars_mod (OUT)
REAL(KIND=real_jlslsm), INTENT(OUT) :: ext_irr_soilt(land_pts,nsoilt,sm_levels)

REAL(KIND=real_jlslsm) ::                                                      &
 esoil_irr_soilt(tdims%i_start:tdims%i_end,tdims%j_start:tdims%j_end,nsoilt)   &
!                            ! WORK Gridbox mean evapotranspiration from
!                            !     soil moisture (kg per sq m per s).
,esoil_nir_soilt(tdims%i_start:tdims%i_end,tdims%j_start:tdims%j_end,nsoilt)   &
!                            ! WORK Gridbox mean evapotranspiration from
!                            !     soil moisture (kg per sq m per s).
,esoil_irr_surft(land_pts,nsurft)                                              &
!                            ! WORK Evapotranspiration from soil
!                            !     moisture through irrigated
!                            !     fraction of land tiles (kg/m2/s).
,esoil_nir_surft(land_pts,nsurft)                                              &
!                            ! WORK Evapotranspiration from soil
!                            !     moisture through non-irrigated
!                            !     fraction of land tiles (kg/m2/s).
,smc_nir_soilt(land_pts,nsoilt)
!                            ! WORK Available soil moisture (kg/m2).
!                            !     fraction (kg/m2/s).

REAL(KIND=real_jlslsm) ::                                                      &
 dfqw(land_pts)                                                                &
                       ! Increment in GBM moisture flux.
,dftl(land_pts)                                                                &
                       ! Increment in GBM sensible heat flux.
,e_surft_old(land_pts,nsurft)                                                  &
!                            ! Surface moisture flux before adjustment.
,le_surft_old(land_pts,nsurft)                                                  &
!                            ! Surf latent heat flux before adjustment.
,t_stom(land_pts,nsurft)                                                       &
!                            ! Plant capacitance store: stomatal
!                            ! transpiration (kg/m2/s).
,esoil_ext(land_pts,nsurft)                                                    &
!                            ! Flux taken from soil moisture (kg/m2/s):
!                            !     esoil_surft less the store's flow out.
!                            !
!                            ! MDK, 04/11/26
,esoil_cut_or(land_pts,nsurft)
!                            ! Or: soil evaporation removed by the CABLE
!                            !     limit (kg/m2/s); taken off layer 1 only.
!                            !
!                            ! MDK, 12/11/26

REAL(KIND=real_jlslsm) :: redist_layer_gb
                       ! Hydraulic redistribution: a layer's net water moved
                       ! by all the PFTs' roots (kg m-2 s-1, > 0 lost).
                       ! MDK, 16/11/26
REAL(KIND=real_jlslsm) :: redist_scale_gb
                       ! The factor that keeps every layer within its water
                       ! and its empty pore space once all draws are known.
                       ! MDK, 16/11/26
REAL(KIND=real_jlslsm) :: esoil_only_or
                       ! Or: soil evaporation alone on a tile, esoil_surft
                       ! less its transpiration (kg/m2/s).
REAL(KIND=real_jlslsm) :: transp_or
                       ! Or: the transpiration part of esoil_surft on a
                       ! tile (kg/m2/s).
REAL(KIND=real_jlslsm) :: transp_layer1_or
                       ! Or: the transpiration taken from soil layer 1 on
                       ! a tile (kg/m2/s).
                       !
                       ! MDK, 12/11/26

REAL(KIND=real_jlslsm) ::                                                      &
 sum_t, sum_q, excess, dq_cut
                       ! Store's soil-supply check: the transpiration and
                       ! refills over the tiles, the amount above the
                       ! supply, and the cut on one tile (kg/m2/s).
                       !
                       ! MDK, 04/11/26
REAL(KIND=real_jlslsm) ::                                                      &
 w_base, w_give, w_refill, f_lay, w_root
                       ! Store's refill check by soil layer: the layer's
                       ! extraction without the store, the store's give and
                       ! refill from the layer (kg/m2/s), and the fraction
                       ! of the refill the layers can supply; the water
                       ! the roots can reach over the tiles (kg/m2).
                       !
                       ! MDK, 01/11/26
LOGICAL :: l_store
                       ! The plant capacitance store under the stomatal
                       ! optimisation (plant_water_store_mod).
                       !
                       ! MDK, 05/11/26
INTEGER :: errcode

REAL(KIND=real_jlslsm) ::                                                      &
 diff_lat_htf                                                                  &
                       ! Increment in local latent heat flux.
,diff_sens_htf                                                                 &
                       ! Increment in local sensible heat flux.
,dtstar                                                                        &
                       ! Increment in local surface temperature.
,edt                                                                           &
                       ! Moisture flux x timestep
,rhokh1_prime          ! Modified forward time-weighted
                       ! transfer coefficient.

INTEGER ::                                                                     &
 i,j                                                                           &
             ! Loop counter (horizontal field index).
,k                                                                             &
             ! Loop counter (land, snow or land-ice field index).
,m                                                                             &
             ! Loop counter (soil level index).
,l                                                                             &
             ! Loop counter (land point field index).
,n                                                                             &
              ! Loop counter (tile index).
,mm
              ! Index for soil tile

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='SF_EVAP'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

l_store = l_som_capacitance_on   ! MDK, 23/10/26
IF ( l_store .AND. ( nsoilt /= 1 .OR. l_irrig_dmd .OR. l_aggregate ) ) THEN
  errcode = 101
  CALL ereport('sf_evap', errcode, 'The plant water store of the stomatal ' //&
               'optimisation is coded for nsoilt = 1, ' //                     &
               'no l_irrig_dmd and no l_aggregate')
END IF
! The water the roots move between soil layers (hydraulic redistribution,
! l_som_hydraulic_redistribution) is added to what each layer loses or
! gains, weighted by each PFT's share of the ground. It needs a single soil
! tile.
! MDK, 15/11/26
IF ( l_som_hydraulic_redistribution .AND.                                      &
     ( nsoilt /= 1 .OR. l_irrig_dmd .OR. l_aggregate ) ) THEN
  errcode = 101
  CALL ereport('sf_evap', errcode, 'l_som_hydraulic_redistribution is ' //    &
               'coded ' //                                                     &
               'for nsoilt = 1, no l_irrig_dmd and no l_aggregate')
END IF

!$OMP PARALLEL                                                                 &
!$OMP DEFAULT(SHARED)                                                          &
!$OMP PRIVATE(i,j,k,m,l,n,mm,edt,rhokh1_prime,diff_lat_htf,dtstar,             &
!$OMP diff_sens_htf,esoil_only_or,transp_or,transp_layer1_or,                  &
!$OMP redist_layer_gb,redist_scale_gb)

DO n = 1,nsurft
!$OMP DO SCHEDULE(STATIC)
  DO l = 1,land_pts
    ecan_surft(l,n) = 0.0
    esoil_surft(l,n) = 0.0
    t_stom(l,n) = 0.0
    esoil_cut_or(l,n) = 0.0
    IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
      sf_diag%et_stom_surft(l,n) = 0.0
    END IF
    IF (l_irrig_dmd) THEN
      esoil_nir_surft(l,n) = 0.0
      esoil_irr_surft(l,n) = 0.0
    END IF
    elake_surft(l,n) = 0.0
    ei_surft(l,n) = 0.0
  END DO
!$OMP END DO
END DO

DO n = 1,nsurft
!$OMP DO SCHEDULE(STATIC)
  DO k = 1,surft_pts(n)
    l = surft_index(k,n)
    e_surft_old(l,n) = fqw_surft(l,n)
    IF (l_fix_neg_snow) THEN
      ! Calculate the sublimation or deposition on the snow fraction
      ! consistently with the assumed resistance network. The canopy
      ! evaporation must be set here to allow it to be modified to
      ! account for exhaustion of the snow store.
      IF (resft(l,n) > 0.0) ecan_surft(l,n) =                                  &
                          (1.0 - flake(l,n)) *                                 &
                          (fracaero_t(l,n) - fracaero_s(l,n)) *                &
                          fqw_surft(l,n) / resft(l,n)
      le_surft_old(l,n) = lc * fqw_surft(l,n)
      IF (snow_surft(l,n)  >   0.0) THEN
        ei_surft(l,n) = (1.0 - flake(l,n)) * fracaero_s(l,n) *                 &
                        fqw_surft(l,n) / resft(l,n)
        le_surft_old(l,n) = le_surft_old(l,n) + lf * ei_surft(l,n)

      END IF
    ELSE
      IF (snow_surft(l,n)  >   0.0) THEN
        le_surft_old(l,n) = (lc + lf) * fqw_surft(l,n)
      ELSE
        le_surft_old(l,n) = lc * fqw_surft(l,n)
      END IF
    END IF
  END DO
!$OMP END DO
END DO

!-----------------------------------------------------------------------
! Sublimation from snow-covered land tiles
!-----------------------------------------------------------------------
DO n = 1,nsurft
!$OMP DO SCHEDULE(STATIC)
  DO k = 1,surft_pts(n)
    l = surft_index(k,n)
    IF (snow_surft(l,n)  >   0.0) THEN
      IF (l_fix_neg_snow) THEN
        IF (fqw_surft(l,n) < 0.0) THEN
          IF (tstar_surft(l,n) < tm) THEN
            ! Deposit all moisture on the snow.
            ei_surft(l,n)   = fqw_surft(l,n)
            ecan_surft(l,n) = 0.0
          ELSE
            ! Partition the downward flux between the lake and canopy
            ! fractions. Actual fluxes are used directly rather than
            ! fluxes deduced from the potential evaporation to follow
            ! previous functionality for this case.
            ecan_surft(l,n)  = (1.0 - flake(l,n)) * fqw_surft(l,n)
            elake_surft(l,n) = flake(l,n) * fqw_surft(l,n)
            ei_surft(l,n)    = 0.0
          END IF
        ELSE
          edt = ei_surft(l,n) * timestep
          IF ( edt  >   snow_surft(l,n) ) THEN
            ecan_surft(l,n) = ecan_surft(l,n) + ei_surft(l,n) -                &
                              snow_surft(l,n) / timestep
            ei_surft(l,n) = snow_surft(l,n) / timestep
          END IF
        END IF
      ELSE
        ei_surft(l,n) =  fqw_surft(l,n)
        edt = ei_surft(l,n) * timestep
        IF ( edt  >   snow_surft(l,n) )                                        &
          ei_surft(l,n) = snow_surft(l,n) / timestep
        fqw_surft(l,n) = fqw_surft(l,n) -  ei_surft(l,n)
      END IF
    END IF
  END DO
!$OMP END DO
END DO

!-----------------------------------------------------------------------
! Surface evaporation from and condensation onto snow-free land
!-----------------------------------------------------------------------
!$OMP DO SCHEDULE(STATIC)
DO j = tdims%j_start,tdims%j_end
  DO i = tdims%i_start,tdims%i_end
    ecan(i,j) = 0.0
    esoil_soilt(i,j,:) = 0.0
    IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
      sf_diag%et_stom_ij(i,j) = 0.0
    END IF
    IF (l_irrig_dmd) THEN
      esoil_nir_soilt(i,j,:) = 0.0
      esoil_irr_soilt(i,j,:) = 0.0
    END IF
  END DO
END DO
!$OMP END DO

DO n = 1,nsurft

  !=============================================================================
  ! *NOTICE REGARDING SOIL TILING**
  !
  !The following section facilitates the use of soil tiling. As implemented,
  !there are two soil tiling options:
  !
  !nsoilt == 1
  !Operate as with a single soil tile, functionally identical to JULES upto
  ! at least vn4.7 (Oct 2016)
  ! This means that a soilt variable being passed 'up' to the surface is
  ! broadcast to the surft variable (with weighting by frac if requred)
  !
  !nsoilt > 1
  !Operate with nsoilt = nsurft, with a direct mapping between them
  ! This means that a soilt variable being passed 'up' to the surface is simply
  ! copied into the surft variable
  !
  ! This will need to be refactored for other tiling approaches. This note
  ! will be replicated elsewhere in the code as required
  !
  !These comments apply until **END NOTICE REGARDING SOIL TILING**
  !=============================================================================

    !Set the current soil tile (see notice above)
  IF (nsoilt == 1) THEN
    !There is only 1 soil tile
    mm = 1
  ELSE ! nsoilt == nsurft
    !Soil tiles map directly on to surface tiles
    mm = n
  END IF !nsoilt

  !=============================================================================
  ! *END NOTICE REGARDING SOIL TILING**
  !=============================================================================
!$OMP DO SCHEDULE(STATIC)
  DO k = 1,surft_pts(n)
    l = surft_index(k,n)
    j=(land_index(l) - 1) / t_i_length + 1
    i = land_index(l) - (j-1) * t_i_length
    IF ( fqw_surft(l,n)  >   0.0 ) THEN
      esoil_surft(l,n) = (1.0 - flake(l,n)) *                                  &
                         (1.0 - fracaero_t(l,n)) * resfs(l,n) * fqw_surft(l,n) &
                                                           / resft(l,n)
      IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
        sf_diag%et_stom_surft(l,n) = (1.0 - flake(l,n)) *                      &
                                     (1.0 - fracaero_t(l,n))                   &
                                     *sf_diag%resfs_stom(l,n)                  &
                                     *fqw_surft(l,n) / resft(l,n)
      END IF
      elake_surft(l,n) = flake(l,n) * fqw_surft(l,n) / resft(l,n)
      ! With the fix, this has already been calculated and adjusted for
      ! exhaustion of the snow store.
      IF ( .NOT. l_fix_neg_snow)                                               &
        ecan_surft(l,n) = (1.0 - flake(l,n)) *                                 &
                          fracaero_t(l,n) * fqw_surft(l,n) / resft(l,n)
      edt = ecan_surft(l,n) * timestep
      IF ( edt  >   canopy(l,n) ) THEN
        IF (l_fix_neg_snow) THEN
          esoil_surft(l,n) = esoil_surft(l,n) + resfs(l,n) *                   &
                             (ecan_surft(l,n) - canopy(l,n) / timestep)
          IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
            ! The excess over the canopy store, as for esoil_surft above.
            ! (Upstream has canopy/edt, a dimensionless ratio subtracted from
            ! a flux, which gave et_stom spikes of ~ -0.5 kg m-2 s-1 when the
            ! interception store emptied.)
            sf_diag%et_stom_surft(l,n) = sf_diag%et_stom_surft(l,n) +          &
                                         sf_diag%resfs_stom(l,n) *             &
                                         (ecan_surft(l,n) -                    &
                                          canopy(l,n) / timestep)
          END IF
        ELSE
          esoil_surft(l,n) = (1.0 - flake(l,n)) *                              &
                             (1.0 - fracaero_t(l,n) * canopy(l,n) / edt) *     &
                                 resfs(l,n) * fqw_surft(l,n) / resft(l,n)
          IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
            sf_diag%et_stom_surft(l,n) = (1.0 - flake(l,n)) *                  &
                                         (1.0 - fracaero_t(l,n) *              &
                                          canopy(l,n) / edt) *                 &
                                          sf_diag%resfs_stom(l,n) *            &
                                          fqw_surft(l,n) / resft(l,n)
          END IF
        END IF
        ecan_surft(l,n) = canopy(l,n) / timestep
      END IF
    ELSE IF (snow_surft(l,n) <= 0.0) THEN
      IF (tstar_surft(l,n) >= tm) THEN
        ecan_surft(l,n) = (1.0 - flake(l,n)) * fqw_surft(l,n)
        elake_surft(l,n) = flake(l,n) * fqw_surft(l,n)
      ELSE
        ei_surft(l,n) =  fqw_surft(l,n)
        ! With the fix, ecan_surft will have been initialized and must be
        ! zeroed.
        IF (l_fix_neg_snow)                                                    &
          ecan_surft(l,n) = 0.0
      END IF
    END IF
    ! Stomatal transpiration diagnostic: the stomatal share of esoil by
    ! conductance, g_stom / g_c (see below), as the soil-moisture extraction
    ! splits it (soil_evap). The share resfs_stom / resfs computed above
    ! (as upstream) is larger whenever there is a soil conductance, and can
    ! exceed esoil itself after the limits below.
    ! Nested, as Fortran need not short-circuit .AND.: resfs_stom is only
    ! (1,1) when et_stom, the Or limit and the store are all off.
    IF ( sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft ) THEN
      IF ( n <= npft .AND. resfs(l,n) > EPSILON(1.0) ) THEN
        IF ( sf_diag%resfs_stom(l,n) < 1.0 )                                   &
          sf_diag%et_stom_surft(l,n) = esoil_surft(l,n) *                      &
            MIN(1.0, sf_diag%resfs_stom(l,n) * (1.0 - resfs(l,n))              &
                     / (resfs(l,n) * (1.0 - sf_diag%resfs_stom(l,n))))
      END IF
    END IF
    ! Or soil evaporation: limit the soil evaporation alone (not the
    ! transpiration) to the water in layer 1 above half the wilting point
    ! less the transpiration taken from layer 1, as CABLE (cable_canopy.F90,
    ! fupper_limit). The Or resistance does not stop evaporation from dry
    ! soil. The cut comes off layer 1 in the extraction below, and the
    ! energy balance is adjusted with the other limits at the end.
    IF ( l_soil_evap_or .AND. ( n <= npft .OR. n == soil ) .AND.               &
         esoil_surft(l,n) > 0.0 ) THEN
      ! Transpiration share by conductance, g_stom / g_c, as in the
      ! extraction weights (soil_evap): with resfs = g_c / (g_c + g_a) and
      ! resfs_stom = g_stom / (g_stom + g_a), g_stom / g_c =
      ! resfs_stom (1 - resfs) / (resfs (1 - resfs_stom)). (The et_stom
      ! share resfs_stom / resfs is larger when gsoil > 0, and would leave
      ! part of the soil evaporation on layer 1 uncapped.)
      transp_or = 0.0
      IF ( n <= npft .AND. resfs(l,n) > EPSILON(1.0) .AND.                     &
           sf_diag%resfs_stom(l,n) < 1.0 )                                     &
        transp_or = esoil_surft(l,n) * MIN(1.0, sf_diag%resfs_stom(l,n)        &
                    * (1.0 - resfs(l,n))                                       &
                    / (resfs(l,n) * (1.0 - sf_diag%resfs_stom(l,n))))
      esoil_only_or = esoil_surft(l,n) - transp_or
      transp_layer1_or = MAX(0.0, wt_ext_surft(l,1,n) * esoil_surft(l,n)       &
                             - esoil_only_or)
      IF ( esoil_only_or > 0.0 ) THEN
        esoil_cut_or(l,n) = MAX(0.0, esoil_only_or                             &
                            - MAX(0.0, w_layer1_evap_or(l,mm) / timestep       &
                                       - transp_layer1_or))
        esoil_surft(l,n) = esoil_surft(l,n) - esoil_cut_or(l,n)
      END IF
    END IF
    ecan(i,j) = ecan(i,j) + tile_frac(l,n) * ecan_surft(l,n)
    IF ( .NOT. ((l_flake_model) .AND. (n == lake) .AND. (nsoilt == 1)) ) THEN
      esoil_soilt(i,j,mm) = esoil_soilt(i,j,mm) +                              &
                          tile_frac(l,n) * esoil_surft(l,n)
    END IF
    IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
      sf_diag%et_stom_ij(i,j) = sf_diag%et_stom_ij(i,j) + tile_frac(l,n)       &
                                *sf_diag%et_stom_surft(l,n)
    END IF

    IF ( l_irrig_dmd ) THEN

      ! split esoil_surft into irrigated and non-irrigated fraction
      ! for irrigated fraction, esoil_surft scaled according to
      ! resfs_irr_surft/resfs
      IF ( resfs(l,n) > 0.0 ) THEN
        esoil_irr_surft(l,n) = esoil_surft(l,n) *                              &
                              resfs_irr_surft(l,n) / resfs(l,n)
      ELSE
        esoil_irr_surft(l,n) = esoil_surft(l,n)
      END IF

      ! for non-irrigated fraction, assume total esoil_surft is
      ! linear combination of irrigated and non-irrigated fraction
      IF ( frac_irr_surft(l,n) <= EPSILON(1.0) ) THEN
        ! but when irrigated fraction is (close to) 0
        esoil_nir_surft(l,n) = esoil_surft(l,n)
      ELSE IF ( frac_irr_surft(l,n) < 1.0 ) THEN
        esoil_nir_surft(l,n) = ( esoil_surft(l,n) -                            &
                                frac_irr_surft(l,n) * esoil_irr_surft(l,n) ) / &
                              (1.0 - frac_irr_surft(l,n) )
      ELSE
        esoil_nir_surft(l,n) = 0.0
      END IF

      ! hadrd - because ESOIL_IRR_surft is scaled according to
      ! resfs_irr_surft/resfs, the contribution of the irrigated fraction
      ! *in this tile* may (in some cases) exceed the total tile ESOIL_surft,
      ! and ESOIL_NIR_surft may become negative.
      ! Including the line below prevents this, and gives an ESOIL_NIR_surft
      ! that (at the 1-2 grid boxes where this has been checked) is closer to
      ! ESOIL_surft when irrigation is switched off. However, it may be worth
      ! pointing out that ESOIL_NIR_surft can still turn out to be less than
      ! ESOIL_surft without irrigation.
      esoil_nir_surft(l,n) = MAX( esoil_nir_surft(l,n), 0.0 )

      ! hadrd - (TILE_FRAC*FRAC_IRR_surft) gives value for total grid box, not
      ! the irrigated fraction only to convert to irrigated fraction of total
      ! gridbox, multiply by (TILE_FRAC*FRAC_IRR_surft)/FRAC_IRR
      IF ( frac_irr_soilt(l,mm) > EPSILON(1.0) ) THEN
        esoil_irr_soilt(i,j,mm) = esoil_irr_soilt(i,j,mm) +                    &
                                  tile_frac(l,n) *                             &
                                  frac_irr_surft(l,n) *                        &
                                  esoil_irr_surft(l,n) / frac_irr_soilt(l,mm)
      ELSE
        esoil_irr_soilt(i,j,mm) = 0.0
      END IF

      IF ( frac_irr_soilt(l,mm) > EPSILON(1.0) ) THEN

        ! hadrd - same for non-irrigated fraction
        IF ( 1.0 - frac_irr_soilt(l,mm) > EPSILON(1.0) ) THEN
          esoil_nir_soilt(i,j,mm) = esoil_nir_soilt(i,j,mm) +                  &
                                    tile_frac(l,n) * (1.0 -                    &
                                    frac_irr_surft(l,n)) *                     &
                                    esoil_nir_surft(l,n)                       &
                                    / (1.0 - frac_irr_soilt(l,mm))
        ELSE
          esoil_nir_soilt(i,j,mm) = 0.0
        END IF
      ELSE
        esoil_nir_soilt(i,j,mm) = esoil_soilt(i,j,mm)
      END IF

      ! total smc_soilt is linear combination of smc_soilt in irrig and
      ! non-irrig fraction
      ! hadrd - this could/should be done outside loop over tiles
      IF ( smc_irr_soilt(l,mm) < 0.0 ) smc_irr_soilt(l,mm) = 0.0
      smc_nir_soilt(l,mm) = smc_irr_soilt(l,mm)
      IF ( frac_irr_soilt(l,mm) < 1.0 ) THEN
        smc_nir_soilt(l,mm) = (smc_soilt(l,mm) - frac_irr_soilt(l,mm) *        &
                               smc_irr_soilt(l,mm))                            &
                              /(1.0 - frac_irr_soilt(l,mm))
        ! hadrd - added case where total grid box frac_irr_soilt is 1.0
      ELSE
        smc_nir_soilt(l,mm) = 0.0
      END IF

      IF ( frac_irr_soilt(l,mm) <= EPSILON(1.0) ) THEN
        smc_nir_soilt(l,mm) = smc_soilt(l,mm)
      END IF

      IF ( smc_nir_soilt(l,mm) < 0.0 ) smc_nir_soilt(l,mm) = 0.0
        ! this may not be necessary?

    END IF ! l_irrig_dmd

  END DO !surft_pts
!$OMP END DO
END DO !nsurft

IF ((nsoilt == 1) .AND. (l_flake_model)) THEN
!$OMP DO SCHEDULE(STATIC)
  DO l = 1,land_pts
    IF (non_lake_frac(l) > EPSILON(0.0)) THEN
      j=(land_index(l) - 1) / t_i_length + 1
      i = land_index(l) - (j-1) * t_i_length
      esoil_soilt(i,j,1) = esoil_soilt(i,j,1) / non_lake_frac(l)
    END IF
  END DO
!$OMP END DO
END IF

!-----------------------------------------------------------------------
! Soil evapotranspiration
!-----------------------------------------------------------------------
!$OMP DO SCHEDULE(STATIC)
DO l = 1,land_pts
  j=(land_index(l) - 1) / t_i_length + 1
  i = land_index(l) - (j-1) * t_i_length

  IF ( l_irrig_dmd ) THEN
    IF (nsoilt == 1) THEN
      mm = 1

      ! non-irrigated fraction
      edt = esoil_nir_soilt(i,j,mm) * timestep
      IF ( edt > smc_nir_soilt(l,mm) ) THEN
        DO n = 1,nsurft
          esoil_nir_surft(l,n) = smc_nir_soilt(l,mm) * esoil_nir_surft(l,n)    &
                                 / edt
        END DO
        esoil_nir_soilt(i,j,mm) = smc_nir_soilt(l,mm) / timestep
      END IF

      ! irrigated fraction
      edt = esoil_irr_soilt(i,j,mm) * timestep
      IF ( edt > smc_irr_soilt(l,mm) ) THEN
        DO n = 1,nsurft
          esoil_irr_surft(l,n) = smc_irr_soilt(l,mm) * esoil_irr_surft(l,n)    &
                                  / edt
        END DO
        esoil_irr_soilt(i,j,mm) = smc_irr_soilt(l,mm) / timestep
      END IF

      ! combine irrigated and non-irrigated fractions
      DO n = 1,nsurft
        esoil_surft(l,n) = esoil_nir_surft(l,n)
        IF ( frac_irr_surft(l,n) > EPSILON(1.0) ) THEN
          esoil_surft(l,n) = frac_irr_surft(l,n) * esoil_irr_surft(l,n) +      &
                            (1.0 - frac_irr_surft(l,n) ) * esoil_nir_surft(l,n)
        END IF

        esoil_soilt(i,j,mm) = esoil_nir_soilt(i,j,mm)
        IF ( frac_irr_soilt(l,mm) > EPSILON(1.0) ) THEN
          esoil_soilt(i,j,mm) = frac_irr_soilt(l,mm) * esoil_irr_soilt(i,j,mm) &
                                + (1.0 - frac_irr_soilt(l,mm) ) *              &
                                esoil_nir_soilt(i,j,mm)
        END IF

      END DO
    ELSE

      DO n = 1, nsurft
        mm = n

        ! non-irrigated fraction
        edt = esoil_nir_soilt(i,j,mm) * timestep
        IF ( edt > smc_nir_soilt(l,mm) ) THEN
          esoil_nir_surft(l,n) = smc_nir_soilt(l,mm) * esoil_nir_surft(l,n)    &
                                  / edt
          esoil_nir_soilt(i,j,mm) = smc_nir_soilt(l,mm) / timestep
        END IF

        ! irrigated fraction
        edt = esoil_irr_soilt(i,j,mm) * timestep
        IF ( edt > smc_irr_soilt(l,mm) ) THEN
          esoil_irr_surft(l,n) = smc_irr_soilt(l,mm) * esoil_irr_surft(l,n)    &
                                  / edt
          esoil_irr_soilt(i,j,mm) = smc_irr_soilt(l,mm) / timestep
        END IF

        ! combine irrigated and non-irrigated fractions
        esoil_surft(l,n) = esoil_nir_surft(l,n)
        IF ( frac_irr_surft(l,n) > EPSILON(1.0) ) THEN
          esoil_surft(l,n) = frac_irr_surft(l,n) * esoil_irr_surft(l,n) +      &
                            (1.0 - frac_irr_surft(l,n) ) * esoil_nir_surft(l,n)
        END IF

        esoil_soilt(i,j,mm) = esoil_nir_soilt(i,j,mm)
        IF ( frac_irr_soilt(l,mm) > EPSILON(1.0) ) THEN
          esoil_soilt(i,j,mm) = frac_irr_soilt(l,mm) * esoil_irr_soilt(i,j,mm) &
                                + (1.0 - frac_irr_soilt(l,mm) )                &
                                * esoil_nir_soilt(i,j,mm)
        END IF
      END DO !nsurft

    END IF !nsoilt == 1

  ELSE ! l_irrig_dmd is F

    ! revert to original code

    IF (nsoilt == 1) THEN
      mm = 1

      edt = esoil_soilt(i,j,mm) * timestep
      IF ( edt > smc_soilt(l,mm) ) THEN
        DO n = 1,nsurft
          esoil_surft(l,n) = smc_soilt(l,mm) * esoil_surft(l,n) / edt
          esoil_cut_or(l,n) = smc_soilt(l,mm) * esoil_cut_or(l,n) / edt
          ! The stomatal transpiration diagnostic is part of esoil and is
          ! reduced by the same factor, so TVeg is the water actually taken.
          IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
            sf_diag%et_stom_surft(l,n) = smc_soilt(l,mm)                       &
                                         * sf_diag%et_stom_surft(l,n) / edt
          END IF
        END DO
        IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
          sf_diag%et_stom_ij(i,j) = smc_soilt(l,mm)                            &
                                    * sf_diag%et_stom_ij(i,j) / edt
        END IF
        esoil_soilt(i,j,mm) = smc_soilt(l,mm) / timestep
      END IF

    ELSE

      DO n = 1, nsurft
        mm = n
        edt = esoil_soilt(i,j,mm) * timestep
        IF ( edt > smc_soilt(l,mm) ) THEN
          esoil_surft(l,n) = smc_soilt(l,mm) * esoil_surft(l,n) / edt
          esoil_cut_or(l,n) = smc_soilt(l,mm) * esoil_cut_or(l,n) / edt
          esoil_soilt(i,j,mm) = smc_soilt(l,mm) / timestep
          ! As above: reduce the transpiration diagnostic by the same factor.
          IF (sf_diag%l_et_stom .OR. sf_diag%l_et_stom_surft) THEN
            sf_diag%et_stom_ij(i,j) = sf_diag%et_stom_ij(i,j)                  &
                                      - tile_frac(l,n)                         &
                                      * sf_diag%et_stom_surft(l,n)             &
                                      * (1.0 - smc_soilt(l,mm) / edt)
            sf_diag%et_stom_surft(l,n) = smc_soilt(l,mm)                       &
                                         * sf_diag%et_stom_surft(l,n) / edt
          END IF
        END IF
      END DO !nsurft
    END IF !nsoilt == 1

  END IF ! l_irrig_dmd
END DO
! No NOWAIT: the SINGLE block below reads esoil_surft, esoil_soilt and
! esoil_cut_or at every point, so all threads must have finished the
! soil-supply cap above.
!
! MDK, 22/10/26
!$OMP END DO

!-----------------------------------------------------------------------
! The flux taken from soil moisture: esoil, less the flow out of the
! plant water store when it is on (below).
!
! MDK, 04/11/26
!-----------------------------------------------------------------------
!$OMP SINGLE
esoil_ext(:,:) = esoil_surft(:,:)

! Plant capacitance of the stomatal optimisation (l_som_capacitance, or
! l_som_cuticular_loss): the soil gives the transpiration less the store's
! flow out (store_q, set in sf_stom),
!
!   soil extraction = esoil - MIN(q_store, T),
!
! so soil + plant + atmosphere water is conserved: the store pays part of
! the transpiration (and the leak) and refills from the soil later. The
! store's flow is root uptake, so it is taken from (refill) or left in
! (give) the soil layers with the root weights (store_wt_root, set in
! physiol), not the weights of the whole flux, which include the soil
! evaporation from layer 1.
!
!   1. The store gives at most the transpiration T (the stomatal share of
!      esoil); what it cannot give stays in the store.
!   2. The refills (q_store < 0) and the stomatal transpiration the soil
!      still gives together take at most the water the roots can reach
!      (store_w_root_avail: the water above the closure point, weighted by the
!      root weights). smc_soilt cannot be used here: at night soil_evap
!      gives all the weight to layer 1, so it would hold the top layer only.
!   3. The refill from each layer, added to that layer's extraction
!      without the store, takes at most the layer's unfrozen water
!      (store_w_soil); the refills are cut by the fraction that the most
!      limiting layer can supply.
!
! What is not given or not supplied goes back to the store through
! store_return.
!
! MDK, 12/11/26
IF ( l_store ) THEN
  IF ( ALLOCATED(store_q) ) THEN
    DO n = 1,npft
      DO k = 1,surft_pts(n)
        l = surft_index(k,n)
        ! The stomatal transpiration T (kg m-2 s-1): the stomatal share of
        ! esoil, by conductance (g_stom / g_c), before the Or limit.
        t_stom(l,n) = 0.0
        IF ( resfs(l,n) > EPSILON(1.0) ) THEN
          IF ( sf_diag%resfs_stom(l,n) < 1.0 ) THEN
            t_stom(l,n) = ( esoil_surft(l,n) + esoil_cut_or(l,n) )             &
                          * MIN(1.0, sf_diag%resfs_stom(l,n) * (1.0 - resfs(l,n)) &
                          / (resfs(l,n) * (1.0 - sf_diag%resfs_stom(l,n))))
          ELSE
            t_stom(l,n) = esoil_surft(l,n) + esoil_cut_or(l,n)
          END IF
        END IF
        ! Step 1: the soil gives esoil less the store's flow out, which is at
        ! most T; the rest of the flow out goes back to the store. The water
        ! that fills new xylem (store_q_xyl, l_ximpair_cav_water) is drawn
        ! with the refill.
        esoil_ext(l,n) = esoil_surft(l,n)                                      &
                         - MIN(store_q(l,n), MAX(t_stom(l,n), 0.0))
        IF ( ALLOCATED(store_q_xyl) )                                          &
          esoil_ext(l,n) = esoil_ext(l,n) + store_q_xyl(l,n)
        IF ( store_q(l,n) > MAX(t_stom(l,n), 0.0) )                            &
          CALL store_return( l, n, timestep,                                   &
                                 store_q(l,n) - MAX(t_stom(l,n), 0.0) )
      END DO
    END DO
    ! Step 2: the refills and the stomatal transpiration the soil still
    ! gives (kg m-2 s-1, summed over the tiles) cannot take more than the
    ! water the roots can reach this step; any excess is taken off each
    ! refill in proportion and stays out of the store.
    DO l = 1,land_pts
      sum_q  = 0.0
      sum_t  = 0.0
      w_root = 0.0
      DO n = 1,npft
        sum_q  = sum_q + tile_frac(l,n) * MAX(esoil_ext(l,n) - esoil_surft(l,n), &
                                              0.0)
        sum_t  = sum_t + tile_frac(l,n)                                        &
                 * MAX(t_stom(l,n) - MAX(esoil_surft(l,n) - esoil_ext(l,n), 0.0), &
                       0.0)
        w_root = w_root + tile_frac(l,n) * store_w_root_avail(l,n)
      END DO
      excess = sum_t + sum_q - w_root / timestep
      IF ( excess > 0.0 .AND. sum_q > 0.0 ) THEN
        DO n = 1,npft
          dq_cut = MIN(excess / sum_q, 1.0)                                    &
                   * MAX(esoil_ext(l,n) - esoil_surft(l,n), 0.0)
          IF ( dq_cut > 0.0 ) THEN
            esoil_ext(l,n) = esoil_ext(l,n) - dq_cut
            CALL store_return( l, n, timestep, -dq_cut )
          END IF
        END DO
      END IF
    END DO
    ! Step 3: the refill from each soil layer is at most the layer's
    ! unfrozen water less the rest of its extraction this step.
    DO l = 1,land_pts
      f_lay = 1.0
      DO m = 1,sm_levels
        w_base   = 0.0
        w_give   = 0.0
        w_refill = 0.0
        DO n = 1,nsurft
          IF ( tile_frac(l,n) <= 0.0 ) CYCLE
          IF ( l_flake_model .AND. n == lake ) CYCLE
          w_base = w_base + tile_frac(l,n) * wt_ext_surft(l,m,n)               &
                            * ( esoil_surft(l,n) + esoil_cut_or(l,n) )
          IF ( m == 1 ) w_base = w_base - tile_frac(l,n) * esoil_cut_or(l,n)
          IF ( n <= npft ) THEN
            w_give   = w_give + tile_frac(l,n) * store_wt_root(l,m,n)          &
                       * MAX(esoil_surft(l,n) - esoil_ext(l,n), 0.0)
            w_refill = w_refill + tile_frac(l,n) * store_wt_root(l,m,n)        &
                       * MAX(esoil_ext(l,n) - esoil_surft(l,n), 0.0)
          END IF
        END DO
        excess = w_base - w_give + w_refill - store_w_soil(l,m) / timestep
        IF ( excess > 0.0 .AND. w_refill > 0.0 )                               &
          f_lay = MIN(f_lay, MAX(1.0 - excess / w_refill, 0.0))
      END DO
      IF ( f_lay < 1.0 ) THEN
        DO n = 1,npft
          IF ( tile_frac(l,n) <= 0.0 ) CYCLE
          dq_cut = (1.0 - f_lay) * MAX(esoil_ext(l,n) - esoil_surft(l,n), 0.0)
          IF ( dq_cut > 0.0 ) THEN
            esoil_ext(l,n) = esoil_ext(l,n) - dq_cut
            CALL store_return( l, n, timestep, -dq_cut )
          END IF
        END DO
      END IF
    END DO
  END IF
END IF
!$OMP END SINGLE

!-----------------------------------------------------------------------
! Extraction of water from each layer
!-----------------------------------------------------------------------

DO m = 1,sm_levels
!$OMP DO SCHEDULE(STATIC)
  DO l = 1,land_pts
    ext_soilt(l,:,m) = 0.0
    ext_irr_soilt(l,:,m) = 0.0
  END DO
!$OMP END DO
END DO

! Here we need to do slightly different calculations of ext_soilt depending
! on whether soil tiling is being used. This is to prevent double-counting
! of the tile fraction.

DO m = 1,sm_levels
  DO n = 1,nsurft
    !Set the current soil tile (see notice above)
    IF (nsoilt == 1) THEN
      !There is only 1 soil tile
      mm = 1
      IF ( .NOT. ((l_flake_model) .AND. (n == lake)) ) THEN
!$OMP DO SCHEDULE(STATIC)
        DO k = 1,surft_pts(n)
          l = surft_index(k,n)
          ! With the plant store, the tile's flux esoil is taken with the
          ! flux weights and the store's flow (esoil_ext - esoil) with the
          ! root weights.
          !
          ! MDK, 01/11/26
          IF ( l_store .AND. n <= npft .AND. ALLOCATED(store_wt_root) ) THEN
            ext_soilt(l,mm,m) = ext_soilt(l,mm,m)                              &
                              + tile_frac(l,n) * ( wt_ext_surft(l,m,n)         &
                              * ( esoil_surft(l,n) + esoil_cut_or(l,n) )       &
                              + store_wt_root(l,m,n)                           &
                              * ( esoil_ext(l,n) - esoil_surft(l,n) ) )
          ELSE
            ext_soilt(l,mm,m) = ext_soilt(l,mm,m)                              &
                              + tile_frac(l,n) * wt_ext_surft(l,m,n)           &
                              * ( esoil_ext(l,n) + esoil_cut_or(l,n) )
          END IF
          IF ( m == 1 ) ext_soilt(l,mm,m) = ext_soilt(l,mm,m)                  &
                                            - tile_frac(l,n) * esoil_cut_or(l,n)
        END DO
!$OMP END DO
      END IF
    ELSE ! nsoilt == nsurft
      !Soil tiles map directly on to surface tiles
      mm = n
!$OMP DO SCHEDULE(STATIC)
      DO k = 1,surft_pts(n)
        l = surft_index(k,n)
        ext_soilt(l,mm,m) = ext_soilt(l,mm,m)                                  &
                            + wt_ext_surft(l,m,n)                              &
                            * ( esoil_ext(l,n) + esoil_cut_or(l,n) )
        IF ( m == 1 ) ext_soilt(l,mm,m) = ext_soilt(l,mm,m) - esoil_cut_or(l,n)
      END DO
!$OMP END DO
    END IF !nsoilt
  END DO !nsurft
  IF (nsoilt == 1) THEN
    ! Normalise ext_soilt, excluding irrigated fraction.
    IF (.NOT. l_aggregate) THEN
!$OMP DO SCHEDULE(STATIC)
      DO l = 1,land_pts
        IF (non_irrig_frac(l) > EPSILON(0.0)) THEN
          ext_soilt(l,1,m) = ext_soilt(l,1,m) / non_irrig_frac(l)
        END IF
      END DO
!$OMP END DO
    END IF
    IF (l_flake_model) THEN
      ! Normalise ext_soilt, excluding the lake tile fraction.
!$OMP DO SCHEDULE(STATIC)
      DO l = 1,land_pts
        IF (non_lake_frac(l) > EPSILON(0.0)) THEN
          ext_soilt(l,1,m) = ext_soilt(l,1,m) / non_lake_frac(l)
        END IF
      END DO
!$OMP END DO
    END IF
  END IF
END DO !sm_levels

! Water exchanged with the soil because TRIFFID changed the PFTs' fractions
! on the last TRIFFID step (store_q_frac, plant_water_store_mod): taken from
! (> 0) or given to (< 0) the soil layers with the PFT's root weights, once.
! MDK, 11/12/26
IF ( l_store .AND. ALLOCATED(store_q_frac) .AND.                               &
     ALLOCATED(store_wt_root) ) THEN
  DO n = 1,npft
!$OMP DO SCHEDULE(STATIC)
    DO l = 1,land_pts
      IF ( store_q_frac(l,n) /= 0.0 ) THEN
        DO m = 1,sm_levels
          ext_soilt(l,1,m) = ext_soilt(l,1,m)                                  &
                             + store_wt_root(l,m,n) * store_q_frac(l,n)
        END DO
        store_q_frac(l,n) = 0.0
      END IF
    END DO
!$OMP END DO
  END DO
END IF

! Hydraulic redistribution (l_som_hydraulic_redistribution): the water the
! PFTs' roots move between the soil layers, weighted by each PFT's share of
! the ground (normalised as the extraction above), is added to what each
! layer loses (> 0) or gains (< 0). It adds up to zero over the layers.
! Now that the transpiration, the plant store's refill and soil evaporation
! from each layer are all known, it is scaled down at a point, in every
! layer alike so its sum stays zero, if any layer would otherwise lose more
! than its unfrozen water or gain more than its empty pore space in the
! step.
! MDK, 16/11/26
IF ( l_som_hydraulic_redistribution .AND. nsoilt == 1 ) THEN
  IF ( ALLOCATED(redist_pft) ) THEN
!$OMP DO SCHEDULE(STATIC)
    DO l = 1,land_pts
      redist_scale_gb = 1.0

      DO m = 1,sm_levels
        redist_layer_gb = SUM(tile_frac(l,1:npft) * redist_pft(l,m,1:npft))
        IF ( .NOT. l_aggregate .AND. non_irrig_frac(l) > EPSILON(0.0) )        &
          redist_layer_gb = redist_layer_gb / non_irrig_frac(l)
        IF ( l_flake_model .AND. non_lake_frac(l) > EPSILON(0.0) )             &
          redist_layer_gb = redist_layer_gb / non_lake_frac(l)
        IF ( redist_layer_gb > 0.0 ) THEN
          redist_scale_gb = MIN(redist_scale_gb,                               &
                                MAX(layer_water(l,m) / timestep                &
                                    - ext_soilt(l,1,m), 0.0)                   &
                                / redist_layer_gb)
        ELSE IF ( redist_layer_gb < 0.0 ) THEN
          redist_scale_gb = MIN(redist_scale_gb,                               &
                                MAX(layer_space(l,m) / timestep                &
                                    + ext_soilt(l,1,m), 0.0)                   &
                                / (-redist_layer_gb))
        END IF

      END DO

      DO m = 1,sm_levels
        redist_layer_gb = SUM(tile_frac(l,1:npft) * redist_pft(l,m,1:npft))
        IF ( .NOT. l_aggregate .AND. non_irrig_frac(l) > EPSILON(0.0) )        &
          redist_layer_gb = redist_layer_gb / non_irrig_frac(l)
        IF ( l_flake_model .AND. non_lake_frac(l) > EPSILON(0.0) )             &
          redist_layer_gb = redist_layer_gb / non_lake_frac(l)
        ext_soilt(l,1,m) = ext_soilt(l,1,m) + redist_scale_gb * redist_layer_gb
      END DO

    END DO
!$OMP END DO
  END IF
END IF

! Do similar for irrigation, if required
IF (l_irrig_dmd) THEN
  DO m = 1,sm_levels
    DO n = 1,nsurft

      !Set the current soil tile (see notice above)
      IF (nsoilt == 1) THEN
        !There is only 1 soil tile
        mm = 1
!$OMP DO SCHEDULE(STATIC)
        DO k = 1,surft_pts(n)
          l = surft_index(k,n)
          IF ( frac_irr_soilt(l,mm) > EPSILON(1.0) ) THEN
            ext_irr_soilt(l,mm,m) = ext_irr_soilt(l,mm,m)                      &
                                    + tile_frac(l,n)                           &
                                    * wt_ext_irr_surft(l,m,n)                  &
                                    * esoil_irr_surft(l,n)                     &
                                    * frac_irr_surft(l,n)                      &
                                    / frac_irr_soilt(l,mm)
            !with original code, FRAC_IRR_surft(L,N)/FRAC_IRR(L)
            !is always 1.0 since frac_irr_soilt is the same in all tiles
          END IF
        END DO !surft_pts
!$OMP END DO

      ELSE ! nsoilt == nsurft
        !Soil tiles map directly on to surface tiles
        mm = n
!$OMP DO SCHEDULE(STATIC)
        DO k = 1,surft_pts(n)
          l = surft_index(k,n)
          IF ( frac_irr_soilt(l,mm) > EPSILON(1.0) ) THEN
            ext_irr_soilt(l,mm,m) = ext_irr_soilt(l,mm,m)                      &
                                    + wt_ext_irr_surft(l,m,n)                  &
                                    * esoil_irr_surft(l,n)                     &
                                    * frac_irr_surft(l,n)                      &
                                    / frac_irr_soilt(l,mm)
            !with original code, FRAC_IRR_surft(L,N)/FRAC_IRR(L)
            !is always 1.0 since frac_irr_soilt is the same in all tiles
          END IF
        END DO !surft_pts
!$OMP END DO
      END IF !nsoilt
    END DO !nsurft
  END DO !sm_levels
END IF !l_irrig_dmd

!-----------------------------------------------------------------------
! Calculate increments to surface heat fluxes, moisture fluxes and
! temperatures
!-----------------------------------------------------------------------
!$OMP DO SCHEDULE(STATIC)
DO l = 1,land_pts
  dftl(l) = 0.0
  dfqw(l) = 0.0
END DO
!$OMP END DO

DO n = 1,nsurft
!$OMP DO SCHEDULE(STATIC)
  DO k = 1,surft_pts(n)
    l = surft_index(k,n)
    j=(land_index(l) - 1) / t_i_length + 1
    i = land_index(l) - (j-1) * t_i_length
    rhokh1_prime = 1.0 / ( 1.0 / rhokh_1(l,n)                                  &
                       + r_gamma * dtrdz_1(i,j) )
    diff_lat_htf = (lc + lf) * ei_surft(l,n) + lc * ecan_surft(l,n)            &
                    + lc * esoil_surft(l,n) + lc * elake_surft(l,n)            &
                    - le_surft_old(l,n)
    dtstar = - diff_lat_htf /                                                  &
                ( cp * rhokh1_prime + ashtf_prime_surft(l,n) )
    diff_sens_htf = cp * rhokh1_prime * dtstar
    ftl_surft(l,n) = ftl_surft(l,n) + diff_sens_htf
    tstar_surft(l,n) = tstar_surft(l,n) + dtstar
    dftl(l) = dftl(l) + tile_frac(l,n) * diff_sens_htf
    dfqw(l) = dfqw(l) + tile_frac(l,n) * ( ecan_surft(l,n) +                   &
                  esoil_surft(l,n) + ei_surft(l,n) + elake_surft(l,n)          &
                  - e_surft_old(l,n) )
  END DO
!$OMP END DO
END DO

!-----------------------------------------------------------------------
! Update level 1 temperature and humidity and GBM heat and moisture
! fluxes due to limited moisture availability
!-----------------------------------------------------------------------
!$OMP DO SCHEDULE(STATIC)
DO l = 1,land_pts
  j=(land_index(l) - 1) / t_i_length + 1
  i = land_index(l) - (j-1) * t_i_length
  ftl_1(i,j) = ftl_1(i,j) + fland(l) * dftl(l)
  fqw_1(i,j) = fqw_1(i,j) + fland(l) * dfqw(l)
END DO
!$OMP END DO NOWAIT
!$OMP END PARALLEL

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
RETURN
END SUBROUTINE sf_evap
END MODULE sf_evap_mod
