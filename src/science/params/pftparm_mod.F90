! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
!
! Module holds surface parameters for each Plant Functional Type (but
! not parameters that are only used by TRIFFID OR RED).


! Code Description:
!   Language: FORTRAN 90
!   This code is written to UMDP3 v8.2 programming standards.

MODULE pftparm

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Radiation and albedo parameters.
!-----------------------------------------------------------------------------
INTEGER, ALLOCATABLE ::                                                        &
 orient(:)
                 ! Flag for leaf orientation: 1 for horizontal,
!                    0 for spherical.

REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 albsnc_max(:)                                                                 &
                 ! Snow-covered albedo for large LAI.
,albsnc_min(:)                                                                 &
                 ! Snow-covered albedo for zero LAI.
,albsnf_max(:)                                                                 &
                 ! Snow-free albedo for large LAI.
,albsnf_maxl(:)                                                                &
                 ! Min Snow-free albedo (max LAI) when scaled to obs
,albsnf_maxu(:)                                                                &
                 ! Max Snow-free albedo (max LAI) when scaled to obs
,alnir(:)                                                                      &
                 ! Leaf reflection coefficient for near infra-red.
,alnirl(:)                                                                     &
                 ! lower limit on alnir, when scaled to albedo obs
,alniru(:)                                                                     &
                 ! upper limit on alnir, when scaled to albedo obs
,alpar(:)                                                                      &
                 ! Leaf reflection coefficient for PAR.
,alparl(:)                                                                     &
                 ! lower limit on alpar, when scaled to albedo obs
,alparu(:)                                                                     &
                 ! upper limit on alpar, when scaled to albedo obs
,kext(:)                                                                       &
                 ! Light extinction coefficient - used to
!                    calculate weightings for soil and veg.
,kpar(:)                                                                       &
                 ! PAR Extinction coefficient
!                    (m2 leaf/m2 ground)
,lai_alb_lim(:)                                                                &
!                ! Lower limit on permitted LAI in albedo
,omega(:)                                                                      &
                 ! Leaf scattering coefficient for PAR.
,omegal(:)                                                                     &
                 ! lower limit on omega, when scaled to albedo obs
,omegau(:)                                                                     &
                 ! upper limit on omega, when scaled to albedo obs
,omnir(:)                                                                      &
                 ! Leaf scattering coefficient for near infra-red.
,omnirl(:)                                                                     &
                 ! lower limit on omnir, when scaled to albedo obs
,omniru(:)
                 ! upper limit on omnir, when scaled to albedo obs

!-----------------------------------------------------------------------------
! Parameters for phoyosynthesis and respiration.
!-----------------------------------------------------------------------------
INTEGER, ALLOCATABLE ::                                                        &
 c3(:)                                                                         &
                 ! Flag for C3 types: 1 for C3 Plants,
!                    0 for C4 Plants.
,vcmax_ont_pft(:)
                 ! Vcmax dynamics during ontogeny for this PFT when
                 !  vcmax_ontogeny = 1: 1 on, 0 off (phi 1 and the
                 !  standard leaf drop).
                 ! MDK, 08/12/26

REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 alpha(:)                                                                      &
                 ! Quantum efficiency of photosynthesis
!                    (mol CO2/mol PAR photons).
,can_struct_a(:)                                                               &
                 ! Pinty canopy structure factor corresponding to overhead
                 ! sun (dimensionless)
,dqcrit(:)                                                                     &
                 ! Critical humidity deficit (kg H2O/kg air), used with the
                 ! Jacobs closure.
,f0(:)                                                                         &
                 ! CI/CA for DQ = 0, used with the Jacobs closure.
,fd(:)                                                                         &
                 ! Dark respiration coefficient.
,g1_stomata(:)                                                                 &
                 ! Parameter g1 for the Medlyn et al. (2011) model of
                 ! stomatal conductance (kPa**0.5) - see Eqn.11 of
                 ! doi: 10.1111/j.1365-2486.2012.02790.x.
,kn(:)                                                                         &
                 ! Exponential for N profile in canopy, used with
                 ! can_rad_mod=4, 5 (decay is a function of layers).
,knl(:)                                                                        &
                 ! Decay coefficient for N profile in canopy, used with
                 ! can_rad_mod=6 and 7 (decay is a function of LAI; for the
                 ! two-leaf scheme the extkn of Wang & Leuning 1998).
,neff(:)                                                                       &
                ! Constant relating VCMAX and leaf N (mol/m2/s)
!                   from Schulze et al. 1994
!                   (AMAX = 0.4e-3 * NL  - assuming dry matter is
!                   40% carbon by mass)
!                   and Jacobs 1994:
!                   C3 : VCMAX = 2 * AMAX ;
!                   C4 : VCMAX = AMAX  ..
,nl0(:)                                                                        &
                 ! Top leaf nitrogen concentration
!                    (kg N/kg C).
,nr_nl(:)                                                                      &
                 ! Ratio of root nitrogen concentration to
!                    leaf nitrogen concentration.
,ns_nl(:)                                                                      &
                 ! Ratio of stem nitrogen concentration to
!                    leaf nitrogen concentration.
,r_grow(:)                                                                     &
                 ! Growth respiration fraction.
,tlow(:)                                                                       &
                 ! Lower temperature for photosynthesis (deg C).
,tupp(:)                                                                       &
                 ! Upper temperature for photosynthesis (deg C).
  !---------------------------------------------------------------------------
  ! Parameters for the Farquhar photosynthesis model.
  ! Jmax is the potential rate of electron transport.
  ! Vcmax is the maximum rate of carboxylation of Rubisco.
  !---------------------------------------------------------------------------
,act_jmax(:)                                                                   &
                 ! Activation energy for temperature response of Jmax
                 ! (J mol-1).
,act_vcmax(:)                                                                  &
                 ! Activation energy for temperature response of Vcmax
                 ! (J mol-1).
,alpha_elec(:)                                                                 &
                 ! Quantum yield of electron transport
                 ! (mol electrons/mol PAR photons).
,deact_jmax(:)                                                                 &
                 ! Deactivation energy for temperature response of Jmax
                 ! (J mol-1). This describes the rate of decrease
                 ! above the optimum temperature.
,deact_vcmax(:)                                                                &
                 ! Deactivation energy for temperature response of Vcmax
                 ! and Jmax (J mol-1). This describes the rate of decrease
                 ! above the optimum temperature.
,ds_jmax(:)                                                                    &
                 ! Entropy factor for temperature reponse of Jmax
                 ! (J mol-1 K-1).
,ds_vcmax(:)                                                                   &
                 ! Entropy factor for temperature reponse of Vcmax
                 ! (J mol-1 K-1).
,jv25_ratio(:)
                 ! Ratio of Jmax to Vcmax at 25 deg C
                 ! (mol electrons mol-1 CO2).

!-----------------------------------------------------------------------------
! Parameters for trait physiology
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
hw_sw(:)                                                                       &
                 ! Heart:Stemwood Ratio (kg N/kg N)
,lma(:)                                                                        &
                 ! Leaf mass by area (1/SLA), (kg leaf/ m2)
,nmass(:)                                                                      &
                 ! Leaf nitrogen dry weight (g N/g leaf)
,nr(:)                                                                         &
                 ! Root nitrogen concentration (kg N/kg C)
,nsw(:)                                                                        &
                 ! Stem nitrogen concentration (kg N/kg C)
,q10_leaf(:)                                                                   &
                 ! Factor for leaf respiration.
,rmass(:)                                                                      &
                 ! Root carbon dry weight (kg C/kg root) JBaguley
,vint(:)                                                                       &
                 ! Y intercept of the Narea to Vcmax relationship
                 ! from Kattge et al. (2009)
,vsl(:)
                 ! Slope of the Narea to Vcmax relationship
                 ! from Kattge et al. (2009)

!-----------------------------------------------------------------------------
! Allometric and other parameters.
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 a_wl(:)                                                                       &
                 ! Allometric coefficient relating the target
!                    woody biomass to the leaf area index
!                    (kg C/m2)
,a_ws(:)                                                                       &
                 ! Woody biomass as a multiple of live
!                    stem biomass.
,b_wl(:)                                                                       &
                 ! Allometric exponent relating the target
!                    woody biomass to the leaf area index.
,eta_sl(:)                                                                     &
                 ! Live stemwood coefficient (kg C m-1 (m2 leaf)-1)
                 ! The pipe model: live stemwood (sapwood) eta_sl * h * LAI,
                 !  eta_sl = F * rho * c_w / LA:SA from the leaf area per
                 !  sapwood area, stem form factor, wood density (kg m-3)
                 !  and the wood's carbon fraction c_w (about 0.48). It is
                 !  also the sapwood of the TRIFFID store's ring renewal
                 !  and pipe-model target. lai_bal and the wood depend on
                 !  a_ws * eta_sl only.
                 !
                 !  MDK, 04/11/26
,sigl(:)
                 ! Specific density of leaf carbon
!                    (kg C/m2 leaf).

!-----------------------------------------------------------------------------
! Phenology parameters.
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 dgl_dm(:)                                                                     &
                 ! Rate of change of leaf turnover rate with
!                    moisture availability.
,dgl_dt(:)                                                                     &
                 ! Rate of change of leaf turnover rate with
!                    temperature (/K)
,fsmc_of(:)                                                                    &
                 ! Moisture availability below which leaves
!                    are dropped.
,g_leaf_0(:)                                                                   &
                 ! Minimum turnover rate for leaves (/360days).

,tleaf_of(:)
                 ! Temperature below which leaves are
!                    dropped (K)

!-----------------------------------------------------------------------------
! Parameters for hydrological, thermal and other "physical" characteristics.
!-----------------------------------------------------------------------------
INTEGER, ALLOCATABLE ::                                                        &
 fsmc_mod(:)
                   ! Flag for whether water stress is calculated from,
                   ! available water in layers weighted by root fraction (0),
                   ! available water in root zone (1),
                   ! or
                   ! soil to root resistivity and water potential (2).

LOGICAL, ALLOCATABLE ::                                                        &
 calc_rz_psi(:)
                   ! Flag for wheather the rootzone water potential is
                   ! calculated.

REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 catch0(:)                                                                     &
                 ! Minimum canopy capacity (kg/m2).
,dcatch_dlai(:)                                                                &
                 ! Rate of change of canopy capacity with LAI.
,dust_veg_scj(:)                                                               &
                 ! Dust emission scaling factor for  each PFT
,dz0v_dh(:)                                                                    &
                 ! Rate of change of vegetation roughness
!                    length with height.
,emis_pft(:)                                                                   &
                 !  Surface emissivity
,fsmc_p0(:)                                                                    &
                 ! parameter in calculation of the
                 ! soil moisture at which the plant begins to experience
                 ! water stress
,glmin(:)                                                                      &
                 ! Minimum leaf conductance for H2O (m/s).
,gsoil_f(:)                                                                    &
                 ! Soil evaporation enhancement factor (no units).
,infil_f(:)                                                                    &
                 ! Infiltration enhancement factor.
,min_gl_pft(:)                                                                 & ! JBaguley
                 ! Minimum conductance to H2O (m/s) given to closed stomata
                 ! by the stomatal optimisation: a numerical floor, applied
                 ! as a canopy value in every canopy scheme (not scaled by
                 ! LAI). Physical night-time/cuticular loss is gcuticular
                 ! (l_som_cuticular_loss), per unit leaf area.
,min_rootc_pft(:)                                                              & ! JBaguley
                 ! Minimum root C mass per unit area (kg m-2) for each pft.
                 ! Used when calculating water stress using root resistivity
                 ! and water potential (fsmc_mod(i) == 2).
,psi_close(:)                                                                  &
                 ! soil matric potential (Pa) below which soil moisture
                 ! stress factor fsmc is zero. Should be negative.
,psi_open(:)                                                                   &
                 ! soil matric potential (Pa) above which soil moisture
                 ! stress factor fsmc is one. Should be negative.
,root_psi_crit(:)                                                              & ! JBaguley
                 ! Negative critical root water potential (Pa) above which
                 ! roots detach from soil.
,root_radi_pft(:)                                                              & ! JBaguley
                 ! fine root radius (m)
                 ! Used when calculating water stress using root resistivity
                 ! and water potential (fsmc_mod(i) == 2).
,rootc_density_pft(:)                                                          & ! JBaguley
                 ! root density, (kg m-3) specificaly root mas per unit root
                 ! volume.
                 ! Used when calculating water stress using root resistivity
                 ! and water potential (fsmc_mod(i) == 2).
,rootd_ft(:)                                                                   &
                 ! e-folding depth (m) of the root density.
,rootd_max_ft(:)                                                               &
                 ! Maximum rooting depth (m). Below it there are no roots:
                 !  root_frac sets the root fraction of the layers wholly
                 !  below it to zero, keeps the part of a layer above it,
                 !  and renormalises the fractions to sum to 1. Every use
                 !  of the root profile (water uptake and its weights,
                 !  root-zone psi, soil-to-root conductance, litter input
                 !  by layer) then sees no roots below it. With fsmc_mod =
                 !  1 the roots reach the shallower of rootd_ft and
                 !  rootd_max_ft. Must be > 0; at or below the bottom of
                 !  the soil column it removes no roots (the run warns).
                 !  Unset (< -1e29) = no maximum: roots in every layer, as
                 !  before.
                 !
                 !  MDK, 03/11/26
,z0v(:)                                                                        &
                 ! Specified vegetation roughness length.
!                    used with l_spec_veg_z0 = .true.
,pft_big_leaf_corection_nitrogen_reduction_factor(:)                           &
                 ! Determins shape of nitrogen reduction when moving from the
                 ! top of the canopy to the bottom as a function of leaf area
                 ! index abovethe current height.
,pft_big_leaf_corection_light_atenuation_factor(:)
                 ! Determines the shape of the light attenuation as a
                 ! function of leaf area index above the current height.
                 ! Used to correct the big leaf model for the effect of
                 ! nitrogen reduction on light attenuation.



!-----------------------------------------------------------------------------
! Parameters for ozone damage
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 dfp_dcuo(:)                                                                   &
                 ! Plant type specific O3 sensitivity parameter
                 ! (nmol-1 m2 s).
,fl_o3_ct(:)
                 ! Critical flux of O3 to vegetation (nmol/m2/s).

!-----------------------------------------------------------------------------
! Parameters for BVOC emissions
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 aef(:)                                                                        &
                 ! Acetone Emission Factor (ugC/g/h)
,ci_st(:)                                                                      &
                 ! Internal CO2 partial pressure (Pa)
                 !   at standard conditions
,gpp_st(:)                                                                     &
                 ! Gross primary productivity (KgC/m2/s)
                 !   at standard conditions
,ief(:)                                                                        &
                 ! Isoprene Emission Factor (ugC/g/h)
                 ! See Pacifico et al., (2011) Atm. Chem. Phys.
,mef(:)                                                                        &
                 ! Methanol Emission Factor (ugC/g/h)
,tef(:)
                 ! (Mono-)Terpene Emission Factor (ugC/g/h)

!-----------------------------------------------------------------------------
! Parameters for INFERNO combustion
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 avg_ba(:)                                                                     &
                 ! Average PFT Burnt Area per fire
,ccleaf_min(:)                                                                 &
                 ! Leaf minimum combustion completeness (kg/kg)
,ccleaf_max(:)                                                                 &
                 ! Leaf maximum combustion completeness (kg/kg)
,ccwood_min(:)                                                                 &
                 ! Wood (or Stem) minimum combustion completeness (kg/kg)
,ccwood_max(:)                                                                 &
                 ! Wood (or Stem) maximum combustion completeness (kg/kg)
,fire_mort(:)
                 ! Fire mortality per PFT

!-----------------------------------------------------------------------------
! Parameters for INFERNO emissions
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 fef_bc(:)                                                                     &
                 ! Fire BC Emission Factor (g/kg)
,fef_ch4(:)                                                                    &
                 ! Fire CH4 Emission Factor (g/kg)
,fef_co(:)                                                                     &
                 ! Fire CO Emission Factor (g/kg)
,fef_co2(:)                                                                    &
                 ! Fire CO2 Emission Factor (g/kg)
                 ! See Thonicke et al., (2005,2010)
,fef_nox(:)                                                                    &
                 ! Fire NOx Emission Factor (g/kg)
,fef_oc(:)                                                                     &
                 ! Fire OC Emission Factor (g/kg)
,fef_so2(:)                                                                    &
                 ! Fire SO2 Emission Factor (g/kg)
,fef_c2h4(:)                                                                   &
                 ! Fire C2H4 Emission Factor (g/kg)
,fef_c2h6(:)                                                                   &
                 ! Fire C2H6 Emission Factor (g/kg)
,fef_c3h8(:)                                                                   &
                 ! Fire C2H8 Emission Factor (g/kg)
,fef_hcho(:)                                                                   &
                 ! Fire HCHO Emission Factor (g/kg)
,fef_mecho(:)                                                                  &
                 ! Fire MeCHO Emission Factor (g/kg)
,fef_nh3(:)                                                                    &
                 ! Fire NH3 Emission Factor (g/kg)
,fef_dms(:)
                 ! Fire DMS Emission Factor (g/kg)

!-----------------------------------------------------------------------------
! Parameters for SUGAR
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 sug_grec(:)                                                                   &
                 ! Turnover of structural carbon into NSC (KgC/m2/s)
,sug_g0(:)                                                                     &
                 ! Specific structural C growth rate (KgC/m2/s)
,sug_yg(:)
                 ! Growth yield fraction

!-----------------------------------------------------------------------------
! Parameters for stomatal optimisation model (som)
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 leaf_crit(:)
                 ! Critical value of base som parameter. Used to determin
                 ! the range over which the stomatal optimisation model samples
                 ! the primary leaf parameter.
                 ! Physical meaning is ether:
                 !    -  Minimum possible leaf intercellular carbon (Pa).
                 !       for each set of ci sample points the smallest
                 !       value of ci is the maximum of leaf_crit and the
                 !       CO2 compensation point.
                 !         som_base_parm = 1
                 !    -  leaf critical water potential (Pa),
                 !         som_base_parm = 2
!-----------------------------------------------------------------------------
! Parameters for SOX
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 sox_a(:)                                                                      &
                 ! The shape parameter in the xylem vulnerability curve.
,sox_p50(:)                                                                    &
                 ! Xlem water potential at which xylem hydraulic
                 ! conductance is half its maximum value. (MPa)
,sox_rp_min(:)                                                                 &
                 ! Plant minimum hydraulic resistance. (m2 s MPa/mol)
,ximpair_leaf_weight(:)                                                        &
                 ! kmax-impaired model (pft_xylem_impairment_model = 1):
                 !  weight of the leaf conductance against the root zone
                 !  conductance in the new kmax (0 to 1).
,ximpair_new_kmax_weight(:)                                                    &
                 ! kmax-impaired model: weight of the new kmax against the
                 !  previous one each timestep (0 to 1).
,ximpair_threshold(:)
                 ! kmax-impaired model: conductance loss threshold below which
                 !  no damage is made (mol m-2 s-1 Pa-1, as kmax_pft).
                 !
                 ! MDK, 21/11/26

INTEGER, ALLOCATABLE ::                                                        &
pft_conductance_model(:),                                                      &
                 ! Flag for the xylem conductance model used by the stomatal
                 !  optimisation model.
                 !      1: Cumulative Weibul distribution
                 !           k(psi) = kmax * exp((psi/b)^c)
                 !      2: SOX model
                 !           k(psi) = kmax / (1 + (psi/b)^c)
pft_xylem_impairment_model(:),                                                 &
                 ! Flag for the xylem impairment model used by the stomatal
                 !  optimisation model.
                 !       0: No xylem impairment
                 !       1: kmax-impaired (kmax lowered, Weibull b and c
                 !          refitted)
                 !       2: Trunk-impaired (historic minimum water
                 !          potentials)
                 !       3: Memory-impaired (embolism memory with recovery)
ximpair_psi_driver(:)
                 ! Water potential driving embolism in the memory impairment
                 !  model (pft_xylem_impairment_model = 3).
                 !       1: Leaf water potential
                 !       2: Mean of leaf and root zone water potentials
                 !       3: Root zone water potential
                 !       4: Stem water potential (leaf-side end of the stem
                 !          segment; needs l_som_plant_segments)

REAL(KIND=real_jlslsm), ALLOCATABLE ::                                         &
 kmax_pft(:)                                                                   &
                 ! Maximum xylem conductance (mol m-2 s-1 Pa-1).
,P50(:)                                                                        &
                 ! Water potential at which 50% of the xylem conductance is
                 ! lost (Pa).
,P88(:)                                                                        &
                 ! Water potential at which 88% of the xylem conductance is
                 ! lost (Pa).
,conductance_b_pft(:)                                                              &
                 ! Sensetivity parameter, b, in the xylem conductance model
                 !  (Pa).
                 ! NOTE: This value is not directly input by the user, instead
                 !        it is calculated from the P50 and P88 values in
                 !        ptftparm_io_mod.F90.
,conductance_c_pft(:)                                                              &
                 ! Shape parameter, c, in the xylem conductance model.
                 ! NOTE: This value is not directly input by the user, instead
                 !        it is calculated from the P50 and P88 values in
                 !        ptftparm_io_mod.F90.
,seg_kfac(:,:)                                                                 &
                 ! Root / stem / leaf segments (l_som_plant_segments): segment
                 ! maximum conductance as a multiple of the whole-plant kmax,
                 ! sum(seg_frac) / seg_frac(s), so the three in series give
                 ! kmax when well watered. (npft, 3)
,conductance_b_seg(:,:)                                                        &
,conductance_c_seg(:,:)                                                        &
                 ! Cumulative Weibull b (Pa) and c of each segment, from the
                 ! segment P50/P88 (default: the PFT's P50/P88). (npft, 3)
,lai_ref_k(:)                                                                  &
                 ! kplant_model = 1: reference LAI at which the root and
                 ! stem segment conductances (per unit ground area) are
                 ! kmax_pft * seg_kfac * LAI. <= 0: the TRIFFID balanced LAI
                 ! from canopy height.
                 !
                 ! MDK, 21/10/26
,gcuticular(:)                                                                 &
                 ! Cuticular (minimum) leaf conductance to water vapour, per
                 ! unit leaf area (mmol H2O m-2 s-1), applied as a floor on
                 ! the canopy conductance when l_som_cuticular_loss.
,psi_nsl_onset(:)                                                              &
                 ! Leaf water potential (Pa) below which the nonstomatal
                 ! limitation starts (l_som_nsl). 0 (default) gives Dewar et
                 ! al. (2022) Eqn 3(b); the turgor loss point is an optional
                 ! variant.
,fsmc_q(:)                                                                     &
                 ! Curvature exponent q of the soil moisture stress factor
                 ! of each layer, fsmc = ((x - x_close)/(x_open - x_close))^q
                 ! (fsmc_layer); 1 (default) is the standard linear factor.
,psi_nsl0(:)                                                                   &
                 ! Leaf water potential (Pa) at which the nonstomatal
                 ! limitation reduces photosynthesis to zero (l_som_nsl);
                 ! psi_0 of Dewar et al. (2022). Must be < psi_nsl_onset.
,cmax_a(:)                                                                     &
                 ! CMax stomata (stomata_model = 6; Wolf et al. 2016,
                 ! Anderegg et al. 2018): curvature a of the carbon cost of
                 ! low leaf water potential, Theta = a/2 * psi^2 + b * |psi|
                 ! (umol CO2 m-2 leaf s-1 MPa-2). No default: must be set
                 ! (> 0) for stomata_model = 6.
,cmax_b(:)                                                                     &
                 ! CMax: linear term b of Theta (umol CO2 m-2 s-1 MPa-1).
                 ! Default 0: Sabot et al. (2022, JAMES) found it of low
                 ! influence and hard to constrain.
,cgain_varpi(:)                                                                &
                 ! CGain stomata (stomata_model = 7; Lu et al. 2020): carbon
                 ! cost varpi of losing the whole of the path conductance
                 ! (umol CO2 m-2 leaf s-1). No default: must be set (> 0)
                 ! for stomata_model = 7.
,sl_cica_well_watered(:)                                                       &
                 ! Supply-loss stomata (stomata_model = 9): ci/ca of the
                 ! carbon demand when water is not limiting,
                 ! ci = sl_cica_well_watered * ca (Medlyn with D fixed at
                 ! 1 kPa: ci/ca = g1/(g1 + 1)). In (0, 1); default 0.8.
,psi_vcmax_f(:)                                                                &
                 ! Root-zone water potential (Pa) at which the factor of
                 ! Zhou et al. (2013), f_Zhou, is about a half
                 ! (l_som_vcmax_psi; their psi_f). Capacity there is
                 ! fmin + (1 - fmin) * f_Zhou (psi_vcmax_fmin), so it is about
                 ! halved only without a floor.
,sf_vcmax(:)                                                                   &
                 ! Steepness of that down-regulation (MPa-1).
,or_z0soil_fac(:)                                                              &
                 ! Multiplier on the Or scheme's soil-surface roughness z0soil
                 ! beneath this PFT (l_soil_evap_or; CABLE: 0.01 min(1, LAI) +
                 ! 0.02 min(u*2/g, 1) m). In wet soil the Or resistance is
                 ! ~z0soil / D_vapour (~400 s m-1 at 1 cm), so this sets the
                 ! wet-soil evaporation rate. 1 = CABLE.
,soil_litter_depth(:)                                                          &
                 ! Litter layer depth over the soil (m) for the Or soil
                 ! evaporation scheme (l_soil_evap_or): a vapour diffusion
                 ! resistance depth / DvLitt in series with the soil
                 ! resistance, as CABLE's default-scheme litter (relitt; CABLE
                 ! depth = clitt * 0.003 m per t C ha-1). 0 = none.
,psi_vcmax_fmin(:)                                                             &
                 ! Floor of that down-regulation (-), either shape
                 ! (vcmax_psi_model): f = fmin + (1 - fmin) * f_shape, so
                 ! capacity never falls below fmin (0 = none).
,psi_vcmax_tlp(:)                                                              &
                 ! Leaf turgor loss point (Pa) for the linear shape of that
                 ! down-regulation (vcmax_psi_model = 2): the root-zone water
                 ! potential at which capacity reaches the floor. Unset
                 ! (0) by default; must be set (< 0) for every PFT then.
                 ! MDK, 19/12/26
,cap_stem(:)                                                                   &
                 ! Plant water capacitance of the stomatal optimisation's
                 ! store, per unit leaf area (mol H2O m-2 leaf Pa-1): the
                 ! store's C = cap_stem * L_ref (plant_water_store_mod).
,kcrit_fractional_loss(:)                                                      &
                 ! Critical fractional loss of xylem conductance.
,kcrit(:)                                                                      &
                 ! Critical xylem conductance (mmol m-2 s-1 MPa-1).
                 ! NOTE: This value is not directly input by the user, instead
                 !        it is calculated from kmax_pft and
                 !        kcrit_fractional_loss in ptftparm_io_mod.F90.
                 !         kcrit = kmax_pft * (1-kcrit_fractional_loss)
,psi_crit(:)                                                                  &
                 ! Critical water potential (Pa).
                 ! NOTE: This value is not directly input by the user, instead
                 !        it is calculated from the kcrit and the conductance
                 !        model in ptftparm_io_mod.F90.
,ximpair_lai_min(:)                                                           &
                 ! Xylem impairment (every impairment model): leaf area
                 !  index below which the PFT's canopy is taken to be absent.
                 !  While the leaf area index is below it, the root water
                 !  potential drives the damage in place of the leaf and
                 !  stem, and PLC_pft is the loss at the root water
                 !  potential. <= 0: off (default).
                 !
                 ! MDK, 23/11/26
,ximpair_tau_leaf(:)                                                          &
                 ! Per-segment memory (l_ximpair_seg_memory): e-folding time
                 !  (years of calendar time) of the leaf (leaf and twig)
                 !  segment's loss of conductivity, renewed with the
                 !  leaves: about the leaf lifespan. <= 0: no leaf recovery.
                 !
                 ! MDK, 23/10/26
! TRIFFID storage pool (l_triffid_nsc; Trugman et al. 2018, Ecol. Lett. 21:
! 1552, Table S2). See triffid_nsc_mod.
!
! MDK, 17/10/26
,nsc_flush(:)                                                                 &
                 ! Store capacity C_max in flushes of leaf and fine root,
                 !  C_max = nsc_flush (leaf + root) carbon at the balanced
                 !  LAI. Trugman et al.: enough for two flushes (2).
,nsc_kc(:)                                                                    &
                 ! Michaelis constant of the loading rate as a fraction of
                 !  C_max, W = W_max * C_a / (nsc_kc * C_max + C_a)
                 !  (Trugman et al. k_c = 0.02, of their initial store).
,nsc_reserve_frac(:)                                                          &
                 ! Fraction of C_max that cannot be drawn: the accessible
                 !  store is C_a = C - nsc_reserve_frac * C_max. Trugman et
                 !  al. take a store below 10 % of its initial value as death
                 !  by carbon starvation (0.1); here the carbon deficit then
                 !  passes to TRIFFID, which shrinks the vegetation.
,nsc_tau_load(:)                                                              &
                 ! e-folding time (years) of the running mean of NPP that
                 !  sets the maximum loading rate W_max: the sink the plant
                 !  is adapted to. Trugman et al. hold W_max fixed (set by
                 !  tree size) through recovery; a long window keeps it
                 !  near the pre-drought value.
,nsc_wmax_fac(:)                                                              &
                 ! W_max = nsc_wmax_fac * running-mean NPP (>= 0).
,nsc_g_starv(:)                                                               &
                 ! Carbon-starvation mortality (per 360 days, an area
                 !  disturbance added to g_area in lotka), at the full rate
                 !  when the accessible store is used up, falling linearly
                 !  to 0 at C_a = nsc_kc * C_max (where loading is half its
                 !  maximum). Trugman et al.: death when the store is below
                 !  10 % of its initial value. 0 = off. Needs l_veg_compete.
,hydmort_mu(:)                                                                &
                 ! Hydraulic mortality (l_trif_hydmort): the loss of
                 !  conductance (ximpair_lock) at which half the trees of
                 !  the stand are dead. The stand's lethal thresholds are
                 !  spread logistically about it. ~0.88 (P88) for
                 !  angiosperms, ~0.5-0.6 (P50) for conifers.
                 !
                 !  MDK, 21/10/26
,hydmort_width(:)                                                             &
                 ! Width (in loss of conductance) of the logistic spread of
                 !  lethal thresholds within the stand (l_trif_hydmort).
                 !
                 !  MDK, 21/10/26
,hydmort_plc_bg(:)                                                            &
                 ! Background loss of conductance (native embolism of a
                 !  normal year) that kills no tree (l_trif_hydmort): the
                 !  stand mortality curve starts from 0 there.
                 !
                 !  MDK, 21/10/26
,nsc_psi_turg_full(:)                                                         &
,nsc_psi_turg_zero(:)                                                         &
                 ! Turgor-limited growth sink (MPa): the store releases
                 !  carbon at the full rate with the root zone wetter than
                 !  nsc_psi_turg_full, not at all drier than
                 !  nsc_psi_turg_zero, linear in between (averaged over the
                 !  store period). Set (> -1e29), the release is also
                 !  normalised so that the full store releases W_max.
                 !  Unset = Trugman et al. (2018) release.
,wood_density(:)                                                              &
                 ! Wood density (kg dry mass m-3). Set (> -1e29), it gives
                 !  the water held in the sapwood's conduits for the release
                 !  of water by cavitation (l_ximpair_cav_water).
                 !  MDK, 12/11/26
,rd_r0(:)                                                                     &
                 ! leaf_resp_model 2: the PFT's offset r0 of leaf dark
                 !  respiration at 25 degC (umol CO2 m-2 s-1; Atkin et al.
                 !  2015, Huntingford et al. 2017 Table 2). Unset: -1e30.
                 !  MDK, 15/11/26
,xyl_lumen_frac(:)                                                            &
                 ! Share of the sapwood's volume in the lumens of the
                 !  conduits that embolise (-), for the release of water by
                 !  cavitation (l_ximpair_cav_water), e.g. the vessel lumen
                 !  area over the sapwood area. Unset (< 0): all the wood's
                 !  lumens, 1 - wood_density / 1500.
                 !  MDK, 12/11/26
,leaf_width(:)                                                                 &
                 ! Width of the leaf (m), for its boundary layer
                 !  conductance in the leaf energy balance (l_leaf_temp).
                 !  Unset (< 0): the jules_vegetation value leaf_width.
                 !  MDK, 24/11/26
,vcmax_ont_kd(:)                                                               &
                 ! Vcmax dynamics during ontogeny (vcmax_ontogeny):
                 !  first-order turnover rate of photosynthetic protein
                 !  (d-1; k_d in Detto & Xu 2020, Eqn 4).
,vcmax_ont_t90(:)                                                              &
                 ! vcmax_ontogeny: days from budburst for the leaves to
                 !  reach 90 % of their mature photosynthetic N at the
                 !  reference marginal photosynthesis vcmax_ont_an_ref; it
                 !  sets the synthesis cost curvature a0 (Detto & Xu 2020,
                 !  Eqn 12a).
,vcmax_ont_phi0(:)                                                             &
                 ! vcmax_ontogeny: photosynthetic N of new leaf area, as a
                 !  fraction of the mature leaf's.
,vcmax_ont_chl(:)                                                              &
                 ! vcmax_ontogeny: chlorophyll of the mature top leaf
                 !  (umol m-2).
                 ! MDK, 08/12/26
,nsc_t_grow_zero(:)                                                           &
,nsc_t_grow_full(:)                                                           &
                 ! Cold limit on the growth sink (degC, daily running mean
                 !  air temperature): none colder than nsc_t_grow_zero, full
                 !  warmer than nsc_t_grow_full, linear in between, times
                 !  the turgor factor at each time step. Unset (< -1e29) =
                 !  no cold limit.
,nsc_grow_start_doy(:)                                                         &
,nsc_grow_end_doy(:)                                                           &
                 ! Growing season of the store's growth sink (day of year):
                 !  no growth (store release) before nsc_grow_start_doy or
                 !  from nsc_grow_end_doy to the year end, e.g. winter
                 !  dormancy in a mild climate where the cold limit rarely
                 !  binds. Unset (< -1e29) = no limit on that side.
                 !
                 !  MDK, 20/10/26
,nsc_flush_start_doy(:)                                                        &
,nsc_flush_days(:)                                                             &
                 ! Leaf flush of the TRIFFID store: from day of year
                 !  nsc_flush_start_doy (budburst) the store's release
                 !  starts, and the year's new leaf carbon (g_leaf_0 x leaf
                 !  carbon) is drawn from the store evenly over
                 !  nsc_flush_days days. Unset (< -1e29) = no leaf flush.
                 !
                 !  MDK, 26/10/26
,nsc_overflow_resp(:)                                                          &
                 ! Share of the store carbon above C_max that is respired
                 !  (overflow respiration) instead of going to growth
                 !  (0 = all to growth, the Trugman et al. 2018 form; 1 =
                 !  all respired).
,phen_psi_tlp(:)                                                              &
                 ! l_phen_psi: leaf turgor loss point (MPa), the shedding
                 !  threshold for predawn psi (regrowth above half of it);
                 !  unset (< -1e29) = no drought shedding for the PFT.
,phen_dfbleaf(:)                                                              &
                 ! l_phen_psi: daily change of the leaf biomass factor
                 !  (Xu et al. 2016: 0.05).
,phen_ndays(:)                                                                &
                 ! l_phen_psi: consecutive days below / above the
                 !  thresholds before f_bleaf changes (Xu et al. 2016: 10).
,shed_la50(:)                                                                 &
                 ! l_phen_fuse: plant water status (MPa) at which half the
                 !  full canopy is shed (LA50, Wolfe et al. 2016); unset
                 !  (< -1e29) = no fuse for the PFT.
,shed_la_width(:)                                                             &
                 ! l_phen_fuse: range of the plant water status (MPa) over
                 !  which the canopy goes from full to none.
,shed_fmin(:)                                                                 &
                 ! Smallest share of the full canopy any leaf shedding
                 !  leaves (0-1): the drought (l_phen_psi, l_phen_fuse),
                 !  heat (l_phen_heat) and damage (nsc_damage_response = 1)
                 !  caps and phenol's drought leaf drop. 0 = only the
                 !  floor of 0.01 every cap has.
,ctmax_1h(:)                                                                  &
                 ! l_phen_heat: leaf temperature (degC) at which half the
                 !  leaf area is lost (a damage of 1) in 1 hour;
                 !  unset (< -1e29) = no heat damage for the PFT.
,z_tdt(:)                                                                     &
                 ! l_phen_heat: degrees C per tenfold change in the time to
                 !  a damage of 1.
,tcrit_heat(:)                                                                &
                 ! l_phen_heat: leaf temperature (degC) above which damage
                 !  accrues.
,krep_ref(:)                                                                  &
                 ! l_phen_heat: repair rate at 20 degC (% of a damage of 1
                 !  per minute).
,krep_dec(:)                                                                  &
                 ! l_phen_heat: steepness of the fall in repair with damage.
,krep_t_hi(:)                                                                 &
                 ! l_phen_heat: temperature (K) above which repair is
                 !  deactivated.
,shed_heat_sens(:)                                                            &
                 ! l_phen_heat: share of the leaf area lost to heat that is
                 !  shed (0-1).
,heat_loss_slope(:)                                                           &
                 ! l_phen_heat: steepness of the loss of leaf area with the
                 !  damage, lost = damage**slope / (1 + damage**slope).
,heat_acclim_slope(:)                                                         &
                 ! l_heat_acclim: rise of ctmax_1h and tcrit_heat per degC of
                 !  growth temperature (degC degC-1). The default is the
                 !  value of Zhu et al. (2018, Plant Cell Environ. 41: 1251)
                 !  for the critical temperature of PSII, across species.
,heat_acclim_tref(:)                                                          &
                 ! l_heat_acclim: growth temperature (degC) at which ctmax_1h
                 !  and tcrit_heat were measured; needed for each PFT with
                 !  ctmax_1h set.
                 !
                 ! MDK, 17/12/26
,phen_bb_doy(:)                                                               &
,phen_bb_gdd(:)                                                               &
,phen_bb_tbase(:)                                                             &
,phen_bb_min_days(:)                                                          &
                 ! Budburst for deciduous phenology (phenol): from the
                 !  canopy's autumn fall to its floor until budburst the
                 !  PFT is dormant and phenol does not regrow leaves (no
                 !  regrowth in mild winter spells). Budburst is on day of
                 !  year phen_bb_doy, or when the growing degree-days from
                 !  1 January, the sum of the daily mean air temperature
                 !  above phen_bb_tbase (degC), reach phen_bb_gdd (degC d).
                 !  Leaf fall is the standard cold leaf drop (tleaf_of,
                 !  dgl_dt), except for the first phen_bb_min_days days
                 !  after budburst (0 = from budburst), so cold nights do
                 !  not interrupt the flush or drop a summer canopy. Unset
                 !  (< -1e29) = no budburst gate (standard TRIFFID).
                 !
                 !  MDK, 20/10/26
,phen_sen_pstart(:)                                                           &
                 ! vcmax_ontogeny = 1: day length (h) below which the
                 !  senescence sum accumulates, after the year's longest day.
,phen_sen_tb(:)                                                               &
                 ! vcmax_ontogeny = 1: highest daily mean air temperature
                 !  (degC) at which the senescence sum grows.
,phen_sen_x(:)                                                                &
                 ! vcmax_ontogeny = 1: exponent of (T_b - T) in the daily
                 !  rate.
,phen_sen_y(:)                                                                &
                 ! vcmax_ontogeny = 1: exponent of the photoperiod factor in
                 !  the daily rate (0 = no photoperiod factor).
,phen_sen_fp(:)                                                               &
                 ! vcmax_ontogeny = 1: photoperiod factor, 1 = P / P_start,
                 !  2 = 1 - P / P_start.
,phen_sen_ycrit(:)                                                            &
                 ! vcmax_ontogeny = 1: senescence sum at commitment
                 !  (colouring, Y90 of Delpierre et al. 2009; (degC)**x d).
,phen_sen_fall_days(:)                                                        &
                 ! vcmax_ontogeny = 1: days from commitment until the canopy
                 !  reaches its floor (linear fall).
                 !
                 ! MDK, 08/12/26
,nsc_cmax(:)                                                                  &
                 ! Store capacity C_max (kg C m-2 of the PFT); > 0 sets it
                 !  directly (e.g. from measured NSC concentrations times
                 !  biomass), 0 = nsc_flush * (leaf + root carbon).
                 !
                 !  MDK, 26/10/26
,nsc_xylem_cond_ratio(:)                                                       &
                 ! Ring renewal (stem recovery, l_ximpair_rec_nsc): w_cond, the
                 !  conductance per unit carbon of the new ring relative
                 !  to the mean conducting sapwood (>= 0; default 1, all
                 !  sapwood conducts alike). A measurable anatomical ratio:
                 !  the radial profile of sap flux density (outer rings
                 !  against the sapwood mean) or ring-by-ring specific
                 !  conductivity. The new ring (TRIFFID's gross wood
                 !  production G) renews w_cond * G * dt / X of the stem's
                 !  conductance. 0 makes the rings dilute nothing (a test).
                 !  Ring-porous stems, which conduct mostly in the newest
                 !  earlywood, have w_cond > 1 (there is no separate
                 !  ring-porous scheme).
                 !
                 !  MDK, 26/10/26
,nsc_heartwood_rate(:)                                                         &
                 ! Sapwood pool (l_nsc_sapwood_pool): the share of the
                 !  conducting sapwood that becomes heartwood each year (per
                 !  360-day TRIFFID year, > 0). With TRIFFID's wood turnover
                 !  g_t the sapwood's steady state is C_W * g_t / (this rate +
                 !  g_t), and it holds 1 / (this rate + g_t) years of wood.
                 !  Default 0.025.
                 !
                 !  MDK, 05/11/26
,nsc_grow_thresh(:)                                                            &
                 ! Growth threshold of the TRIFFID store (fraction of C_max,
                 !  0-1): the release for growth draws only on the store
                 !  above nsc_grow_thresh * C_max, so after a deep drawdown the
                 !  store refills before growth resumes (MEDFATE: sapwood
                 !  grows from starch above half its capacity). The reserve
                 !  still pays the deficits and the leaf flush. Unset
                 !  (< -1e29) = the reserve only (no threshold).
                 !
                 !  MDK, 29/10/26
,nsc_sink_days(:)                                                              &
                 ! Sink feedback (l_nsc_sink_feedback): the time (days) over
                 !  which the carbon the turgor limit keeps from growth is
                 !  set against the room left in the store,
                 !
                 !    X    = blocked release * nsc_sink_days / (C_max - store),
                 !    beta = beta_min + (1 - beta_min) * exp(-X^2),
                 !
                 !  so the feedback is 63 % on when the carbon kept from
                 !  growth over nsc_sink_days would fill the room. Default
                 !  240.
                 !
                 !  MDK, 31/10/26
,nsc_sink_beta_min(:)                                                          &
                 ! Sink feedback: the floor beta_min of that factor (0-1),
                 !  the largest cut in capacity being 1 - beta_min. Default
                 !  0.8 (Mahmud et al. 2018 measured a 20-35 % cut).
                 !
                 !  MDK, 31/10/26
,nsc_ring_cond_efold(:)                                                        &
                 ! Ring cohorts (l_nsc_sapwood_rings): the conductivity of a
                 !  ring falls by e with each nsc_ring_cond_efold years of
                 !  age (> 0; age in winters passed), so newer rings conduct
                 !  more; e.g. from the radial profile of sap flux density
                 !  (e-folding depth over mean ring width). Unset (< -1e29)
                 !  = all rings conduct alike.
                 !
                 !  MDK, 05/11/26
,nsc_ring_func_doy(:)                                                          &
                 ! Ring cohorts, ring-porous stem: the day of year (1-366,
                 !  calendar) from which the youngest ring (the year's
                 !  earlywood) conducts; before it the flow goes through the
                 !  older rings and the youngest ring takes no damage. The
                 !  year's ring conducts as new until the calendar year end
                 !  (the earlywood is lost over winter), then by its age.
                 !  The earlywood is not paid from the store ahead of
                 !  growth: the youngest ring holds the wood TRIFFID grows
                 !  from the start of the growing season. Unset (< -1e29) =
                 !  not ring-porous (the youngest ring always conducts).
                 !  Not used with l_nsc_ring_earlywood.
                 !
                 !  MDK, 17/11/26
,nsc_earlywood_carbon_frac(:)                                                  &
                 ! Earlywood and latewood (l_nsc_ring_earlywood): the
                 !  earlywood's share of a full ring's carbon (0-1, both
                 !  ends excluded): its share of the basal-area increment
                 !  (0.37 in Quercus petraea, Fernandez-de-Una et al. 2026)
                 !  weighted by its wood density relative to the ring's.
                 !  The PFT has earlywood and latewood when this is set;
                 !  unset (default): plain rings.
                 !
                 !  MDK, 17/11/26
,nsc_earlywood_cond_frac(:)                                                    &
                 ! Earlywood and latewood (l_nsc_ring_earlywood): the
                 !  earlywood's share of a full new ring's hydraulic
                 !  conductance (0-1); 0.91 in Quercus petraea
                 !  (Fernandez-de-Una et al. 2026). Set it equal to
                 !  nsc_earlywood_carbon_frac for diffuse-porous wood and
                 !  conifers, where earlywood and latewood conduct alike
                 !  per unit carbon. Needed where nsc_earlywood_carbon_frac is
                 !  set.
                 !
                 !  MDK, 17/11/26
,nsc_earlywood_winter_frac(:)                                                  &
                 ! Earlywood and latewood (l_nsc_ring_earlywood): the share
                 !  of the earlywood's conductance kept after its ring's
                 !  first winter (0-1); about 0 in ring-porous wood, whose
                 !  wide earlywood vessels embolise in freeze-thaw (Cochard
                 !  and Tyree 1990), 1 in diffuse-porous wood and conifers.
                 !  Default 1.
                 !
                 !  MDK, 17/11/26
,nsc_earlywood_mature_days(:)
                 ! Earlywood and latewood (l_nsc_ring_earlywood): days over
                 !  which the new earlywood's vessels mature, from the day
                 !  the earlywood starts; its conductance above that of
                 !  latewood rises linearly over them. 0: the earlywood
                 !  conducts at once (default).
                 !
                 !  MDK, 17/11/26

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='PFTPARM'

CONTAINS

!-----------------------------------------------------------------------------
! Helpers for the "unset" PFT parameters of the store, phenology and
! impairment (default -1e30, set > -1e29), and the tests built on them that
! several modules share.
!
! MDK, 24/10/26
!-----------------------------------------------------------------------------
ELEMENTAL LOGICAL FUNCTION is_set( x )
! .TRUE. if x is not the "unset" default (-1e30).
IMPLICIT NONE
REAL(KIND=real_jlslsm), INTENT(IN) :: x
is_set = x > -1.0e29
END FUNCTION is_set

LOGICAL FUNCTION nsc_season_on( n )
! The TRIFFID store's growing season is limited for PFT n (start, end or
! leaf flush day set).
IMPLICIT NONE
INTEGER, INTENT(IN) :: n
nsc_season_on = is_set(nsc_grow_start_doy(n)) .OR.                             &
                is_set(nsc_grow_end_doy(n)) .OR.                               &
                is_set(nsc_flush_start_doy(n))
END FUNCTION nsc_season_on

REAL(KIND=real_jlslsm) FUNCTION nsc_season_start( n )
! The day of year on which the TRIFFID store's growing season starts for
! PFT n: the leaf flush (nsc_flush_start_doy) when it is set, otherwise
! nsc_grow_start_doy (unset, < -1e29, when neither is). The store's release
! and the youngest sapwood ring both start on it.
!
! MDK, 04/11/26
IMPLICIT NONE
INTEGER, INTENT(IN) :: n
nsc_season_start = nsc_grow_start_doy(n)
IF (is_set(nsc_flush_start_doy(n))) nsc_season_start = nsc_flush_start_doy(n)
END FUNCTION nsc_season_start

LOGICAL FUNCTION nsc_limits_on( n )
! Any growth limit of the TRIFFID store is on for PFT n (turgor,
! temperature or season): nsc_turg_acc is then accumulated and dumped.
IMPLICIT NONE
INTEGER, INTENT(IN) :: n
nsc_limits_on = is_set(nsc_psi_turg_zero(n)) .OR.                              &
                is_set(nsc_t_grow_zero(n)) .OR. nsc_season_on(n)
END FUNCTION nsc_limits_on

LOGICAL FUNCTION nsc_in_flush_window( n, doy, n_days )
! Day of year doy is in PFT n's leaf flush window (nsc_flush_start_doy for
! nsc_flush_days days), which may cross the year end (n_days in the year).
IMPLICIT NONE
INTEGER, INTENT(IN) :: n, doy, n_days
nsc_in_flush_window = MODULO(doy - NINT(nsc_flush_start_doy(n)), n_days)     &
                      < NINT(nsc_flush_days(n))
END FUNCTION nsc_in_flush_window

ELEMENTAL FUNCTION seg_rel_k( n, iseg, psi ) RESULT( f )
! Intact conductance of hydraulic segment iseg (1 root, 2 stem, 3 leaf) of
! PFT n at water potential psi (Pa), relative to its maximum: the Weibull
! exp(-(|psi| / b)^c) of conductance_b_seg and conductance_c_seg; 1 for
! psi >= 0.
!
! MDK, 24/10/26
IMPLICIT NONE
INTEGER, INTENT(IN) :: n, iseg
REAL(KIND=real_jlslsm), INTENT(IN) :: psi
REAL(KIND=real_jlslsm) :: f
f = EXP(-( ABS(MIN(psi, 0.0) / conductance_b_seg(n,iseg)) )                    &
        **conductance_c_seg(n,iseg))
END FUNCTION seg_rel_k

ELEMENTAL FUNCTION pft_rel_k( n, psi ) RESULT( f )
! Intact conductance of PFT n's whole plant at water potential psi (Pa),
! relative to its maximum, from the PFT curve (conductance_b_pft and
! conductance_c_pft):
!
!   pft_conductance_model 1 (Weibull): exp(-(|psi| / b)^c)
!   pft_conductance_model 2 (SOX):     1 / (1 + (psi / b)^c)
!
! 1 for psi >= 0 and for any other conductance model.
!
! MDK, 16/11/26
IMPLICIT NONE
INTEGER, INTENT(IN) :: n
REAL(KIND=real_jlslsm), INTENT(IN) :: psi
REAL(KIND=real_jlslsm) :: f
f = 1.0
IF ( pft_conductance_model(n) == 1 ) THEN
  f = EXP(-( ABS(MIN(psi, 0.0) / conductance_b_pft(n)) )                      &
          **conductance_c_pft(n))
ELSE IF ( pft_conductance_model(n) == 2 ) THEN
  f = 1.0 / ( 1.0 + ( MIN(psi, 0.0) / conductance_b_pft(n) )                  &
              **conductance_c_pft(n) )
END IF
END FUNCTION pft_rel_k

SUBROUTINE pftparm_alloc(npft)

USE missing_data_mod, ONLY: imdi, rmdi

!No USE statements other than Dr Hook
USE parkind1,    ONLY: jprb, jpim
USE yomhook,     ONLY: lhook, dr_hook

IMPLICIT NONE

!Arguments
INTEGER, INTENT(IN) :: npft

INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
REAL(KIND=jprb)               :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='PFTPARM_ALLOC'

!End of header

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

!  ====pftparm module common====

! Radiation and albedo parameters.
ALLOCATE( albsnc_max(npft))
ALLOCATE( albsnc_min(npft))
ALLOCATE( albsnf_max(npft))
ALLOCATE( albsnf_maxl(npft))
ALLOCATE( albsnf_maxu(npft))
ALLOCATE( alnir(npft))
ALLOCATE( alnirl(npft))
ALLOCATE( alniru(npft))
ALLOCATE( alpar(npft))
ALLOCATE( alparl(npft))
ALLOCATE( alparu(npft))
ALLOCATE( kext(npft))
ALLOCATE( kpar(npft))
ALLOCATE( lai_alb_lim(npft))
ALLOCATE( omega(npft))
ALLOCATE( omegal(npft))
ALLOCATE( omegau(npft))
ALLOCATE( omnir(npft))
ALLOCATE( omnirl(npft))
ALLOCATE( omniru(npft))
ALLOCATE( orient(npft))

orient(:)       = imdi
albsnc_max(:)   = rmdi
albsnc_min(:)   = rmdi
albsnf_max(:)   = rmdi
albsnf_maxl(:)  = rmdi
albsnf_maxu(:)  = rmdi
alnir(:)        = rmdi
alnirl(:)       = rmdi
alniru(:)       = rmdi
alpar(:)        = rmdi
alparl(:)       = rmdi
alparu(:)       = rmdi
kext(:)         = rmdi
kpar(:)         = rmdi
lai_alb_lim(:)  = rmdi
omega(:)        = rmdi
omegal(:)       = rmdi
omegau(:)       = rmdi
omnir(:)        = rmdi
omnirl(:)       = rmdi
omniru(:)       = rmdi

! Photosynthesis and respiration parameters
ALLOCATE( act_jmax(npft))
ALLOCATE( act_vcmax(npft))
ALLOCATE( alpha(npft))
ALLOCATE( alpha_elec(npft))
ALLOCATE( c3(npft))
ALLOCATE( vcmax_ont_pft(npft))   ! MDK, 08/12/26
ALLOCATE( can_struct_a(npft))
ALLOCATE( deact_jmax(npft))
ALLOCATE( deact_vcmax(npft))
ALLOCATE( dqcrit(npft))
ALLOCATE( ds_jmax(npft))
ALLOCATE( ds_vcmax(npft))
ALLOCATE( f0(npft))
ALLOCATE( fd(npft))
ALLOCATE( g1_stomata(npft))
ALLOCATE( jv25_ratio(npft))
ALLOCATE( kn(npft))
ALLOCATE( knl(npft))
ALLOCATE( neff(npft))
ALLOCATE( nl0(npft))
ALLOCATE( nr_nl(npft))
ALLOCATE( ns_nl(npft))
ALLOCATE( r_grow(npft))
ALLOCATE( tlow(npft))
ALLOCATE( tupp(npft))

c3(:)           = imdi
vcmax_ont_pft(:) = 1   ! MDK, 08/12/26
act_jmax(:)     = rmdi
act_vcmax(:)    = rmdi
alpha(:)        = rmdi
alpha_elec(:)   = rmdi
can_struct_a(:) = rmdi
deact_jmax(:)   = rmdi
deact_vcmax(:)  = rmdi
dqcrit(:)       = rmdi
ds_jmax(:)      = rmdi
ds_vcmax(:)     = rmdi
f0(:)           = rmdi
fd(:)           = rmdi
g1_stomata(:)   = rmdi
jv25_ratio(:)   = rmdi
kn(:)           = rmdi
knl(:)          = rmdi
neff(:)         = rmdi
nl0(:)          = rmdi
nr_nl(:)        = rmdi
ns_nl(:)        = rmdi
r_grow(:)       = rmdi
tlow(:)         = rmdi
tupp(:)         = rmdi

! Traint physiology parameters
ALLOCATE( hw_sw(npft))
ALLOCATE( lma(npft))
ALLOCATE( nmass(npft))
ALLOCATE( nr(npft))
ALLOCATE( nsw(npft))
ALLOCATE( q10_leaf(npft))
ALLOCATE( rmass(npft))
ALLOCATE( vint(npft))
ALLOCATE( vsl(npft))

hw_sw(:)        = rmdi
lma(:)          = rmdi
nmass(:)        = rmdi
nr(:)           = rmdi
nsw(:)          = rmdi
q10_leaf(:)     = rmdi
rmass(:)        = 0.49 !JBaguley
vint(:)         = rmdi
vsl(:)          = rmdi

! Allometric parameters
ALLOCATE( a_wl(npft))
ALLOCATE( a_ws(npft))
ALLOCATE( b_wl(npft))
ALLOCATE( eta_sl(npft))
ALLOCATE( sigl(npft))

a_wl(:)         = rmdi
a_ws(:)         = rmdi
b_wl(:)         = rmdi
eta_sl(:)       = rmdi
sigl(:)         = rmdi

! Phenology parameters
ALLOCATE( dgl_dm(npft))
ALLOCATE( dgl_dt(npft))
ALLOCATE( fsmc_of(npft))
ALLOCATE( g_leaf_0(npft))
ALLOCATE( tleaf_of(npft))

dgl_dm(:)       = rmdi
dgl_dt(:)       = rmdi
fsmc_of(:)      = rmdi
g_leaf_0(:)     = rmdi
tleaf_of(:)     = rmdi

! Hydrological parameters
ALLOCATE( calc_rz_psi(npft)) ! JBaguley
ALLOCATE( catch0(npft))
ALLOCATE( dcatch_dlai(npft))
ALLOCATE( dust_veg_scj(npft))
ALLOCATE( dz0v_dh(npft))
ALLOCATE( emis_pft(npft))
ALLOCATE( fsmc_mod(npft))
ALLOCATE( fsmc_p0(npft))
ALLOCATE( glmin(npft))
ALLOCATE( gsoil_f(npft))
ALLOCATE( infil_f(npft))
ALLOCATE( min_rootc_pft(npft)) ! JBaguley
ALLOCATE( min_gl_pft(npft)) ! JBaguley
ALLOCATE( psi_close(npft))
ALLOCATE( psi_open(npft))
ALLOCATE( root_psi_crit(npft))  ! JBaguley
ALLOCATE( root_radi_pft(npft))  ! JBaguley
ALLOCATE( rootc_density_pft(npft))  ! JBaguley
ALLOCATE( rootd_ft(npft))
ALLOCATE( rootd_max_ft(npft))   ! MDK, 03/11/26
ALLOCATE( z0v(npft))
ALLOCATE( pft_big_leaf_corection_nitrogen_reduction_factor(npft))

fsmc_mod(:)     = imdi
catch0(:)       = rmdi
dcatch_dlai(:)  = rmdi
dust_veg_scj(:) = rmdi
dz0v_dh(:)      = rmdi
emis_pft(:)     = rmdi
fsmc_p0(:)      = rmdi
glmin(:)        = rmdi
gsoil_f(:)      = rmdi
infil_f(:)      = rmdi
psi_close(:)    = rmdi
psi_open(:)     = rmdi
rootd_ft(:)     = rmdi
rootd_max_ft(:) = -1.0e30   ! MDK, 03/11/26
z0v(:)          = rmdi
calc_rz_psi(:)       = .FALSE. ! JBaguley
min_gl_pft(:)        = 1.0e-9 ! numerical floor, see above
min_rootc_pft(:)     = 1.0 ! JBaguley M.Williams etal 2001
root_psi_crit(:)     =-0.1e6 ! JBaguley
root_radi_pft(:)     = 0.29e-3 ! Bonan et al. 2014 (Williams 2001: 0.0005)
rootc_density_pft(:) = 0.31e3  ! Bonan et al. 2014 (Williams 2001: 0.5e3)
pft_big_leaf_corection_nitrogen_reduction_factor(:) = 1.0

! Ozone damage parameters
ALLOCATE( dfp_dcuo(npft))
ALLOCATE( fl_o3_ct(npft))

dfp_dcuo(:) = rmdi
fl_o3_ct(:) = rmdi

! BVOC emission parameters
ALLOCATE( aef(npft))
ALLOCATE( ci_st(npft))
ALLOCATE( gpp_st(npft))
ALLOCATE( ief(npft))
ALLOCATE( mef(npft))
ALLOCATE( tef(npft))

aef(:)    = rmdi
ci_st(:)  = rmdi
gpp_st(:) = rmdi
ief(:)    = rmdi
mef(:)    = rmdi
tef(:)    = rmdi

! INFERNO combustion parameters
ALLOCATE( avg_ba(npft))
ALLOCATE( ccleaf_min(npft))
ALLOCATE( ccleaf_max(npft))
ALLOCATE( ccwood_min(npft))
ALLOCATE( ccwood_max(npft))
ALLOCATE( fire_mort(npft))

avg_ba(:)     = rmdi
ccleaf_min(:) = rmdi
ccleaf_max(:) = rmdi
ccwood_min(:) = rmdi
ccwood_max(:) = rmdi
fire_mort(:)  = rmdi

! INFERNO emission parameters
ALLOCATE( fef_bc(npft))
ALLOCATE( fef_ch4(npft))
ALLOCATE( fef_co(npft))
ALLOCATE( fef_co2(npft))
ALLOCATE( fef_nox(npft))
ALLOCATE( fef_oc(npft))
ALLOCATE( fef_so2(npft))
ALLOCATE( fef_c2h4(npft))
ALLOCATE( fef_c2h6(npft))
ALLOCATE( fef_c3h8(npft))
ALLOCATE( fef_mecho(npft))
ALLOCATE( fef_hcho(npft))
ALLOCATE( fef_nh3(npft))
ALLOCATE( fef_dms(npft))

fef_bc(:)   = rmdi
fef_ch4(:)  = rmdi
fef_co(:)   = rmdi
fef_co2(:)  = rmdi
fef_nox(:)  = rmdi
fef_oc(:)   = rmdi
fef_so2(:)  = rmdi
fef_c2h4(:) = rmdi
fef_c2h6(:) = rmdi
fef_c3h8(:) = rmdi
fef_mecho(:)= rmdi
fef_hcho(:) = rmdi
fef_nh3(:)  = rmdi
fef_dms(:)  = rmdi

! SUGAR parameters
ALLOCATE( sug_grec(npft))
ALLOCATE( sug_g0(npft))
ALLOCATE( sug_yg(npft))

sug_grec(:) = rmdi
sug_g0(:)   = rmdi
sug_yg(:)   = rmdi

! SOM parameters
ALLOCATE( leaf_crit(npft))
ALLOCATE( pft_conductance_model(npft))
ALLOCATE( pft_xylem_impairment_model(npft))
ALLOCATE( kcrit_fractional_loss(npft))
ALLOCATE( kcrit(npft))
ALLOCATE( psi_crit(npft))
ALLOCATE( kmax_pft(npft))
ALLOCATE( P50(npft))
ALLOCATE( P88(npft))
ALLOCATE( conductance_b_pft(npft))
ALLOCATE( conductance_c_pft(npft))
ALLOCATE( ximpair_psi_driver(npft))
ALLOCATE( seg_kfac(npft,3))
ALLOCATE( lai_ref_k(npft))
ALLOCATE( gcuticular(npft))
ALLOCATE( psi_nsl_onset(npft))
ALLOCATE( psi_nsl0(npft))
ALLOCATE( cmax_a(npft))
ALLOCATE( cmax_b(npft))
ALLOCATE( cgain_varpi(npft))
ALLOCATE( sl_cica_well_watered(npft))
ALLOCATE( fsmc_q(npft))
ALLOCATE( psi_vcmax_f(npft))
ALLOCATE( sf_vcmax(npft))
ALLOCATE( psi_vcmax_fmin(npft))
ALLOCATE( psi_vcmax_tlp(npft))
ALLOCATE( soil_litter_depth(npft))
ALLOCATE( or_z0soil_fac(npft))
ALLOCATE( cap_stem(npft))
ALLOCATE( conductance_b_seg(npft,3))
ALLOCATE( conductance_c_seg(npft,3))
ALLOCATE( ximpair_tau_leaf(npft))
ALLOCATE( ximpair_lai_min(npft))
! MDK, 17/10/26
ALLOCATE( nsc_flush(npft))
ALLOCATE( nsc_kc(npft))
ALLOCATE( nsc_reserve_frac(npft))
ALLOCATE( nsc_tau_load(npft))
ALLOCATE( nsc_wmax_fac(npft))
ALLOCATE( nsc_g_starv(npft))
ALLOCATE( hydmort_mu(npft))
ALLOCATE( hydmort_width(npft))
ALLOCATE( hydmort_plc_bg(npft))
ALLOCATE( nsc_psi_turg_full(npft))
ALLOCATE( nsc_psi_turg_zero(npft))
ALLOCATE( wood_density(npft))
ALLOCATE( xyl_lumen_frac(npft))
ALLOCATE( leaf_width(npft))
ALLOCATE( vcmax_ont_kd(npft), vcmax_ont_t90(npft), vcmax_ont_phi0(npft),       &
          vcmax_ont_chl(npft))
ALLOCATE( rd_r0(npft))
ALLOCATE( nsc_t_grow_zero(npft))
ALLOCATE( nsc_t_grow_full(npft))
ALLOCATE( nsc_grow_start_doy(npft))
ALLOCATE( nsc_grow_end_doy(npft))
ALLOCATE( nsc_flush_start_doy(npft))
ALLOCATE( nsc_flush_days(npft))
ALLOCATE( nsc_overflow_resp(npft))
ALLOCATE( nsc_cmax(npft))
ALLOCATE( nsc_xylem_cond_ratio(npft))   ! MDK, 25/10/26
ALLOCATE( nsc_heartwood_rate(npft))   ! MDK, 29/10/26
ALLOCATE( nsc_grow_thresh(npft))   ! MDK, 29/10/26
ALLOCATE( nsc_sink_days(npft))   ! MDK, 31/10/26
ALLOCATE( nsc_sink_beta_min(npft))   ! MDK, 31/10/26
ALLOCATE( nsc_ring_cond_efold(npft))   ! MDK, 30/10/26
ALLOCATE( nsc_ring_func_doy(npft))   ! MDK, 31/10/26
ALLOCATE( nsc_earlywood_carbon_frac(npft))   ! MDK, 17/11/26
ALLOCATE( nsc_earlywood_cond_frac(npft))   ! MDK, 17/11/26
ALLOCATE( nsc_earlywood_winter_frac(npft))   ! MDK, 17/11/26
ALLOCATE( nsc_earlywood_mature_days(npft))   ! MDK, 17/11/26
ALLOCATE( phen_psi_tlp(npft))
ALLOCATE( phen_dfbleaf(npft))
ALLOCATE( phen_ndays(npft))
ALLOCATE( shed_la50(npft), shed_la_width(npft), shed_fmin(npft))
ALLOCATE( ctmax_1h(npft), z_tdt(npft), tcrit_heat(npft))
ALLOCATE( krep_ref(npft), krep_dec(npft), krep_t_hi(npft))
ALLOCATE( shed_heat_sens(npft), heat_loss_slope(npft))
ALLOCATE( heat_acclim_slope(npft), heat_acclim_tref(npft))
ALLOCATE( phen_bb_doy(npft))
ALLOCATE( phen_bb_gdd(npft))
ALLOCATE( phen_bb_tbase(npft))
ALLOCATE( phen_bb_min_days(npft))
ALLOCATE( phen_sen_pstart(npft), phen_sen_tb(npft), phen_sen_x(npft),       &
          phen_sen_y(npft), phen_sen_fp(npft), phen_sen_ycrit(npft),          &
          phen_sen_fall_days(npft))

leaf_crit(:) = 0.0
pft_conductance_model(:) = 0
pft_xylem_impairment_model(:) = 0
kcrit_fractional_loss(:) = 0.95
! NOTE: kcrit is calculated in ptftparm_io_mod.F90 using
!        kmax_pft * kcrit_fractional_loss.
kcrit(:) = 0.0
! NOTE: psi_crit is calculated in ptftparm_io_mod.F90
psi_crit(:) = 0.0
kmax_pft(:) = 0.0
P50(:) = 0.0
P88(:) = 0.0
! NOTE: conductance_b_pft and conductance_c_pft are calculated in ptftparm_io_mod.F90
!        using the P50 and P88 values and the choice of conductance model.
conductance_b_pft(:) = 1.0
conductance_c_pft(:) = 1.0
ximpair_psi_driver(:) = 1
seg_kfac(:,:) = 1.0
lai_ref_k(:) = 0.0
gcuticular(:) = 3.0
psi_nsl_onset(:) = 0.0
psi_nsl0(:) = -3.0e6
cmax_a(:) = 0.0
cmax_b(:) = 0.0
cgain_varpi(:) = 0.0
sl_cica_well_watered(:) = 0.8
fsmc_q(:) = 1.0
psi_vcmax_f(:) = -2.0e6
sf_vcmax(:) = 2.0
psi_vcmax_fmin(:) = 0.0
psi_vcmax_tlp(:) = 0.0
soil_litter_depth(:) = 0.0
or_z0soil_fac(:) = 1.0
cap_stem(:) = 3000.0e-9
conductance_b_seg(:,:) = 1.0
conductance_c_seg(:,:) = 1.0
ximpair_tau_leaf(:) = 0.0
ximpair_lai_min(:) = 0.0
! MDK, 17/10/26
nsc_flush(:) = 2.0
nsc_kc(:) = 0.02
nsc_reserve_frac(:) = 0.1
nsc_tau_load(:) = 5.0
nsc_wmax_fac(:) = 1.0
nsc_g_starv(:) = 0.0
hydmort_mu(:) = 0.88
hydmort_width(:) = 0.08
hydmort_plc_bg(:) = 0.1
nsc_psi_turg_full(:) = -1.0e30
nsc_psi_turg_zero(:) = -1.0e30
wood_density(:) = -1.0e30
xyl_lumen_frac(:) = -1.0
leaf_width(:) = -1.0
vcmax_ont_kd(:) = 0.03
vcmax_ont_t90(:) = 50.0
vcmax_ont_phi0(:) = 0.1
vcmax_ont_chl(:) = 450.0
rd_r0(:) = -1.0e30
nsc_t_grow_zero(:) = -1.0e30
nsc_t_grow_full(:) = -1.0e30
nsc_grow_start_doy(:) = -1.0e30
nsc_grow_end_doy(:) = -1.0e30
nsc_flush_start_doy(:) = -1.0e30
nsc_flush_days(:) = 45.0
nsc_overflow_resp(:) = 0.0
nsc_cmax(:) = 0.0
nsc_xylem_cond_ratio(:) = 1.0   ! MDK, 25/10/26
nsc_heartwood_rate(:) = 0.025   ! MDK, 30/10/26
nsc_grow_thresh(:) = -1.0e30   ! MDK, 29/10/26
nsc_sink_days(:) = 240.0   ! MDK, 31/10/26
nsc_sink_beta_min(:) = 0.8   ! MDK, 31/10/26
nsc_ring_cond_efold(:) = -1.0e30   ! MDK, 30/10/26
nsc_ring_func_doy(:) = -1.0e30   ! MDK, 31/10/26
nsc_earlywood_carbon_frac(:) = -1.0e30   ! MDK, 17/11/26
nsc_earlywood_cond_frac(:) = -1.0e30   ! MDK, 17/11/26
nsc_earlywood_winter_frac(:) = 1.0   ! MDK, 17/11/26
nsc_earlywood_mature_days(:) = 0.0   ! MDK, 17/11/26
phen_psi_tlp(:) = -1.0e30
phen_dfbleaf(:) = 0.05
phen_ndays(:) = 10.0
shed_la50(:) = -1.0e30
shed_la_width(:) = 3.0
shed_fmin(:) = 0.0
ctmax_1h(:) = -1.0e30
z_tdt(:) = 4.0
tcrit_heat(:) = 40.0
krep_ref(:) = 0.01
krep_dec(:) = 10.0
krep_t_hi(:) = 300.15
shed_heat_sens(:) = 1.0
heat_loss_slope(:) = 1.0
heat_acclim_slope(:) = 0.34
heat_acclim_tref(:) = -1.0e30
phen_bb_doy(:) = -1.0e30
phen_bb_gdd(:) = -1.0e30
phen_bb_tbase(:) = 0.0
phen_bb_min_days(:) = 0.0
! One-way senescence: Delpierre et al. (2009, Table 3) generic deciduous
! broadleaf set, for species without their own.
! MDK, 08/12/26
phen_sen_pstart(:) = 12.5
phen_sen_tb(:) = 28.5
phen_sen_x(:) = 2.0
phen_sen_y(:) = 2.0
phen_sen_fp(:) = 1.0
phen_sen_ycrit(:) = 8268.0
phen_sen_fall_days(:) = 18.0

! SOX parameters
ALLOCATE( sox_a(npft))
ALLOCATE( sox_p50(npft))
ALLOCATE( sox_rp_min(npft))
ALLOCATE( ximpair_leaf_weight(npft))      ! MDK, 21/11/26
ALLOCATE( ximpair_new_kmax_weight(npft))  ! MDK, 21/11/26
ALLOCATE( ximpair_threshold(npft))        ! MDK, 21/11/26

sox_a(:)      = rmdi
sox_p50(:)    = rmdi
sox_rp_min(:) = rmdi
ximpair_leaf_weight(:)     = rmdi   ! MDK, 21/11/26
ximpair_new_kmax_weight(:) = rmdi   ! MDK, 21/11/26
ximpair_threshold(:)       = rmdi   ! MDK, 21/11/26

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)
RETURN
END SUBROUTINE pftparm_alloc


SUBROUTINE print_nlist_jules_pftparm()

USE jules_print_mgr, ONLY: jules_print

IMPLICIT NONE

CHARACTER(LEN=50000) :: lineBuffer

CALL jules_print('pftparm',                                                    &
    'Contents of namelist jules_pftparm')

#if !defined(UM_JULES)
WRITE(lineBuffer,*)' fsmc_mod = ',fsmc_mod
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' psi_close = ',psi_close
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' psi_open = ',psi_open
CALL jules_print('pftparm',lineBuffer)
#endif


WRITE(lineBuffer,*)' a_wl = ',a_wl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' a_ws = ',a_ws
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' act_jmax = ',act_jmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' act_vcmax = ',act_vcmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' aef = ',aef
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' albsnc_max = ',albsnc_max
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' albsnc_min = ',albsnc_min
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' albsnf_max = ',albsnf_max
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' alpha = ',alpha
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' alpha_elec = ',alpha_elec
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' alnir = ',alnir
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' alpar = ',alpar
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' avg_ba = ',avg_ba
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' b_wl = ',b_wl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' c3 = ',c3
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' can_struct_a = ',can_struct_a
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' catch0 = ',catch0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ccleaf_max = ',ccleaf_max
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ccleaf_min = ',ccleaf_min
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ccwood_max = ',ccwood_max
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ccwood_min = ',ccwood_min
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ci_st = ',ci_st
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' dcatch_dlai = ',dcatch_dlai
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' deact_vcmax = ',deact_jmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' deact_vcmax = ',deact_vcmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' dfp_dcuo = ',dfp_dcuo
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' dgl_dm = ',dgl_dm
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' dgl_dt = ',dgl_dt
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' dqcrit = ',dqcrit
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ds_jmax = ',ds_jmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ds_vcmax = ',ds_vcmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' dust_veg_scj = ',dust_veg_scj
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' dz0v_dh = ',dz0v_dh
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' emis_pft = ',emis_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' eta_sl = ',eta_sl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' f0 = ',f0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fd = ',fd
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_bc = ',fef_bc
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_ch4 = ',fef_ch4
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_co = ',fef_co
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_co2 = ',fef_co2
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_nox = ',fef_nox
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_oc = ',fef_oc
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_so2 = ',fef_so2
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_c2h4 = ',fef_c2h4
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_c2h6 = ',fef_c2h6
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_c3h8 = ',fef_c3h8
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_hcho = ',fef_hcho
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_mecho = ',fef_mecho
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_nh3 = ',fef_nh3
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fef_dms = ',fef_dms
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fire_mort = ',fire_mort
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fl_o3_ct = ',fl_o3_ct
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fsmc_of = ',fsmc_of
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fsmc_p0 = ',fsmc_p0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sug_g0 = ',sug_g0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' g1_stomata = ',g1_stomata
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' g_leaf_0 = ',g_leaf_0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' glmin = ',glmin
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' gpp_st = ',gpp_st
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sug_grec = ',sug_grec
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' gsoil_f = ',gsoil_f
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' hw_sw = ',hw_sw
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ief = ',ief
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' infil_f = ',infil_f
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' jv25_ratio = ',jv25_ratio
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' kext = ',kext
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' kn = ',kn
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' knl = ',knl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' kpar = ',kpar
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' lai_alb_lim = ',lai_alb_lim
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' lma = ',lma
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' mef = ',mef
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' neff = ',neff
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nl0 = ',nl0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nmass = ',nmass
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nr_nl = ',nr_nl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ns_nl = ',ns_nl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsw = ',nsw
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nr = ',nr
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' omega = ',omega
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' omnir = ',omnir
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' orient = ',orient
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' q10_leaf = ',q10_leaf
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' r_grow = ',r_grow
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' rootd_ft = ',rootd_ft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' rootd_max_ft = ',rootd_max_ft   ! MDK, 03/11/26
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sigl = ',sigl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' tef = ',tef
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' tleaf_of = ',tleaf_of
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' tlow = ',tlow
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' tupp = ',tupp
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' vint = ',vint
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' vsl = ',vsl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sug_yg = ',sug_yg
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' z0v = ',z0v
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sox_a = ',sox_a
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sox_p50 = ',sox_p50
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sox_rp_min = ',sox_rp_min
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ximpair_leaf_weight = ',ximpair_leaf_weight   ! MDK, 21/11/26
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ximpair_new_kmax_weight = ',ximpair_new_kmax_weight   ! MDK, 21/11/26
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ximpair_threshold = ',ximpair_threshold   ! MDK, 21/11/26
CALL jules_print('pftparm',lineBuffer)

! Stomatal optimisation / root water uptake parameters (JBaguley, gs_opt_dev).
! kmax_pft and kcrit are in model units (mol m-2 s-1 Pa-1); the namelist
! kmax_pft_io is in mmol m-2 s-1 MPa-1.
WRITE(lineBuffer,*)' calc_rz_psi = ',calc_rz_psi
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' min_gl_pft = ',min_gl_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' min_rootc_pft = ',min_rootc_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' root_psi_crit = ',root_psi_crit
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' root_radi_pft = ',root_radi_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' rootc_density_pft = ',rootc_density_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' rmass = ',rmass
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' leaf_crit = ',leaf_crit
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' pft_conductance_model = ',pft_conductance_model
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' kcrit_fractional_loss = ',kcrit_fractional_loss
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' kmax_pft = ',kmax_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' kcrit = ',kcrit
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' P50 = ',P50
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' P88 = ',P88
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' conductance_b_pft = ',conductance_b_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' conductance_c_pft = ',conductance_c_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' lai_ref_k = ',lai_ref_k
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' gcuticular = ',gcuticular
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' psi_nsl_onset = ',psi_nsl_onset
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' psi_nsl0 = ',psi_nsl0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' cmax_a = ',cmax_a
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' cmax_b = ',cmax_b
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' cgain_varpi = ',cgain_varpi
WRITE(lineBuffer,*)' sl_cica_well_watered = ',sl_cica_well_watered
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' fsmc_q = ',fsmc_q
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' psi_vcmax_f = ',psi_vcmax_f
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' sf_vcmax = ',sf_vcmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' psi_vcmax_fmin = ',psi_vcmax_fmin
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' psi_vcmax_tlp = ',psi_vcmax_tlp
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' soil_litter_depth = ',soil_litter_depth
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' or_z0soil_fac = ',or_z0soil_fac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' cap_stem = ',cap_stem
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' seg_kfac = ',seg_kfac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' conductance_b_seg = ',conductance_b_seg
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' conductance_c_seg = ',conductance_c_seg
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' pft_xylem_impairment_model = ',pft_xylem_impairment_model
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ximpair_tau_leaf = ',ximpair_tau_leaf
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ximpair_lai_min = ',ximpair_lai_min
CALL jules_print('pftparm',lineBuffer)
! MDK, 17/10/26
WRITE(lineBuffer,*)' nsc_flush = ',nsc_flush
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_kc = ',nsc_kc
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_reserve_frac = ',nsc_reserve_frac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_tau_load = ',nsc_tau_load
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_wmax_fac = ',nsc_wmax_fac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_g_starv = ',nsc_g_starv
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' hydmort_mu = ',hydmort_mu
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' hydmort_width = ',hydmort_width
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' hydmort_plc_bg = ',hydmort_plc_bg
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_psi_turg_full = ',nsc_psi_turg_full
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_psi_turg_zero = ',nsc_psi_turg_zero
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' wood_density = ',wood_density
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' xyl_lumen_frac = ',xyl_lumen_frac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' leaf_width = ',leaf_width
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' vcmax_ont_kd = ',vcmax_ont_kd,                            &
                   ' vcmax_ont_t90 = ',vcmax_ont_t90
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' vcmax_ont_pft = ',vcmax_ont_pft
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' vcmax_ont_phi0 = ',vcmax_ont_phi0,                        &
                   ' vcmax_ont_chl = ',vcmax_ont_chl
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' rd_r0 = ',rd_r0
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_t_grow_zero = ',nsc_t_grow_zero
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_t_grow_full = ',nsc_t_grow_full
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_grow_start_doy = ',nsc_grow_start_doy
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_grow_end_doy = ',nsc_grow_end_doy
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_flush_start_doy = ',nsc_flush_start_doy
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_flush_days = ',nsc_flush_days
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_overflow_resp = ',nsc_overflow_resp
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_cmax = ',nsc_cmax
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_xylem_cond_ratio = ',nsc_xylem_cond_ratio
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_heartwood_rate = ',nsc_heartwood_rate
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_grow_thresh = ',nsc_grow_thresh
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_sink_days = ',nsc_sink_days
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_sink_beta_min = ',nsc_sink_beta_min
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_ring_cond_efold = ',nsc_ring_cond_efold
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_ring_func_doy = ',nsc_ring_func_doy
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_earlywood_carbon_frac = ',nsc_earlywood_carbon_frac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_earlywood_cond_frac = ',nsc_earlywood_cond_frac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_earlywood_winter_frac = ',nsc_earlywood_winter_frac
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' nsc_earlywood_mature_days = ',nsc_earlywood_mature_days
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_psi_tlp = ',phen_psi_tlp
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_dfbleaf = ',phen_dfbleaf
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_ndays = ',phen_ndays
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' shed_la50 = ',shed_la50
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' shed_la_width = ',shed_la_width
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' shed_fmin = ',shed_fmin
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ctmax_1h = ',ctmax_1h
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' z_tdt = ',z_tdt
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' tcrit_heat = ',tcrit_heat
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' krep_ref = ',krep_ref
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' krep_dec = ',krep_dec
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' krep_t_hi = ',krep_t_hi
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' shed_heat_sens = ',shed_heat_sens
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' heat_loss_slope = ',heat_loss_slope
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' heat_acclim_slope = ',heat_acclim_slope
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' heat_acclim_tref = ',heat_acclim_tref
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_bb_doy = ',phen_bb_doy
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_bb_gdd = ',phen_bb_gdd
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_bb_tbase = ',phen_bb_tbase
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_bb_min_days = ',phen_bb_min_days
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_sen_pstart = ',phen_sen_pstart
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_sen_tb = ',phen_sen_tb
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_sen_x = ',phen_sen_x
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_sen_y = ',phen_sen_y
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_sen_fp = ',phen_sen_fp
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_sen_ycrit = ',phen_sen_ycrit
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' phen_sen_fall_days = ',phen_sen_fall_days
CALL jules_print('pftparm',lineBuffer)
WRITE(lineBuffer,*)' ximpair_psi_driver = ',ximpair_psi_driver
CALL jules_print('pftparm',lineBuffer)

CALL jules_print('pftparm',                                                    &
    '- - - - - - end of namelist - - - - - -')

END SUBROUTINE print_nlist_jules_pftparm


SUBROUTINE check_jules_pftparm(npft,nnpft)

USE jules_soil_biogeochem_mod, ONLY: l_layeredC, soil_bgc_model,               &
                                      soil_model_4pool

USE jules_vegetation_mod, ONLY: can_rad_mod, l_crop, l_trait_phys,             &
                                 l_use_pft_psi, l_bvoc_emis, l_inferno,        &
                                 l_o3_damage, l_trif_fire, photo_acclim_model, &
                                 photo_act_model, photo_act_pft,               &
                                 photo_farquhar, photo_johnson, photo_model,   &
                                 stomata_jacobs, stomata_medlyn,              &
                                 stomata_sox_analytical,                      &
                                 stomata_model, l_spec_veg_z0, l_sugar,        &
                                 l_scale_resp_pm,                              &
                                 som_psi_solver, psi_solver_lut,               &
                                 l_ximpair_seg_memory, l_som_plant_segments,   &
                                 l_som_seg_whole,                              &
                                 xylem_impairment_kmax,                        &
                                 xylem_impairment_memory,                      &
                                 xylem_impairment_none,                        &
                                 xylem_impairment_whole_trunk,                 &
                                 ximpair_driver_leaf, ximpair_driver_stem,     &
                                 l_phenol
USE jules_vegetation_mod, ONLY: kplant_model, kplant_model_ground,             &
                                l_trif_hydmort, l_triffid_nsc, l_phen_psi,     &
                                l_phen_fuse, l_phen_heat, l_heat_acclim,       &
                                l_shed_regrow_flush, l_som_vcmax_psi,          &
                                vcmax_psi_model, vcmax_psi_linear
                                ! MDK, 19/12/26

USE jules_radiation_mod, ONLY: l_spec_albedo, l_albedo_obs, l_snow_albedo

USE missing_data_mod, ONLY: rmdi

USE ereport_mod,     ONLY: ereport
USE jules_print_mgr, ONLY: jules_print

IMPLICIT NONE

!Arguments
INTEGER, INTENT(IN) :: npft, nnpft

! Work variables
INTEGER :: ERROR  ! Error indicator

CHARACTER(LEN=*), PARAMETER :: RoutineName='CHECK_JULES_PFTPARM'

!-----------------------------------------------------------------------------
! Check that all required variables were present in the namelist.
! The namelist variables were initialised to rmdi.
! Some configurations don't need all parameters but in some cases these are
! still tested below.
!-----------------------------------------------------------------------------
ERROR = 0
#if !defined(UM_JULES)
! Trigger ignored in the UM for now use ifdef, but may be better regarding LFRic
! and other triggered off option to check the value if any > rmdi and then
! check if they should have a value in check_available_options or based on
! science options.
IF ( ANY( fsmc_mod(:) < 0 ) ) THEN  ! fsmc_mod was initialised to < 0
  ERROR = 1
  CALL jules_print(routinename, "No value for fsmc_mod")
END IF
#endif
IF ( ANY( orient(:) < 0 ) ) THEN  ! orient was initialised to < 0
  ERROR = 1
  CALL jules_print(routinename, "No value for orient")
END IF
IF ( ANY( ABS( kext(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for kext")
END IF
IF ( ANY( ABS( kpar(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for kpar")
END IF
IF ( ANY( ABS( lai_alb_lim(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for lai_alb_lim")
END IF
IF ( ANY( ABS( can_struct_a(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for can_struct_a")
END IF
IF ( ANY( ABS( gsoil_f(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for gsoil_f")
END IF
IF ( ANY( c3(:) < 0 ) ) THEN  ! c3 was initialised to < 0
  ERROR = 1
  CALL jules_print(routinename, "No value for c3")
END IF
IF ( ANY( ABS( alpha(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for alpha")
END IF
IF ( ANY( ABS( fd(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for fd")
END IF
IF ( ANY( ABS( nr_nl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for nr_nl")
END IF
IF ( ANY( ABS( ns_nl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for ns_nl")
END IF
IF ( ANY( ABS( r_grow(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for r_grow")
END IF
! Note that tlow and tupp are always required, for some PFTs at least.
! If using the Farquhar model for C3 plants, we still need tlow and
! tupp for C4 plants.
IF ( ANY( ABS( tlow(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for tlow")
END IF
IF ( ANY( ABS( tupp(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for tupp")
END IF

SELECT CASE ( photo_model )
CASE ( photo_farquhar, photo_johnson )
  !---------------------------------------------------------------------------
  ! First check parameters that are always required with this model.
  !---------------------------------------------------------------------------
  ! Note that these parameter values are not used for C4 plants, but
  ! here we're still checking that they have been provided.
  IF ( ANY( ABS( alpha_elec(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for alpha_elec")
  END IF
  IF ( ANY( ABS( deact_jmax(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for deact_jmax")
  END IF
  IF ( ANY( ABS( deact_vcmax(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for deact_vcmax")
  END IF
  !---------------------------------------------------------------------------
  ! Check parameters that depend on any chosen acclimation model.
  !---------------------------------------------------------------------------
  IF ( photo_acclim_model == 0 ) THEN
    ! No acclimation.
    IF ( ANY( ABS( ds_jmax(:) - rmdi ) < EPSILON(1.0) ) ) THEN
      ERROR = 1
      CALL jules_print(routinename, "No value for ds_jmax")
    END IF
    IF ( ANY( ABS( ds_vcmax(:) - rmdi ) < EPSILON(1.0) ) ) THEN
      ERROR = 1
      CALL jules_print(routinename, "No value for ds_vcmax")
    END IF
    IF ( ANY( ABS( jv25_ratio(:) - rmdi ) < EPSILON(1.0) ) ) THEN
      ERROR = 1
      CALL jules_print(routinename, "No value for jv25_ratio")
    END IF
  END IF  !  photo_acclim_model == 0

  IF ( photo_acclim_model == 0 .OR.                                            &
      (photo_acclim_model /= 0 .AND. photo_act_model == photo_act_pft) ) THEN
    IF ( ANY( ABS( act_jmax(:) - rmdi ) < EPSILON(1.0) ) ) THEN
      ERROR = 1
      CALL jules_print(routinename, "No value for act_jmax")
    END IF
    IF ( ANY( ABS( act_vcmax(:) - rmdi ) < EPSILON(1.0) ) ) THEN
      ERROR = 1
      CALL jules_print(routinename, "No value for act_vcmax")
    END IF
  END IF  !  photo_acclim_model

END SELECT  !  photo_model

SELECT CASE ( stomata_model )
CASE ( stomata_jacobs )
  IF ( ANY( ABS( dqcrit(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for dqcrit")
  END IF
  IF ( ANY( ABS( f0(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for f0")
  END IF
CASE ( stomata_medlyn )
  IF ( ANY( ABS( g1_stomata(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for g1_stomata")
  END IF
CASE ( stomata_sox_analytical )
  IF ( ANY( ABS( sox_p50(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for sox_p50")
  END IF
  IF ( ANY( ABS( sox_rp_min(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for sox_rp_min")
  END IF
  IF ( ANY( ABS( sox_a(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for sox_a")
  END IF
END SELECT

IF ( .NOT. l_spec_albedo .AND. can_rad_mod == 1 ) THEN
  ! These don't need to be set
ELSE
  IF ( ANY( ABS( alnir(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for alnir")
  END IF
  IF ( ANY( ABS( alpar(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for alpar")
  END IF
  IF ( ANY( ABS( omega(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for omega")
  END IF
  IF ( ANY( ABS( omnir(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for omnir")
  END IF
END IF

IF ( l_albedo_obs ) THEN
  IF ( ANY( ABS( alnirl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for alnirl")
  END IF
  IF ( ANY( ABS( alniru(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for alniru")
  END IF
  IF ( ANY( ABS( alparl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for alparl")
  END IF
  IF ( ANY( ABS( alparu(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for alparu")
  END IF
  IF ( ANY( ABS( omegal(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for omegal")
  END IF
  IF ( ANY( ABS( omegau(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for omegau")
  END IF
  IF ( ANY( ABS( omnirl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for omnirl")
  END IF
  IF ( ANY( ABS( omniru(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for omniru")
  END IF
END IF

IF ( .NOT. l_spec_albedo ) THEN
  IF ( ANY( ABS( albsnf_max(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for albsnf_max")
  END IF
  IF ( l_albedo_obs ) THEN
    IF ( ANY( ABS( albsnf_maxl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
      ERROR = 1
      CALL jules_print(routinename, "No value for albsnf_maxl")
    END IF
    IF ( ANY( ABS( albsnf_maxu(:) - rmdi ) < EPSILON(1.0) ) ) THEN
      ERROR = 1
      CALL jules_print(routinename, "No value for albsnf_maxu")
    END IF
  END IF
END IF

IF ( .NOT. l_snow_albedo ) THEN
  IF ( ANY( ABS( albsnc_max(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for albsnc_max")
  END IF
  IF ( ANY( ABS( albsnc_min(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for albsnc_min")
  END IF
END IF

IF (l_trait_phys) THEN
  IF ( ANY( ABS( lma(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for lma")
  END IF
  IF ( ANY( ABS( nmass(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for nmass")
  END IF
  IF ( ANY( ABS( vsl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for vsl")
  END IF
  IF ( ANY( ABS( vint(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for vint")
  END IF
  IF ( ANY( ABS( nr(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for nr")
  END IF
  IF ( ANY( ABS( nsw(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for nsw")
  END IF
  IF ( ANY( ABS( hw_sw(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for hw_sw")
  END IF
ELSE
  IF ( ANY( ABS( neff(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for neff")
  END IF
  IF ( ANY( ABS( nl0(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for nl0")
  END IF
  IF ( ANY( ABS( sigl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for sigl")
  END IF
END IF !l_trait_phys

IF ( ANY( ABS( kn(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for kn")
END IF
IF ( ( can_rad_mod == 6 .OR. can_rad_mod == 7 ) .AND.                         &
     ANY( ABS( knl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for knl")
END IF
IF ( ANY( ABS( q10_leaf(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for q10_leaf")
END IF
IF ( ANY( ABS( a_wl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for a_wl")
END IF
IF ( ANY( ABS( a_ws(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for a_ws")
END IF
IF ( ANY( ABS( b_wl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for b_wl")
END IF
IF ( ANY( ABS( eta_sl(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for eta_sl")
END IF
IF ( ANY( ABS( g_leaf_0(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for g_leaf_0")
END IF
IF ( ANY( ABS( dgl_dm(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for dgl_dm")
END IF
IF ( ANY( ABS( fsmc_of(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for fsmc_of")
END IF
IF ( ANY( ABS( dgl_dt(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for dgl_dt")
END IF
IF ( ANY( ABS( tleaf_of(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for tleaf_of")
END IF
IF ( ANY( ABS( catch0(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for catch0")
END IF
IF ( ANY( ABS( dcatch_dlai(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for dcatch_dlai")
END IF
IF ( ANY( ABS( infil_f(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for infil_f")
END IF
IF ( ANY( ABS( glmin(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for glmin")
END IF
IF ( .NOT. l_spec_veg_z0) THEN
  IF ( ANY( ABS( dz0v_dh(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for dz0v_dh")
  END IF
ELSE
  IF ( ANY( ABS( z0v(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for z0v")
  END IF
END IF
IF ( ANY( ABS( rootd_ft(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for rootd_ft")
END IF

IF ( l_use_pft_psi ) THEN
  IF ( ANY( ABS( psi_close(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for psi_close")
  END IF
  IF ( ANY( ABS( psi_open(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for psi_open")
  END IF
ELSE
  IF ( ANY( ABS( fsmc_p0(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fsmc_p0")
  END IF
END IF !l_use_pft_psi

IF ( l_bvoc_emis ) THEN
  IF ( ANY( ABS( ci_st(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for ci_st")
  END IF
  IF ( ANY( ABS( gpp_st(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for gpp_st")
  END IF
  IF ( ANY( ABS( ief(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for ief")
  END IF
  IF ( ANY( ABS( tef(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for tef")
  END IF
  IF ( ANY( ABS( mef(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for mef")
  END IF
  IF ( ANY( ABS( aef(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for aef")
  END IF
END IF

IF ( l_inferno ) THEN
  IF ( ANY( ABS( fef_co2(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_co2")
  END IF
  IF ( ANY( ABS( fef_co(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_co")
  END IF
  IF ( ANY( ABS( fef_ch4(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_ch4")
  END IF
  IF ( ANY( ABS( fef_nox(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_nox")
  END IF
  IF ( ANY( ABS( fef_so2(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_so2")
  END IF
  IF ( ANY( ABS( fef_c2h4(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_c2h4")
  END IF
  IF ( ANY( ABS( fef_c2h6(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_c2h6")
  END IF
  IF ( ANY( ABS( fef_c3h8(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_c3h8")
  END IF
  IF ( ANY( ABS( fef_hcho(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_hcho")
  END IF
  IF ( ANY( ABS( fef_mecho(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_mecho")
  END IF
  IF ( ANY( ABS( fef_nh3(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_nh3")
  END IF
  IF ( ANY( ABS( fef_dms(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fef_dms")
  END IF
  IF ( ANY( ABS( ccleaf_min(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for ccleaf_min")
  END IF
  IF ( ANY( ABS( ccleaf_max(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for ccleaf_max")
  END IF
  IF ( ANY( ABS( ccwood_min(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for ccwood_min")
  END IF
  IF ( ANY( ABS( ccwood_max(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for ccwood_max")
  END IF
  IF ( ANY( ABS( avg_ba(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for avg_ba")
  END IF
END IF

IF ( l_trif_fire ) THEN
  IF ( ANY( ABS( fire_mort(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fire_mort")
  END IF
END IF

IF ( l_o3_damage ) THEN
  IF ( ANY( ABS( fl_o3_ct(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for fl_o3_ct")
  END IF
  IF ( ANY( ABS( dfp_dcuo(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for dfp_dcuo")
  END IF
END IF

IF ( l_sugar ) THEN
  IF ( ANY( ABS( sug_g0(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for sug_g0")
  END IF
  IF ( ANY( ABS( sug_grec(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for sug_grec")
  END IF
  IF ( ANY( ABS( sug_yg(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for sug_yg")
  END IF
END IF

IF ( ANY( ABS( emis_pft(:) - rmdi ) < EPSILON(1.0) ) ) THEN
  ERROR = 1
  CALL jules_print(routinename, "No value for emis_pft")
END IF

!-----------------------------------------------------------------------------
! Soil moisture availability from soil to root conductance (fsmc_mod = 2,
! JBaguley).
!-----------------------------------------------------------------------------
IF ( ANY( fsmc_mod(:) == 2 ) ) THEN
  IF ( ANY( ABS( min_rootc_pft(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for min_rootc_pft")
  ELSE IF ( ANY( min_rootc_pft(:) < 0.0 ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "Negative value for min_rootc_pft")
  END IF
  IF ( ANY( ABS( root_psi_crit(:) - rmdi ) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for root_psi_crit")
  ELSE IF ( ANY( root_psi_crit(:) > -EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "Positive or zero value for root_psi_crit")
  END IF
  IF ( ANY( root_radi_pft(:) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for root_radi_pft")
  END IF
  IF ( ANY( rootc_density_pft(:) < EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "No value for rootc_density_pft")
  END IF
  IF ( ANY( rmass(:) < EPSILON(1.0) ) .OR. ANY( rmass(:) > 1.0 ) ) THEN
    ERROR = 1
    CALL jules_print(routinename, "rmass must be larger than zero and at most one")
  END IF
END IF

IF ( ERROR /= 0 ) THEN
  CALL ereport(routinename, ERROR,                                             &
                 ": Variable(s) missing from namelist - see earlier " //       &
                 "message(s)")
END IF

!******************************************************************************
! Do we want this in the UM & LFRic???
!-----------------------------------------------------------------------------
! Check that glmin is >0.
! This ensures that wt_ext in subroutine soil_evap cannot become a NaN (which
! it would if gs=glmin and gsoil=0), or blow up, and might well be required
! elsewhere too.
!-----------------------------------------------------------------------------
ERROR = 0
IF ( ANY(glmin < 1.0e-10) ) THEN
  ERROR = -1
  CALL ereport(routinename, ERROR,                                             &
               "Increasing one or more values of glmin - very small " //       &
               "values can cause model to blow up or NaNs")
  WHERE ( glmin < 1.0e-10 )
    glmin = 1.0e-10
  END WHERE
END IF

IF ( l_crop ) THEN
  IF ( ANY( ABS( a_ws(nnpft+1: npft) - 1.0 ) > EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, "crop tiles should have a_ws=1.0")
  END IF
END IF

IF ( l_use_pft_psi ) THEN
  IF ( ANY( psi_close(1: npft) > EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, "psi_close should be negative")
  END IF
  IF ( ANY( psi_open(1: npft) > EPSILON(1.0) ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, "psi_open should be negative")
  END IF
END IF

!-----------------------------------------------------------------------------
! fsmc_mod=1 should not be allowed with a layered 4-pool C model until this has
! been properly evaluated. (With fsmc_mod=1, subroutine root_frac does not
! return the exponential root profile that users might expect.)
!-----------------------------------------------------------------------------
IF ( l_layeredC .AND. ( soil_bgc_model == soil_model_4pool ) .AND.             &
     ANY( fsmc_mod(:) == 1 ) ) THEN
  ERROR = 1
  CALL ereport(routinename, ERROR,                                             &
               "fsmc_mod=1 is not allowed with l_layeredC and 4-pool C model")
END IF

!-----------------------------------------------------------------------------
! stomata_model = stomata_sox_analytical must be used with fsmc_mod = 1
! Cannot be run with l_scale_resp_pm
! Must be run with can_rad_mod = 1 (implementation for can_rad_mod = 6 ongoing)
!-----------------------------------------------------------------------------
IF ( stomata_model == stomata_sox_analytical ) THEN ! SOX
  IF ( l_scale_resp_pm ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'l_scale_resp_pm=T is incompatible with SOX (stomata_model=3)')
  END IF

  IF ( .NOT. ANY ( fsmc_mod(:) == 1 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'SOX (stomata_model=3) must be used with fsmc_mod = 1')
  END IF

  IF ( .NOT. ( can_rad_mod == 1 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'SOX (stomata_model=3) must be used with can_rad_mod = 1')
  END IF

  IF ( .NOT. ( photo_model == 3 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'SOX (stomata_model=3) uses the SOX derivation of Collatz (photo_model=3)')
  END IF
END IF

!-----------------------------------------------------------------------------
! Xylem impairment is coded for the stomatal optimisation's flat and bounded
! Ci searches with the Newton leaf-psi solver. With the lookup
! table (som_psi_solver = 3) only the memory model (3) is coded: its capped
! curve is inverted exactly from the intact PFT table (the cap is a
! straight line above the psi where the intact curve meets it). The whole
! trunk model (2) changes b and c, which the table (keyed by PFT) cannot
! follow.
!
! MDK, 04/11/26
!-----------------------------------------------------------------------------
IF ( ANY( pft_xylem_impairment_model(:) /= 0 ) ) THEN
  IF ( som_psi_solver == psi_solver_lut .AND.                                 &
       ANY( pft_xylem_impairment_model(1:npft) /= 0 .AND.                     &
            pft_xylem_impairment_model(1:npft) /= xylem_impairment_memory ) ) &
       THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'with som_psi_solver = 3 xylem impairment is only '                    // &
    'coded for the memory model (pft_xylem_impairment_model = 3)')
  END IF
  ! Any other value would only be caught after spin-up (the impairment
  ! routines return early in spin-up), so check here, once.
  !
  ! MDK, 24/10/26
  IF ( ANY( pft_xylem_impairment_model(1:npft) /= xylem_impairment_none .AND.  &
            pft_xylem_impairment_model(1:npft) /=                             &
                                         xylem_impairment_kmax .AND.          &
            pft_xylem_impairment_model(1:npft) /=                             &
                                         xylem_impairment_whole_trunk .AND.   &
            pft_xylem_impairment_model(1:npft) /= xylem_impairment_memory ) )  &
       THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'pft_xylem_impairment_model should be 0 (none), 1 (kmax), 2 (whole '    // &
    'trunk) or 3 (memory)')
  END IF
  IF ( ANY( pft_xylem_impairment_model(1:npft) == xylem_impairment_memory    &
            .AND. ( ximpair_psi_driver(1:npft) < ximpair_driver_leaf .OR.     &
                    ximpair_psi_driver(1:npft) > ximpair_driver_stem ) ) )    &
       THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'ximpair_psi_driver should be leaf (1), mean (2), root (3) or stem (4)')
  END IF
END IF

!-----------------------------------------------------------------------------
! Per-segment memory: the memory model's caps on the stem and leaf segments.
!-----------------------------------------------------------------------------
IF ( l_ximpair_seg_memory ) THEN
  IF ( .NOT. l_som_plant_segments .OR.                                        &
       ANY( pft_xylem_impairment_model(1:npft) /= 0 .AND.                     &
            pft_xylem_impairment_model(1:npft) /= xylem_impairment_memory ) )  &
       THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'l_ximpair_seg_memory needs l_som_plant_segments and '                  // &
    'pft_xylem_impairment_model = 0 or 3 (memory)')
  END IF
  ! ...and at least one memory PFT, or it does nothing.
  !
  ! MDK, 24/10/26
  IF ( .NOT. ANY( pft_xylem_impairment_model(1:npft) ==                     &
                  xylem_impairment_memory ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'l_ximpair_seg_memory needs a PFT with pft_xylem_impairment_model = 3')
  END IF
END IF

!-----------------------------------------------------------------------------
! Combinations that run but give misleading results: warnings.
!
! MDK, 24/10/26
!-----------------------------------------------------------------------------
IF ( l_som_plant_segments .AND. .NOT. l_ximpair_seg_memory .AND.               &
     .NOT. l_som_seg_whole .AND.                                               &
     ANY( pft_xylem_impairment_model(1:npft) == xylem_impairment_memory ) )   &
     THEN
  ! The cap fraction comes from the PFT curve at the driver psi but is
  ! applied to the stem and leaf segments, each on its own curve. Not
  ! with l_som_seg_whole, whose segments are all on the PFT curve.
  !
  ! MDK, 26/10/26
  ERROR = -1
  CALL ereport(routinename, ERROR,                                             &
  'the memory model with l_som_plant_segments but without '                 // &
  'l_ximpair_seg_memory damages the segments on the PFT curve: use '        // &
  'l_ximpair_seg_memory')
END IF
IF ( l_trif_hydmort .AND.                                                      &
     ANY( pft_xylem_impairment_model(1:npft) == xylem_impairment_memory .AND. &
          hydmort_mu(1:npft) >= kcrit_fractional_loss(1:npft) ) ) THEN
  ! The loss is capped at kcrit, so at most part of the stand can die.
  ERROR = -1
  CALL ereport(routinename, ERROR,                                             &
  'hydmort_mu >= kcrit_fractional_loss: the loss (capped at kcrit) '        // &
  'cannot reach the median lethal threshold')
END IF

!-----------------------------------------------------------------------------
! Leaf shedding (leaf_shed_mod). Each option acts only on PFTs with its
! threshold set. The drought options need psi_root_zone, which smc_ext
! computes only for the stomatal optimisation or calc_rz_psi: switch
! calc_rz_psi on for those PFTs so they work with any stomata model
! (calc_rz_psi only adds that diagnostic). With leaf-basis k
! (kplant_model = 0) the conductance per leaf does not depend on LAI, so
! shedding only cuts E; without the TRIFFID store regrowth costs nothing.
! Warnings, except for values out of range.
!
! MDK, 09/11/26
!-----------------------------------------------------------------------------
! The floor of every leaf shedding cap.
!
! MDK, 18/12/26
IF ( ANY( shed_fmin(1:npft) < 0.0 .OR. shed_fmin(1:npft) > 1.0 ) ) THEN
  ERROR = 1
  CALL ereport(routinename, ERROR, 'shed_fmin must be between 0 and 1')
END IF
! The turgor loss point of drought shedding (phen_psi_tlp, MPa) and of the
! linear capacity factor (psi_vcmax_tlp, Pa) are the same trait.
!
! MDK, 19/12/26
IF ( l_phen_psi .AND. l_som_vcmax_psi .AND.                                    &
     vcmax_psi_model == vcmax_psi_linear ) THEN
  IF ( ANY( is_set( phen_psi_tlp(1:npft) ) .AND.                              &
            ABS( phen_psi_tlp(1:npft) - psi_vcmax_tlp(1:npft) * 1.0e-6 )      &
            > 0.01 ) ) THEN
    ERROR = -1
    CALL ereport(routinename, ERROR,                                           &
    'phen_psi_tlp and psi_vcmax_tlp differ: two turgor loss points')
  END IF
END IF

IF ( l_phen_psi ) THEN
  IF ( .NOT. ANY( is_set( phen_psi_tlp(1:npft) ) ) ) THEN
    ERROR = -1
    CALL ereport(routinename, ERROR,                                           &
    'l_phen_psi has no effect: no PFT has phen_psi_tlp set')
  END IF
  IF ( ANY( is_set( phen_psi_tlp(1:npft) ) .AND.                              &
            phen_psi_tlp(1:npft) >= 0.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, 'phen_psi_tlp must be negative (MPa)')
  END IF
  IF ( ANY( phen_dfbleaf(1:npft) <= 0.0 .OR. phen_dfbleaf(1:npft) > 1.0 ) )   &
    THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'phen_dfbleaf must be above 0 and at most 1 (per day)')
  END IF
  WHERE ( is_set( phen_psi_tlp(1:npft) ) ) calc_rz_psi(1:npft) = .TRUE.
END IF
IF ( l_phen_fuse ) THEN
  IF ( .NOT. ANY( is_set( shed_la50(1:npft) ) ) ) THEN
    ERROR = -1
    CALL ereport(routinename, ERROR,                                           &
    'l_phen_fuse has no effect: no PFT has shed_la50 set')
  END IF
  IF ( ANY( is_set( shed_la50(1:npft) ) .AND. shed_la50(1:npft) >= 0.0 ) )    &
    THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, 'shed_la50 must be negative (MPa)')
  END IF
  IF ( ANY( shed_la_width(1:npft) <= 0.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, 'shed_la_width must be positive (MPa)')
  END IF
  WHERE ( is_set( shed_la50(1:npft) ) ) calc_rz_psi(1:npft) = .TRUE.
END IF
IF ( ( l_phen_psi .OR. l_phen_fuse ) .AND.                                     &
     ANY( phen_ndays(1:npft) < 1.0 ) ) THEN
  ERROR = 1
  CALL ereport(routinename, ERROR, 'phen_ndays must be at least 1 (days)')
END IF
IF ( l_phen_heat ) THEN
  IF ( .NOT. ANY( is_set( ctmax_1h(1:npft) ) ) ) THEN
    ERROR = -1
    CALL ereport(routinename, ERROR,                                           &
    'l_phen_heat has no effect: no PFT has ctmax_1h set')
  END IF
  IF ( ANY( z_tdt(1:npft) <= 0.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, 'z_tdt must be positive (degC)')
  END IF
  IF ( ANY( heat_loss_slope(1:npft) <= 0.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, 'heat_loss_slope must be positive')
  END IF
  IF ( l_heat_acclim .AND.                                                     &
       ANY( is_set( ctmax_1h(1:npft) ) .AND.                                   &
            .NOT. is_set( heat_acclim_tref(1:npft) ) ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'l_heat_acclim needs heat_acclim_tref (degC) for each PFT with ctmax_1h')
  END IF
  IF ( ANY( krep_ref(1:npft) < 0.0 .OR. krep_dec(1:npft) < 0.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, 'krep_ref and krep_dec must be >= 0')
  END IF
  ! The repair rate falls with damage as krep_ref**(krep_dec/alive), which
  ! needs krep_ref < 1 (at 1 or more it grows without bound); krep_t_hi is
  ! in K, unlike the other heat thresholds (degC).
  !
  ! MDK, 09/11/26
  IF ( ANY( krep_ref(1:npft) >= 1.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'krep_ref must be below 1 (% of the damage threshold per minute)')
  END IF
  IF ( ANY( krep_t_hi(1:npft) < 200.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR,                                           &
    'krep_t_hi is in K, not degC (e.g. 300.15)')
  END IF
  IF ( ANY( shed_heat_sens(1:npft) < 0.0 .OR.                                 &
            shed_heat_sens(1:npft) > 1.0 ) ) THEN
    ERROR = 1
    CALL ereport(routinename, ERROR, 'shed_heat_sens must be between 0 and 1')
  END IF
  IF ( ANY( is_set( ctmax_1h(1:npft) ) .AND.                                  &
            tcrit_heat(1:npft) >= ctmax_1h(1:npft) ) ) THEN
    ERROR = -1
    CALL ereport(routinename, ERROR,                                           &
    'tcrit_heat >= ctmax_1h: damage starts only above the 1-hour '          // &
    'threshold temperature')
  END IF
END IF
IF ( ( l_phen_psi .OR. l_phen_fuse ) .AND.                                     &
     kplant_model /= kplant_model_ground ) THEN
  ERROR = -1
  CALL ereport(routinename, ERROR,                                             &
  'drought leaf shedding with kplant_model = 0: shedding leaves gives no '  // &
  'hydraulic benefit (leaf-basis k); use kplant_model = 1 for that')
END IF
IF ( ( l_phen_psi .OR. l_phen_fuse .OR. l_phen_heat ) .AND.                    &
     .NOT. l_triffid_nsc ) THEN
  ERROR = -1
  CALL ereport(routinename, ERROR,                                             &
  'leaf shedding without the TRIFFID store (l_triffid_nsc): shed leaves '   // &
  'regrow at no carbon cost')
END IF
IF ( l_shed_regrow_flush .AND.                                                 &
     .NOT. ANY( is_set( nsc_flush_start_doy(1:npft) ) ) ) THEN
  ERROR = -1
  CALL ereport(routinename, ERROR,                                             &
  'l_shed_regrow_flush has no effect: no PFT has nsc_flush_start_doy set')
END IF

END SUBROUTINE check_jules_pftparm

END MODULE pftparm
