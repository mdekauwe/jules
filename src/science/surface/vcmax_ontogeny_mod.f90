MODULE vcmax_ontogeny_mod
!-----------------------------------------------------------------------------
! Vcmax dynamics during ontogeny (vcmax_ontogeny = 1): canopy photosynthetic
! capacity builds up after leaf-out and declines when the leaves no longer
! pay their way, from the optimal protein synthesis of Detto & Xu ("D&X").
! Autumn leaf fall of PFTs with budburst is the one-way senescence in
! phen_budburst_mod. vcmax_ont_pft = 0 leaves a PFT out (phi 1).
!
! phi = N_ph / N_ph* is the canopy's photosynthetic N as a fraction of a
! mature leaf's (how much of a grown leaf's machinery it has). Vcmax25,
! Jmax25, Rd and chlorophyll scale with phi, and so does light capture
! through the absorptance Chl / (Chl + 76).
!
!   N_ph* = V25 / (6.25 * 20.78) + J25 / (8.06 * 156) + Chl / 2150   (g N m-2)
!   dN_ph/dt = s - k_d * N_ph                                       (D&X Eqn 4)
!   p = (A_N + k_d * c_N) / (k_d + m) * (1 - e) + r * c_N * e       (Eqn 9)
!   s = MAX(0, (p - c_N) / a0)                                      (Eqn 12a)
!
! (The leaf builds protein at rate s and loses it at rate k_d; it builds
! while one more unit of N earns back more carbon, p, than it costs, c_N;
! building faster costs more, a0.) a0 is set from vcmax_ont_t90, the days
! from budburst to phi = 0.9 at the reference gain vcmax_ont_an_ref, so a
! site with more gain matures faster. A_N is the extra photosynthesis one
! more unit of N would buy (D&X's A_E), from the model's own photosynthesis
! (leaf_net_photo) with phi raised by dphi. e weighs the end of the leaf's
! life: 0 in leaf and 1 out of leaf for PFTs with budburst, otherwise
! EXP(-(k_d + m) * H) with H = 365 / g_leaf_0 the leaf lifespan (d).
!
! Departures from D&X:
!   - All photosynthetic N, not Rubisco alone; phi <= 1 (the PFT's Vcmax25
!     is the mature leaf).
!   - A canopy, not one leaf: new leaves enter at phi0 and are mixed in.
!   - k_d is fixed; only synthesis is optimised (no Eqn 12b).
!   - A_N varies, so the rule is re-applied each step as if today's
!     conditions last (D&X's Eqns 13-14 assume a constant A_E).
!   - Returned N keeps a value (k_d * c_N, r * c_N).
!   - Deciduous leaves do not plan for leaf fall (e = 0): autumn decline
!     comes from falling A_N and senescence; m only discounts the payoff.
!   - Collatz leaves: phi scales Vcmax but not light capture; C4 uses the
!     C3 split of N.
!   - No defence, optimal lifespan or N budget (Eqns 2-3, 5-7, 11). The
!     synthesis cost (vcmax_ont_cost) is not taken from NPP.
!
! Reference
! ---------
! * Detto & Xu (2020), New Phytol. 228: 361-375
!
! MDK, 08/12/26
!-----------------------------------------------------------------------------

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

PRIVATE
PUBLIC :: vont_phi, vont_an, vont_lai, vont_syn, vont_cost, vont_fac,          &
          vont_fabs, vont_i2_up, vont_jm_up, vont_je_up, vont_alloc,           &
          vont_set_factors, vont_raise, vont_add, vont_step

! The state for each land point and PFT: phi; the antecedent marginal
! gross photosynthesis per unit photosynthetic N, A_N (g C g-1 N d-1; < 0
! until the first step); the PFT's LAI at the last step.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: vont_phi(:,:), vont_an(:,:),      &
                                             vont_lai(:,:)

! Diagnostics for each land point and PFT: synthesis (g N m-2 leaf d-1) and
! its shadow cost 0.5 * a0 * s**2 (g C m-2 leaf d-1).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: vont_syn(:,:), vont_cost(:,:)

! For the PFT being calculated: the factor on Vcmax at the reference
! temperature (phi), read by calc_photo_parameters, and on the radiation
! reaching photosystem II (the absorptance relative to the mature leaf).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: vont_fac(:), vont_fabs(:)

! For the PFT and leaf unit being calculated, with phi raised by dphi
! (vont_raise): the radiation to photosystem II and Jmax, and the electron
! transport from them (calc_electron_flux in sf_stom).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: vont_i2_up(:), vont_jm_up(:),     &
                                             vont_je_up(:)

! For the PFT being calculated, summed over the canopy's leaf units
! (vont_add): gross photosynthesis at phi and with phi raised by dphi
! (mol CO2 m-2 ground s-1), and the units' N weight (top-leaf equivalents
! per unit ground).
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: vont_ag0(:), vont_ag1(:),         &
                                             vont_nw(:)

! Chlorophyll at half absorptance (umol m-2; Evans & Poorter 2001).
REAL(KIND=real_jlslsm), PARAMETER :: chl_half = 76.0

! Step in phi for the marginal gross photosynthesis.
REAL(KIND=real_jlslsm), PARAMETER :: dphi = 0.02

! Smallest phi kept (new leaf area with phi0 = 0 would stop the marginal).
REAL(KIND=real_jlslsm), PARAMETER :: phi_min = 1.0e-3

CONTAINS

!-----------------------------------------------------------------------------
! Allocate the state and diagnostics, if not yet allocated: phi 1 (mature),
! no antecedent A_N.
!-----------------------------------------------------------------------------
SUBROUTINE vont_alloc( land_pts )

USE jules_surface_types_mod, ONLY: npft

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts

IF ( ALLOCATED(vont_phi) ) RETURN

ALLOCATE( vont_phi(land_pts,npft), vont_an(land_pts,npft),                     &
          vont_lai(land_pts,npft), vont_syn(land_pts,npft),                    &
          vont_cost(land_pts,npft), vont_fac(land_pts), vont_fabs(land_pts),   &
          vont_i2_up(land_pts), vont_jm_up(land_pts), vont_je_up(land_pts),    &
          vont_ag0(land_pts), vont_ag1(land_pts), vont_nw(land_pts) )
vont_phi(:,:)  = 1.0
vont_an(:,:)   = -1.0
vont_lai(:,:)  = 0.0
vont_syn(:,:)  = 0.0
vont_cost(:,:) = 0.0
vont_fac(:)    = 1.0
vont_fabs(:)   = 1.0
vont_i2_up(:)  = 0.0
vont_jm_up(:)  = 0.0
vont_je_up(:)  = 0.0
vont_ag0(:)    = 0.0
vont_ag1(:)    = 0.0
vont_nw(:)     = 0.0

END SUBROUTINE vont_alloc

!-----------------------------------------------------------------------------
! For PFT ft, the factors on Vcmax at the reference temperature (vont_fac)
! and on the radiation reaching photosystem II (vont_fabs) from phi, or 1
! with vcmax_ontogeny off.
!-----------------------------------------------------------------------------
SUBROUTINE vont_set_factors( ft, land_pts, veg_pts, veg_index )

USE jules_vegetation_mod, ONLY: vcmax_ontogeny, vcmax_ontogeny_off
USE pftparm, ONLY: vcmax_ont_chl, vcmax_ont_pft

IMPLICIT NONE

INTEGER, INTENT(IN) :: ft, land_pts, veg_pts, veg_index(land_pts)

INTEGER :: l, m

CALL vont_alloc( land_pts )
vont_fac(:)  = 1.0
vont_fabs(:) = 1.0
IF ( vcmax_ontogeny == vcmax_ontogeny_off .OR. vcmax_ont_pft(ft) == 0 ) RETURN

DO m = 1,veg_pts
  l = veg_index(m)
  vont_fac(l)  = vont_phi(l,ft)
  vont_fabs(l) = absorptance( vont_phi(l,ft) * vcmax_ont_chl(ft) )             &
                 / absorptance( vcmax_ont_chl(ft) )
END DO

END SUBROUTINE vont_set_factors

!-----------------------------------------------------------------------------
! For PFT ft and one leaf unit, the radiation to photosystem II and Jmax
! with phi raised by dphi (vont_i2_up, vont_jm_up), from their values at
! phi (i2, jm). sf_stom then finds the electron transport from them
! (vont_je_up) with its own calc_electron_flux.
!-----------------------------------------------------------------------------
SUBROUTINE vont_raise( ft, land_pts, veg_pts, veg_index, i2, jm )

USE pftparm, ONLY: vcmax_ont_chl

IMPLICIT NONE

INTEGER, INTENT(IN) :: ft, land_pts, veg_pts, veg_index(land_pts)

REAL(KIND=real_jlslsm), INTENT(IN) :: i2(land_pts), jm(land_pts)

INTEGER :: l, m

REAL(KIND=real_jlslsm) :: phi, fup, fi

DO m = 1,veg_pts
  l   = veg_index(m)
  phi = MAX( vont_phi(l,ft), phi_min )
  fup = ( phi + dphi ) / phi
  fi  = absorptance( ( phi + dphi ) * vcmax_ont_chl(ft) )                      &
        / absorptance( phi * vcmax_ont_chl(ft) )
  vont_i2_up(l) = fi * i2(l)
  vont_jm_up(l) = fup * jm(l)
END DO

END SUBROUTINE vont_raise

!-----------------------------------------------------------------------------
! Add one leaf unit of PFT ft's canopy (a big leaf, a two-leaf class, or a
! sunlit or shaded part of a layer) to the canopy's gross photosynthesis at
! phi (vont_ag0) and with phi raised by dphi (vont_ag1), ci held, and to
! its N weight (vont_nw). vc, je and acr are per unit of the unit's leaf
! area times area (1 when they are already totals), nw the unit's N in
! top-leaf equivalents per unit ground. l_first starts the sums. On the
! Farquhar path vont_je_up must hold the unit's raised electron transport.
!-----------------------------------------------------------------------------
SUBROUTINE vont_add( ft, pft_photo_model, land_pts, veg_pts, veg_index,        &
                     l_first, nw, vc, je, acr, ci, kc, ko, oi, ccp, km, pstar, &
                     area )

USE jules_vegetation_mod, ONLY: photo_farquhar

IMPLICIT NONE

INTEGER, INTENT(IN) :: ft, pft_photo_model, land_pts, veg_pts,                 &
                       veg_index(land_pts)

LOGICAL, INTENT(IN) :: l_first

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  nw(land_pts), vc(land_pts), je(land_pts), acr(land_pts), ci(land_pts),       &
  kc(land_pts), ko(land_pts), oi(land_pts), ccp(land_pts), km(land_pts),       &
  pstar(land_pts)

REAL(KIND=real_jlslsm), INTENT(IN), OPTIONAL :: area(land_pts)

INTEGER :: l, m

REAL(KIND=real_jlslsm) :: phi, fup, a, je0, je1

DO m = 1,veg_pts
  l = veg_index(m)

  IF ( l_first ) THEN
    vont_ag0(l) = 0.0
    vont_ag1(l) = 0.0
    vont_nw(l)  = 0.0
  END IF

  a = 1.0
  IF ( PRESENT(area) ) a = area(l)

  ! je is not set on the Collatz path, which does not use it.
  IF ( pft_photo_model == photo_farquhar ) THEN
    je0 = je(l)
    je1 = vont_je_up(l)
  ELSE
    je0 = 0.0
    je1 = 0.0
  END IF

  phi = MAX( vont_phi(l,ft), phi_min )
  fup = ( phi + dphi ) / phi

  ! At phi, and with phi raised by dphi (a little more photosynthetic N),
  ! ci and the weather unchanged.
  vont_ag0(l) = vont_ag0(l)                                                    &
                + a * gross( ft, pft_photo_model, vc(l), je0, acr(l), ci(l),   &
                             kc(l), ko(l), oi(l), ccp(l), km(l), pstar(l) )
  vont_ag1(l) = vont_ag1(l)                                                    &
                + a * gross( ft, pft_photo_model, fup * vc(l), je1, acr(l),    &
                             ci(l), kc(l), ko(l), oi(l), ccp(l), km(l),        &
                             pstar(l) )
  vont_nw(l)  = vont_nw(l) + nw(l)
END DO

END SUBROUTINE vont_add

!-----------------------------------------------------------------------------
! One time step of phi for PFT ft, from the canopy sums of vont_add: A_N,
! then the payoff p, synthesis s and phi. Works for any canopy option.
!-----------------------------------------------------------------------------
SUBROUTINE vont_step( ft, land_pts, veg_pts, veg_index, lai, nleaf_top, jv25 )

USE conversions_mod, ONLY: rsec_per_day
USE jules_vegetation_mod, ONLY: l_trait_phys, vcmax_ont_an_days, vcmax_ont_m, &
                                vcmax_ont_cn, vcmax_ont_resorb,                &
                                vcmax_ont_an_ref
USE pftparm, ONLY: vcmax_ont_kd, vcmax_ont_t90, vcmax_ont_phi0, vcmax_ont_chl, &
                   vcmax_ont_pft, g_leaf_0, neff, vint, vsl
USE phen_budburst_mod, ONLY: phen_bb_on, phen_bb_day, phen_dormant
USE timestep_mod, ONLY: timestep

IMPLICIT NONE

INTEGER, INTENT(IN) :: ft, land_pts, veg_pts, veg_index(land_pts)

REAL(KIND=real_jlslsm), INTENT(IN) ::                                          &
  lai(land_pts), nleaf_top(land_pts), jv25(land_pts)

INTEGER :: l, m

REAL(KIND=real_jlslsm) :: dtd, a_ema, phi, v25, nstar, an, hzn, kdm, e, p, s,  &
                          dl, e90, e_leaf, p_ref, s_ref, a0, q

! This PFT is left at phi 1 (vcmax_ont_pft = 0).
IF ( vcmax_ont_pft(ft) == 0 ) RETURN

! Time step in days (the rates are per day).
dtd   = timestep / rsec_per_day

! q, the steady synthesis rate per unit mature N (s / N_ph*, d-1) that
! takes new leaves from phi0 to 0.9 in t90 days: dN/dt = s - k_d * N
! (D&X Eqn 4) gives phi(t) = phi0 * E + s / (k_d * N_ph*) * (1 - E),
! E = EXP(-k_d * t), so phi(t90) = 0.9 needs
!
!   q = k_d * (0.9 - phi0 * E90) / (1 - E90),
!
! or (0.9 - phi0) / t90 when k_d = 0.
IF ( vcmax_ont_kd(ft) * vcmax_ont_t90(ft) > 1.0e-6 ) THEN
  e90 = EXP( -vcmax_ont_kd(ft) * vcmax_ont_t90(ft) )
  q   = vcmax_ont_kd(ft) * ( 0.9 - vcmax_ont_phi0(ft) * e90 ) / ( 1.0 - e90 )
ELSE
  q = ( 0.9 - vcmax_ont_phi0(ft) ) / vcmax_ont_t90(ft)
END IF

q = MAX( q, EPSILON(1.0) )

! Weight of this time step in the running mean of A_N: an exponential
! moving average with a time constant of vcmax_ont_an_days, so recent days
! count most and the mean forgets after about that many days.
a_ema = 1.0 - EXP( -timestep / ( vcmax_ont_an_days * rsec_per_day ) )

DO m = 1,veg_pts
  l   = veg_index(m)
  phi = MAX( vont_phi(l,ft), phi_min )

  ! First step (no antecedent A_N): the leaf area present is not new.
  IF ( vont_an(l,ft) < 0.0 ) vont_lai(l,ft) = lai(l)

  ! The PFT's mature photosynthetic N, top leaf (g N m-2).
  IF ( l_trait_phys ) THEN
    v25 = vsl(ft) * nleaf_top(l) + vint(ft)
  ELSE
    v25 = neff(ft) * nleaf_top(l) * 1.0e6
  END IF
  nstar = v25 / ( 6.25 * 20.78 ) + jv25(l) * v25 / ( 8.06 * 156.0 )            &
          + vcmax_ont_chl(ft) / 2150.0

  ! Marginal gross photosynthesis per unit photosynthetic N (D&X's A_E):
  ! what the extra N of dphi buys over the canopy (vont_add), per g N, in
  ! g C g-1 N d-1.
  IF ( vont_nw(l) > EPSILON(1.0) ) THEN
    an = ( vont_ag1(l) - vont_ag0(l) ) / ( dphi * nstar * vont_nw(l) )         &
         * 12.0 * rsec_per_day
  ELSE
    an = 0.0
  END IF

  ! A_N: running mean of the marginal, the recent value the payoff assumes
  ! will last.
  IF ( vont_an(l,ft) < 0.0 ) THEN
    vont_an(l,ft) = an
  ELSE
    vont_an(l,ft) = vont_an(l,ft) + a_ema * ( an - vont_an(l,ft) )
  END IF

  ! e = EXP(-(k_d + m) * H), the weight of the end of the leaf's life in
  ! the payoff. With budburst: no planned end in leaf (e = 0), no life left
  ! out of leaf (e = 1). Otherwise H is the leaf lifespan.
  kdm = vcmax_ont_kd(ft) + vcmax_ont_m

  IF ( phen_bb_on(ft) ) THEN
    IF ( phen_dormant(l,ft) > 0.5 .OR. phen_bb_day(l,ft) < 0.0 ) THEN
      e = 1.0
    ELSE
      e = 0.0
    END IF
  ELSE
    hzn = 365.0 / MAX( g_leaf_0(ft), 1.0e-3 )
    e   = EXP( -kdm * hzn )
  END IF

  ! The synthesis cost curvature a0 (D&X Eqn 12a) from vcmax_ont_t90:
  ! the a0 at which the reference gain vcmax_ont_an_ref gives the rate
  ! s_ref = q * N_ph* above, with the in-leaf e (0 with budburst).
  e_leaf = e
  IF ( phen_bb_on(ft) ) e_leaf = 0.0
  p_ref = ( vcmax_ont_an_ref + vcmax_ont_kd(ft) * vcmax_ont_cn ) / kdm         &
          * ( 1.0 - e_leaf ) + vcmax_ont_resorb * vcmax_ont_cn * e_leaf
  s_ref = q * nstar
  a0    = MAX( p_ref - vcmax_ont_cn, EPSILON(1.0) ) / s_ref

  ! Payoff of a unit of photosynthetic N (D&X Eqn 9, with turnover and
  ! resorption) and the optimal synthesis rate (D&X Eqn 12a).
  p = ( vont_an(l,ft) + vcmax_ont_kd(ft) * vcmax_ont_cn ) / kdm * ( 1.0 - e )  &
      + vcmax_ont_resorb * vcmax_ont_cn * e
  s = MAX( 0.0, ( p - vcmax_ont_cn ) / a0 )
  vont_syn(l,ft)  = s
  vont_cost(l,ft) = 0.5 * a0 * s**2

  ! Synthesis and degradation (D&X Eqn 4), then new leaf area at phi0.
  phi = phi + ( s / nstar - vcmax_ont_kd(ft) * phi ) * dtd

  IF ( lai(l) > vont_lai(l,ft) .AND. lai(l) > EPSILON(1.0) ) THEN
    dl  = ( lai(l) - vont_lai(l,ft) ) / lai(l)
    phi = phi - ( phi - vcmax_ont_phi0(ft) ) * dl
  END IF

  vont_lai(l,ft) = lai(l)
  vont_phi(l,ft) = MIN( MAX( phi, phi_min ), 1.0 )
END DO

END SUBROUTINE vont_step

!-----------------------------------------------------------------------------
! Leaf absorptance from chlorophyll per unit leaf area (umol m-2), Evans &
! Poorter (2001).
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm) FUNCTION absorptance( chl )

IMPLICIT NONE

REAL(KIND=real_jlslsm), INTENT(IN) :: chl

absorptance = MAX( chl, 0.0 ) / ( MAX( chl, 0.0 ) + chl_half )

END FUNCTION absorptance

!-----------------------------------------------------------------------------
! Gross photosynthesis of a leaf class (mol CO2 m-2 s-1) from the model's
! own leaf_net_photo, for any photosynthesis model; zero in the dark.
!-----------------------------------------------------------------------------
REAL(KIND=real_jlslsm) FUNCTION gross( ft, pft_photo_model, vc, je, acr, ci,  &
                                       kc, ko, oi, ccp, km, pstar )

USE jules_vegetation_mod, ONLY: photo_farquhar
USE stom_opt_jls_mod, ONLY: leaf_net_photo

IMPLICIT NONE

INTEGER, INTENT(IN) :: ft, pft_photo_model

REAL(KIND=real_jlslsm), INTENT(IN) :: vc, je, acr, ci, kc, ko, oi, ccp, km,   &
                                      pstar

LOGICAL :: l_dark

gross = 0.0

IF ( pft_photo_model == photo_farquhar ) THEN
  l_dark = je <= 0.0
ELSE
  l_dark = acr <= 0.0
END IF

IF ( l_dark .OR. vc <= 0.0 .OR. ci <= ccp ) RETURN

! A two-leaf class is not a multilayer layer, so apar, fapar_lf, ipar and
! je_ratio are not used.
gross = leaf_net_photo( ft, pft_photo_model, .FALSE., ci, vc, kc, ko, oi,     &
                        ccp, km, je, acr, 0.0, 0.0, 0.0, 1.0, pstar, 0.0 )

END FUNCTION gross

END MODULE vcmax_ontogeny_mod
