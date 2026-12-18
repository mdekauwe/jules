MODULE leaf_turnover_growth_mod
!-----------------------------------------------------------------------------
! Leaf turnover in proportion to growth (leaf_turnover_model = 1 or 2).
!
! The background leaf turnover of phenol, phen * g_leaf, is spread through
! the year in proportion to a growth signal S of the PFT, divided by the
! running yearly mean of S,
!
!   g_leaf_phen = phen * g_leaf * f,   f = S / <S>
!
! so leaves are replaced when the plant grows and the yearly turnover stays
! near g_leaf_0 (the mean of f over a year is about 1). S is set at each
! TRIFFID step and holds until the next:
!
!   leaf_turnover_model = 1: the PFT's GPP over the last TRIFFID period;
!   leaf_turnover_model = 2: the carbon the NSC store releases for growth,
!     W (triffid_nsc_store), for this TRIFFID period.
!
! S < 0 counts as 0. <S> is the bias-corrected running mean over a year,
!
!   sum = sum + a * (S - sum),   wt = wt + a * (1 - wt),   <S> = sum / wt,
!
! with a = (TRIFFID period) / (1 year), so <S> starts from the first
! period's S and f = 1 until a signal has been seen. The leaf drops of
! phenol (cold, drought, one-way senescence) are not scaled.
!
! MDK, 18/12/26
!-----------------------------------------------------------------------------

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE

PRIVATE
PUBLIC :: ltg_sig, ltg_sum, ltg_wt, ltg_alloc, ltg_update, ltg_factor

! The state for each land point and PFT: the growth signal S for this
! TRIFFID period (kg C m-2 per 360 days), and the running yearly sum and
! weight of S.
REAL(KIND=real_jlslsm), ALLOCATABLE, SAVE :: ltg_sig(:,:), ltg_sum(:,:),       &
                                             ltg_wt(:,:)

! Smallest yearly mean signal (kg C m-2 per 360 days) that sets a factor;
! below it f = 1.
REAL(KIND=real_jlslsm), PARAMETER :: sig_mean_min = 1.0e-6

CONTAINS

!-----------------------------------------------------------------------------
! Allocate the state, if not yet allocated: no signal seen yet.
!-----------------------------------------------------------------------------
SUBROUTINE ltg_alloc( land_pts )

USE jules_surface_types_mod, ONLY: npft

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts

IF ( ALLOCATED(ltg_sig) ) RETURN

ALLOCATE( ltg_sig(land_pts,npft), ltg_sum(land_pts,npft),                      &
          ltg_wt(land_pts,npft) )
ltg_sig(:,:) = 0.0
ltg_sum(:,:) = 0.0
ltg_wt(:,:)  = 0.0

END SUBROUTINE ltg_alloc

!-----------------------------------------------------------------------------
! At a TRIFFID step: set the signal S for the coming period and add it to
! the running yearly mean. gpp_acc is the GPP summed over the last period
! (kg C m-2) and w_rel the store's release for growth (kg C m-2 per 360
! days; npp after triffid_nsc_store).
!-----------------------------------------------------------------------------
SUBROUTINE ltg_update( land_pts, trif_pts, trif_index, r_gamma, gpp_acc,      &
                       w_rel )

USE jules_surface_types_mod, ONLY: npft
USE jules_vegetation_mod, ONLY: leaf_turnover_model, leaf_turnover_gpp

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts, trif_pts, trif_index(land_pts)

! Inverse of the TRIFFID period (per 360 days).
REAL(KIND=real_jlslsm), INTENT(IN) :: r_gamma

REAL(KIND=real_jlslsm), INTENT(IN) :: gpp_acc(land_pts,npft),                 &
                                      w_rel(land_pts,npft)

INTEGER :: l, n, t
REAL(KIND=real_jlslsm) :: a, s

CALL ltg_alloc( land_pts )

! Weight of one period in the yearly mean.
a = 1.0 / MAX(r_gamma, 1.0)

DO n = 1,npft
  DO t = 1,trif_pts
    l = trif_index(t)

    IF ( leaf_turnover_model == leaf_turnover_gpp ) THEN
      s = gpp_acc(l,n) * r_gamma
    ELSE
      s = w_rel(l,n)
    END IF

    ltg_sig(l,n) = MAX(s, 0.0)
    ltg_sum(l,n) = ltg_sum(l,n) + a * (ltg_sig(l,n) - ltg_sum(l,n))
    ltg_wt(l,n)  = ltg_wt(l,n) + a * (1.0 - ltg_wt(l,n))
  END DO
END DO

END SUBROUTINE ltg_update

!-----------------------------------------------------------------------------
! The factor f = S / <S> on the background leaf turnover of PFT n at land
! point l; 1 when the option is off or no signal has been seen.
!-----------------------------------------------------------------------------
FUNCTION ltg_factor( l, n ) RESULT( f )

USE jules_vegetation_mod, ONLY: leaf_turnover_model, leaf_turnover_fixed

IMPLICIT NONE

INTEGER, INTENT(IN) :: l, n

REAL(KIND=real_jlslsm) :: f, s_mean

f = 1.0
IF ( leaf_turnover_model == leaf_turnover_fixed ) RETURN
IF ( .NOT. ALLOCATED(ltg_sig) ) RETURN
IF ( ltg_wt(l,n) <= 0.0 ) RETURN

s_mean = ltg_sum(l,n) / ltg_wt(l,n)
IF ( s_mean > sig_mean_min ) f = ltg_sig(l,n) / s_mean

END FUNCTION ltg_factor

END MODULE leaf_turnover_growth_mod
