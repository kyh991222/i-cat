SUBROUTINE e_pmat(matp, ik)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_bands, ONLY: intra_bgrp_comm
  USE uspp, ONLY: okvan
  USE wavefunctions, ONLY: evc
  USE io_files, ONLY: restart_dir
  USE e_wvfct, ONLY: nbnd, npwx, npol, noncolin, ngk, igk_k
  USE wvfct, ONLY: et, npw
  USE klist, ONLY: xk
  USE uspp, ONLY: vkb, nkb
  USE becmod, ONLY: allocate_bec_type, deallocate_bec_type
  USE uspp_init, ONLY: init_us_2
  USE becmod, ONLY: becp, calbec
  USE pw_restart_new, ONLY: read_collected_wfc
  IMPLICIT NONE
  REAL(DP)::jet
  COMPLEX(DP), INTENT(OUT)::matp(nbnd, nbnd, 3)
  INTEGER, INTENT(in)::ik
  COMPLEX(DP), ALLOCATABLE :: ppsi(:, :), ppsi_us(:, :)
  INTEGER::ipol, jbnd, ndim
  COMPLEX(DP)::za, zb, zc
  za = CMPLX(1.D0, 0.D0, kind=dp)
  zb = CMPLX(0.D0, 0.D0, kind=dp)
  zc = CMPLX(0.D0, 0.5D0, kind=dp)
  CALL allocate_bec_type(nkb, nbnd, becp)
  ndim = npwx*npol
  ALLOCATE (ppsi(npwx*npol, nbnd))
  ALLOCATE (ppsi_us(npwx*npol, nbnd))
  npw = ngk(ik)
  CALL init_us_2(npw, igk_k(1, ik), xk(1, ik), vkb)
  CALL read_collected_wfc(restart_dir(), ik, evc)
  CALL calbec(npw, vkb, evc, becp, nbnd)
  !
  matp = CMPLX(0._DP, 0._DP, kind=dp)
  DO ipol = 1, 3
    CALL compute_ppsi(ppsi, ppsi_us, ik, ipol, nbnd, 1)
    !... \sum_G evc^H * ppsi_us * i/2(et_m - et_n)
    IF (okvan) THEN
      CALL zgemm('C', 'N', nbnd, nbnd, ndim, za, evc(1, 1), SIZE(evc, 1), &
                 ppsi_us(1, 1), SIZE(ppsi_us, 1), &
                 zb, matp(1, 1, ipol), nbnd)
      DO jbnd = 1, nbnd
        jet = et(jbnd, ik)
        matp(1:nbnd, jbnd, ipol) = matp(1:nbnd, jbnd, ipol)*zc*(et(1:nbnd, ik) - jet)
      END DO
      zb = CMPLX(1.D0, 0.D0, kind=dp)
    END IF
    !... \sum_G evc^H * ppsi
    CALL zgemm('C', 'N', nbnd, nbnd, ndim, za, evc(1, 1), SIZE(evc, 1), &
               ppsi(1, 1), SIZE(ppsi, 1), &
               zb, matp(1, 1, ipol), nbnd)
  END DO
  DEALLOCATE (ppsi)
  DEALLOCATE (ppsi_us)
  CALL mp_sum(matp, intra_bgrp_comm)
  CALL deallocate_bec_type(becp)
END SUBROUTINE e_pmat

!> compute mechanical momentum. \
!> p_psi = \hat{\pi} psi_ = m\hat{v} psi_
SUBROUTINE e_ppsi(psi_, p_psi, iks)
  USE kinds, ONLY: DP
  USE klist, ONLY: xk
  USE wvfct, ONLY: npw
  USE wavefunctions, ONLY: evc
  USE uspp, ONLY: vkb, nkb
  USE uspp_init, ONLY: init_us_2
  USE becmod, ONLY: becp, calbec, bec_type, &
                    allocate_bec_type, deallocate_bec_type
  USE e_wvfct, ONLY: nbnd, npwx, npol, &
                     ngk, igk_k
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
  INTEGER, INTENT(IN)::iks
  INTEGER::ipol
  ! COMPLEX(DP), ALLOCATABLE :: ppsi_us(:, :)
  REAL(DP)  :: vers(3)
  TYPE(bec_type) :: becp2
  !... init
  CALL allocate_bec_type(nkb, nbnd, becp)
  CALL allocate_bec_type(nkb, nbnd, becp2)
  ! ALLOCATE (ppsi_us(npwx*npol, nbnd))
  !... setup
  npw = ngk(iks)
  CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
  evc = psi_
  CALL calbec(npw, vkb, evc, becp, nbnd)
  !... compute ppsi for each pol
  DO ipol = 1, 3
    ! CALL compute_ppsi(p_psi(:, :, ipol), ppsi_us, iks, ipol, nbnd, 1)
    vers = 0.D0
    vers(ipol) = 1.D0
    CALL e_commutator_Hx_psi(iks, vers, becp, becp2, p_psi(:, :, ipol), evc)
  END DO
  p_psi = p_psi*(0.0_DP, 0.5_DP)
  !... fin.
  ! DEALLOCATE (ppsi_us)
  CALL deallocate_bec_type(becp)
  CALL deallocate_bec_type(becp2)
END SUBROUTINE e_ppsi
