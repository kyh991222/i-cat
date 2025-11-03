MODULE i_ppsi
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: npwx, npol, nbnd
  IMPLICIT NONE
  !... pi = p/m + (i/hbar)[V_nl, r] + correction
  LOGICAL::lMomentum = .TRUE. !<  p term
  LOGICAL::lNonlocal = .TRUE. !< non-local potential term
CONTAINS
  SUBROUTINE i_ppsi_init()
    USE e_var, ONLY: lUS
    IF (.NOT. (lMomentum .OR. lNonlocal .OR. lUS)) &
      CALL errore('i_berry_init', &
                  "At least one of lMomentum, lNonlocal, lUS must be .TRUE.", &
                  1)
  END SUBROUTINE i_ppsi_init
  SUBROUTINE i_ppsi_msg()
    USE io_files, ONLY: stdout
    USE e_var, ONLY: lUS
    CHARACTER(LEN=100)::msg
    WRITE (msg, '(A)') 'momentum pi:'
    IF (lMomentum) msg = TRIM(msg)//' p'
    IF (lNonlocal) msg = TRIM(msg)//' V_NL'
    IF (lUS) msg = TRIM(msg)//' USPP_correction'
    WRITE (stdout, '(5X,A)') TRIM(msg)
  END SUBROUTINE i_ppsi_msg
  SUBROUTINE i_ppsi_print_clock()
    USE io_files, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_ppsi:")')
    CALL print_clock('i_compute_pmat')
    CALL print_clock('compute_ppsi')
    CALL print_clock('commutator_Hx_psi')
  END SUBROUTINE i_ppsi_print_clock
  ! ================================================== !
  SUBROUTINE i_compute_ppsi(psi_, p_psi, iks)
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    INTEGER, INTENT(IN)::iks
    IF (lMomentum) CALL i_momentum(psi_, p_psi, iks)
    IF (lNonlocal) CALL i_nl_ppsi(psi_, p_psi, iks)
  END SUBROUTINE i_compute_ppsi
  ! ================================================== !
  !> compute canonical momentum. \
  !> p_psi = (k+G) psi_
  SUBROUTINE i_momentum(psi_, p_psi, iks)
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    INTEGER, INTENT(IN)::iks
    INTEGER:: ipol
    DO ipol = 1, 3
      CALL i_momentum_ipol(psi_, p_psi(:, :, ipol), iks, ipol)
    END DO
  END SUBROUTINE i_momentum
  SUBROUTINE i_momentum_ipol(psi_, p_psi, iks, ipol)
    USE klist, ONLY: xk, igk_k
    USE gvect, ONLY: g
    USE cell_base, ONLY: tpiba
    USE e_wvfct, ONLY: npw, noncolin
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::iks
    INTEGER, INTENT(IN)::ipol
    INTEGER::ibnd, ipw
    COMPLEX(DP)::k_val, kg_val
    k_val = xk(ipol, iks)
    DO ipw = 1, npw
      kg_val = (k_val + g(ipol, igk_k(ipw, iks)))*tpiba
      DO ibnd = 1, nbnd
        p_psi(ipw, ibnd) = kg_val*psi_(ipw, ibnd)
        IF (noncolin) p_psi(ipw + npwx, ibnd) = kg_val*psi_(ipw + npwx, ibnd)
      END DO
    END DO
  END SUBROUTINE i_momentum_ipol
  ! ================================================== !
  !> Ref. PP/src/compute_ppsi.f90
  SUBROUTINE i_nl_ppsi(psi_, p_psi, iks)
    USE uspp, ONLY: nkb
    USE becmod, ONLY: becp, bec_type, &
                      allocate_bec_type, deallocate_bec_type
    USE uspp, ONLY: vkb
    USE uspp_init, ONLY: init_us_2
    USE becmod, ONLY: calbec
    USE klist, ONLY: igk_k, xk
    USE e_wvfct, ONLY: npw
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(INOUT)::p_psi(npwx*npol, nbnd, 3)
    INTEGER, INTENT(IN)::iks
    INTEGER::ipol
    REAL(DP)::vpol(3)
    TYPE(bec_type)::becp2
    COMPLEX(DP)::dpsi(npwx*npol, nbnd)
    !
    CALL allocate_bec_type(nkb, nbnd, becp)
    CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
    CALL calbec(npw, vkb, psi_, becp, nbnd)

    CALL allocate_bec_type(nkb, nbnd, becp2)
    DO ipol = 1, 3
      vpol = 0.D0
      vpol(ipol) = 1.D0
      CALL e_commutator_Hx_psi(iks, nbnd, vpol, becp, becp2, dpsi, psi_)
      dpsi = dpsi*(0.0_DP, 0.5_DP)
      p_psi(:, :, ipol) = p_psi(:, :, ipol) + dpsi
    END DO
    CALL deallocate_bec_type(becp2)

    CALL deallocate_bec_type(becp)
  END SUBROUTINE i_nl_ppsi
  ! ================================================== !
  SUBROUTINE i_compute_pmat(psi_, p_psi, p_mat, iks)
    USE uspp, ONLY: okvan
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
    INTEGER, INTENT(IN)::iks
    CALL start_clock('i_compute_pmat')
    IF (.NOT. okvan) THEN
      p_psi = (0.0_DP, 0.0_DP)
      p_mat = (0.0_DP, 0.0_DP)
      CALL i_compute_ppsi(psi_, p_psi, iks)
      CALL i_observ_G_pol(p_psi, p_mat)
    ELSE
      CALL i_compute_p(p_psi, p_mat, iks)
    END IF
    CALL stop_clock('i_compute_pmat')
  END SUBROUTINE i_compute_pmat
  ! ================================================== !
  !> Ref. PP/src/write_p_avg.f90
  SUBROUTINE i_compute_p(p_psi, p_mat, iks)
    USE kinds, ONLY: DP
    USE mp, ONLY: mp_sum
    USE mp_bands, ONLY: intra_bgrp_comm
    USE uspp, ONLY: okvan
    USE wavefunctions, ONLY: evc
    USE io_files, ONLY: restart_dir
    USE e_wvfct, ONLY: nbnd, npwx, npol
    USE wvfct, ONLY: et, npw
    USE klist, ONLY: xk, igk_k
    USE uspp, ONLY: vkb, nkb
    USE becmod, ONLY: allocate_bec_type, deallocate_bec_type
    USE uspp_init, ONLY: init_us_2
    USE becmod, ONLY: becp, calbec
    USE pw_restart_new, ONLY: read_collected_wfc
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
    INTEGER, INTENT(in)::iks
    COMPLEX(DP), ALLOCATABLE :: ppsi(:, :), ppsi_us(:, :)
    REAL(DP)::jet
    INTEGER::ipol, jbnd, ndim
    COMPLEX(DP)::za, zb, zc
    za = (1.D0, 0.D0)
    zb = (0.D0, 0.D0)
    zc = (0.D0, 0.5D0)
    ndim = npwx*npol
    ALLOCATE (ppsi(npwx*npol, nbnd))
    ALLOCATE (ppsi_us(npwx*npol, nbnd))
    CALL allocate_bec_type(nkb, nbnd, becp)
    CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
    CALL calbec(npw, vkb, evc, becp, nbnd)
    !
    p_mat = CMPLX(0._DP, 0._DP, kind=dp)
    DO ipol = 1, 3
      CALL start_clock('compute_ppsi')
      CALL compute_ppsi(ppsi, ppsi_us, iks, ipol, nbnd, 1)
      CALL stop_clock('compute_ppsi')
      !... \sum_G evc^H * ppsi_us * i/2(et_m - et_n)
      IF (okvan) THEN
        CALL zgemm('C', 'N', nbnd, nbnd, ndim, za, evc(1, 1), SIZE(evc, 1), &
                   ppsi_us(1, 1), SIZE(ppsi_us, 1), &
                   zb, p_mat(1, 1, ipol), nbnd)
        DO jbnd = 1, nbnd
          jet = et(jbnd, iks)
          p_mat(1:nbnd, jbnd, ipol) = p_mat(1:nbnd, jbnd, ipol)*zc*(et(1:nbnd, iks) - jet)
        END DO
        zb = (1.D0, 0.D0)
      END IF

      !... \sum_G evc^H * ppsi
      IF (.NOT. (lMomentum .OR. lNonlocal)) THEN
        ! nothing
      ELSE
        IF (lMomentum .AND. lNonlocal) THEN
          p_psi(:, :, ipol) = ppsi
        ELSE IF (lMomentum) THEN
          CALL i_momentum_ipol(evc, p_psi(:, :, ipol), iks, ipol)
        ELSE IF (lNonlocal) THEN
          CALL i_momentum_ipol(evc, p_psi(:, :, ipol), iks, ipol)
          p_psi(:, :, ipol) = ppsi - p_psi(:, :, ipol)
        END IF

        CALL zgemm('C', 'N', nbnd, nbnd, ndim, za, evc(1, 1), SIZE(evc, 1), &
                   p_psi(1, 1, ipol), SIZE(ppsi, 1), &
                   zb, p_mat(1, 1, ipol), nbnd)
      END IF
    END DO
    DEALLOCATE (ppsi)
    DEALLOCATE (ppsi_us)
    CALL mp_sum(p_mat, intra_bgrp_comm)
    CALL deallocate_bec_type(becp)
  END SUBROUTINE i_compute_p
END MODULE i_ppsi
