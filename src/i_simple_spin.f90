SUBROUTINE i_simple_spin_init()
  USE kinds, ONLY: DP
  USE mp_global, ONLY: intra_bgrp_comm
  USE scf, ONLY: rho
  USE lsda_mod, ONLY: lsda
  USE noncollin_module, ONLY: noncolin
  USE uspp, ONLY: okvan, nkb, becsum
  USE uspp_param, ONLY: nhm
  USE becmod, ONLY: allocate_bec_type, becp
  USE e_wvfct, ONLY: nbnd, nks
  USE i_simple_vars, ONLY: lQE, var_nk
  IMPLICIT NONE
  IF (.NOT. (lsda .OR. noncolin)) &
    CALL errore("i_simple", "Given spinless is not proper for spin.", 1)

  IF (lQE) THEN
    rho%of_r = 0.0_DP
    IF (okvan) CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
    IF (nhm > 0) becsum(:, :, :) = 0.D0
  ELSE
    ALLOCATE (var_nk(nbnd, nks))
  END IF
END SUBROUTINE i_simple_spin_init
! ================================================== !
SUBROUTINE i_simple_spin_body(O_psi, O_mat, iks)
  USE kinds, ONLY: DP
  USE klist, ONLY: wk, xk, igk_k
  USE lsda_mod, ONLY: current_spin, lsda
  USE uspp, ONLY: okvan, nkb, vkb
  USE uspp_init, ONLY: init_us_2
  USE wvfct, ONLY: et
  USE wavefunctions, ONLY: evc
  USE e_Ef, ONLY: e_get_wg
  USE e_wvfct, ONLY: npw, nbnd
  USE i_simple_vars, ONLY: lQE, lwrite_hermite, &
                           var_pol, var_nk
  IMPLICIT NONE
  COMPLEX(DP), INTENT(OUT)::O_psi(npw, nbnd)
  COMPLEX(DP), INTENT(OUT)::O_mat(nbnd)
  COMPLEX(DP), ALLOCATABLE::var_mn(:, :)
  INTEGER, INTENT(IN)::iks
  INTEGER::apol, ibnd
  COMPLEX(DP)::max_diff
  REAL(DP)::wg
  !
  !
  IF (lQE) THEN
    IF (nkb > 0) CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
    ! TODO: code changes not coresponding to move to imeow.
    IF (okvan) CALL sum_bec(iks, current_spin, 1, nbnd, nbnd)
    CALL e_add_rho_r_k(evc, iks)
  ELSE
    DO apol = 1, 3
      IF (lsda .AND. apol /= 3) CYCLE
      CALL i_pauli_matrices(evc, O_psi, apol, iks)

      IF (lwrite_hermite) THEN
        ALLOCATE (var_mn(nbnd, nbnd))
        var_mn = (0.0_DP, 0.0_DP)
        CALL i_observ_G(evc, O_psi, var_mn)
        CALL i_write_Hermite(nbnd, var_mn, iks)
        DO ibnd = 1, nbnd
          O_mat(ibnd) = var_mn(ibnd, ibnd)
        END DO
        DEALLOCATE (var_mn)
      ELSE
        O_mat = (0.0_DP, 0.0_DP)
        CALL i_observ_G_diag(evc, O_psi, O_mat)
      END IF

      DO ibnd = 1, nbnd
        wg = e_get_wg(ibnd, iks)
        IF (wg > 1.0D-12) &
          var_pol(apol) = var_pol(apol) + wg*DBLE(O_mat(ibnd))
        var_nk(ibnd, iks) = DBLE(O_mat(ibnd))
      END DO
    END DO
  END IF

END SUBROUTINE i_simple_spin_body
! ================================================== !
SUBROUTINE i_simple_spin_fin()
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: inter_pool_comm, intra_bgrp_comm
  USE klist, ONLY: nkstot
  USE scf, ONLY: rho
  USE lsda_mod, ONLY: lsda, isk
  USE noncollin_module, ONLY: noncolin
  USE fft_base, ONLY: dfftp
  USE cell_base, ONLY: omega
  USE uspp, ONLY: okvan, becsum
  USE becmod, ONLY: deallocate_bec_type, becp
  USE e_wvfct, ONLY: nbnd, nks
  USE i_simple_vars, ONLY: lQE, var_pol, var_nk
  IMPLICIT NONE
  INTEGER::iir, idx, ibnd, iks, ikup, ikdw
  INTEGER::iunit1 = 151, iunit2 = 152
  REAL(DP)::simple_spin(nbnd, nkstot)
  !
  !
  IF (lQE) THEN
    ! TODO: code changes not coresponding to move to imeow.
    CALL mp_sum(becsum, inter_pool_comm)
    CALL e_sync_rho()
    IF (okvan) CALL deallocate_bec_type(becp)
    IF (lsda) THEN
      DO iir = 1, dfftp%nnr
        var_pol(3) = var_pol(3) + rho%of_r(iir, 2)
      END DO
    ELSE IF (noncolin) THEN
      DO iir = 1, dfftp%nnr
        var_pol(1) = var_pol(1) + rho%of_r(iir, 2)
        var_pol(2) = var_pol(2) + rho%of_r(iir, 3)
        var_pol(3) = var_pol(3) + rho%of_r(iir, 4)
      END DO
    END IF
    var_pol = var_pol*omega/(dfftp%nr1*dfftp%nr2*dfftp%nr3)
    CALL mp_sum(var_pol, intra_bgrp_comm)
  ELSE
    CALL mp_sum(var_pol, inter_pool_comm)
    CALL poolcollect(nbnd, nks, var_nk, nkstot, simple_spin)

    IF (.NOT. lsda) THEN
      OPEN (unit=iunit1, file='Spin.dat')
      WRITE (iunit1, '(A)') '# Units: hbar/2 (spin), mu_B(m_spin)'
      WRITE (iunit1, '(A)') '# ibnd, iks, spin'
      DO ibnd = 1, nbnd
        DO iks = 1, nkstot
          WRITE (iunit1, '(I5, I5, F15.6)') ibnd, iks, simple_spin(ibnd, iks)
        END DO
      END DO
      CLOSE (iunit1)
    ELSE
      OPEN (unit=iunit1, file='Spin.up.dat')
      OPEN (unit=iunit2, file='Spin.dw.dat')
      WRITE (iunit1, '(A)') '# Units: hbar/2 (spin), mu_B(m_spin)'
      WRITE (iunit2, '(A)') '# Units: hbar/2 (spin), mu_B(m_spin)'
      WRITE (iunit1, '(A)') '# ibnd, iks, spin'
      WRITE (iunit2, '(A)') '# ibnd, iks, spin'
      DO ibnd = 1, nbnd
        ikup = 0
        ikdw = 0
        DO iks = 1, nkstot
          IF (isk(iks) == 1) THEN
            ikup = ikup + 1
            WRITE (iunit1, '(I5, I5, F15.6)') ibnd, ikup, simple_spin(ibnd, iks)
          ELSE
            ikdw = ikdw + 1
            WRITE (iunit2, '(I5, I5, F15.6)') ibnd, ikdw, simple_spin(ibnd, iks)
          END IF
        END DO
      END DO
      CLOSE (iunit1)
      CLOSE (iunit2)
    END IF
    DEALLOCATE (var_nk)
  END IF
  !
  WRITE (stdout, '(5X, A, 3F15.6)') 'Simple Spin:', (var_pol(idx), idx=1, 3)
END SUBROUTINE i_simple_spin_fin
