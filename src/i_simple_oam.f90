SUBROUTINE i_simple_oam_init()
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: nks, nbnd
  USE i_simple_vars, ONLY: var_nk
  IMPLICIT NONE
  ALLOCATE (var_nk(nbnd, nks))
  var_nk = 0.0_DP
END SUBROUTINE i_simple_oam_init
! ================================================== !
SUBROUTINE i_simple_oam_body(iks)
  USE kinds, ONLY: DP
  USE wavefunctions, ONLY: evc
  USE uspp, ONLY: okvan
  USE i_ppsi, ONLY: lMomentum, lNonlocal, i_compute_pmat
  USE e_Ef, ONLY: e_get_wg
  USE e_wvfct, ONLY: npwx, npol, nbnd
  USE i_simple_vars, ONLY: var_nk, var_pol, &
                           lMix, lwrite_hermite
  IMPLICIT NONE
  LOGICAL::okvan_tmp
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd, apol
  COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
  COMPLEX(DP)::p_mat1(nbnd, nbnd, 3)
  REAL(DP)::L_mat1(nbnd, 3)
  COMPLEX(DP), ALLOCATABLE::p_mat2(:, :, :)
  REAL(DP), ALLOCATABLE::L_mat2(:, :)
  COMPLEX(DP), ALLOCATABLE::var_mna(:, :, :)
  REAL(DP)::wg
  !
  IF (.NOT. lmix) THEN
    CALL i_compute_pmat(evc, p_psi, p_mat1, iks)
    IF (lwrite_hermite) THEN
      ALLOCATE (var_mna(nbnd, nbnd, 3))
      CALL i_Lmat(p_mat1, p_mat1, var_mna, iks)
      CALL i_write_Hermite(nbnd, var_mna, iks)
      DO apol = 1, 3
        DO ibnd = 1, nbnd
          L_mat1(ibnd, apol) = var_mna(ibnd, ibnd, apol)
        END DO
      END DO
    ELSE
      CALL i_Lmat_diag(p_mat1, p_mat1, L_mat1, iks)
    END IF
  ELSE
    ALLOCATE (p_mat2(nbnd, nbnd, 3))
    ALLOCATE (L_mat2(nbnd, 3))
    p_mat1 = (0.0_DP, 0.0_DP)
    p_mat2 = (0.0_DP, 0.0_DP)
    ! V_NL
    lMomentum = .FALSE.
    lNonlocal = .TRUE.
    okvan_tmp = okvan
    CALL i_compute_pmat(evc, p_psi, p_mat1, iks)
    ! k+G
    lMomentum = .TRUE.
    lNonlocal = .FALSE.
    okvan = .FALSE.
    CALL i_compute_pmat(evc, p_psi, p_mat2, iks)

    okvan = okvan_tmp
    CALL i_Lmat_diag(p_mat1, p_mat2, L_mat1, iks)
    CALL i_Lmat_diag(p_mat2, p_mat1, L_mat2, iks)
    L_mat1 = L_mat1 + L_mat2
    DEALLOCATE (p_mat2, L_mat2)
  END IF

  DO ibnd = 1, nbnd
    wg = e_get_wg(ibnd, iks)
    IF (wg > 1.0D-12) &
      var_pol(1:3) = var_pol(1:3) + wg*L_mat1(ibnd, 1:3)
    var_nk(ibnd, iks) = L_mat1(ibnd, 3)
  END DO
END SUBROUTINE i_simple_oam_body
SUBROUTINE i_simple_rxp_body(iks)
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: nbnd
  USE e_Ef, ONLY: e_get_wg
  USE i_simple_vars, ONLY: var_nk, var_pol
  IMPLICIT NONE
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd
  REAL(DP)::wg
  COMPLEX(DP)::rxp_mat(nbnd, nbnd, 3)
  !
  CALL i_rxp_mat(rxp_mat, iks)
  DO ibnd = 1, nbnd
    wg = e_get_wg(ibnd, iks)
    IF (wg > 1.0D-12) &
      var_pol(1:3) = var_pol(1:3) + wg*REAL(rxp_mat(ibnd, ibnd, 1:3), DP)
    var_nk(ibnd, iks) = REAL(rxp_mat(ibnd, ibnd, 3), DP)
  END DO
END SUBROUTINE i_simple_rxp_body
SUBROUTINE i_simple_rHr_body(iks)
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: nbnd
  USE e_Ef, ONLY: e_get_wg
  USE i_simple_vars, ONLY: var_nk, var_pol
  IMPLICIT NONE
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd
  REAL(DP)::wg
  REAL(DP)::rHr_mat(nbnd, 3)
  !
  CALL i_Lmat_rHr(rHr_mat, iks)
  DO ibnd = 1, nbnd
    wg = e_get_wg(ibnd, iks)
    IF (wg > 1.0D-12) &
      var_pol(1:3) = var_pol(1:3) + wg*rHr_mat(ibnd, 1:3)
    var_nk(ibnd, iks) = rHr_mat(ibnd, 3)
  END DO
END SUBROUTINE i_simple_rHr_body
! ================================================== !
SUBROUTINE i_simple_oam_fin()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_pools, ONLY: inter_pool_comm
  USE io_files, ONLY: stdout
  USE klist, ONLY: nkstot
  USE io_files, ONLY: ionode
  USE lsda_mod, ONLY: isk
  USE e_wvfct, ONLY: nbnd, nks, lsda
  USE i_simple_vars, ONLY: var_nk, var_pol
  IMPLICIT NONE
  INTEGER::ibnd, iks, ikup, ikdw, idx
  INTEGER, PARAMETER::iunit1 = 152, iunit2 = 153
  REAL(DP)::oam(nbnd, nkstot)
  !
  CALL mp_sum(var_pol, inter_pool_comm)
  CALL poolcollect(nbnd, nks, var_nk, nkstot, oam)
  IF (.NOT. ionode) THEN
    DEALLOCATE (var_nk)
    RETURN
  END IF

  IF (.NOT. lsda) THEN
    OPEN (unit=iunit1, file='OAM.dat')
    WRITE (iunit1, '(A)') '# Units: hbar/2 (spin), mu_B(m_orb)'
    WRITE (iunit1, '(A)') '# ibnd, iks, oam'
    DO ibnd = 1, nbnd
      DO iks = 1, nkstot
        WRITE (iunit1, '(I5, I5, F15.6)') ibnd, iks, oam(ibnd, iks)
      END DO
    END DO
    CLOSE (iunit1)
    DEALLOCATE (var_nk)
  ELSE
    OPEN (unit=iunit1, file='OAM.up.dat')
    OPEN (unit=iunit2, file='OAM.dw.dat')
    WRITE (iunit1, '(A)') '# Units: hbar/2 (spin), mu_B(m_orb)'
    WRITE (iunit2, '(A)') '# Units: hbar/2 (spin), mu_B(m_orb)'
    WRITE (iunit1, '(A)') '# ibnd, iks, oam'
    WRITE (iunit2, '(A)') '# ibnd, iks, oam'
    DO ibnd = 1, nbnd
      ikup = 0
      ikdw = 0
      DO iks = 1, nkstot
        IF (isk(iks) == 1) THEN
          ikup = ikup + 1
          WRITE (iunit1, '(I5, I5, F15.6)') ibnd, ikup, oam(ibnd, iks)
        ELSE
          ikdw = ikdw + 1
          WRITE (iunit2, '(I5, I5, F15.6)') ibnd, ikdw, oam(ibnd, iks)
        END IF
      END DO
    END DO
    CLOSE (iunit1)
    CLOSE (iunit2)
    DEALLOCATE (var_nk)
  END IF
  WRITE (stdout, '(5X, A, 3F15.6)') 'Simple OAM:', (var_pol(idx), idx=1, 3)
END SUBROUTINE i_simple_oam_fin
