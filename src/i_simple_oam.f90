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
  USE uspp, ONLY: okvan
  USE i_ppsi, ONLY: lMomentum, lNonlocal, i_compute_pmat
  USE e_wvfct, ONLY: npwx, npol, nbnd, evc
  USE i_simple_vars, ONLY: var_nk, lMix
  IMPLICIT NONE
  LOGICAL::okvan_tmp
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd
  COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
  COMPLEX(DP)::p_mat1(nbnd, nbnd, 3)
  REAL(DP)::L_mat1(nbnd, nbnd, 3)
  COMPLEX(DP), ALLOCATABLE::p_mat2(:, :, :)
  REAL(DP), ALLOCATABLE::L_mat2(:, :, :)
  !
  IF (.NOT. lmix) THEN
    CALL i_compute_pmat(evc, p_psi, p_mat1, iks)
    CALL i_Lpsi(p_mat1, p_mat1, L_mat1, iks)
  ELSE
    ALLOCATE (p_mat2(nbnd, nbnd, 3))
    ALLOCATE (L_mat2(nbnd, nbnd, 3))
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
    CALL i_Lpsi(p_mat1, p_mat2, L_mat1, iks)
    CALL i_Lpsi(p_mat2, p_mat1, L_mat2, iks)
    L_mat1 = L_mat1 + L_mat2
    DEALLOCATE (p_mat2, L_mat2)
  END IF

  DO ibnd = 1, nbnd
    var_nk(ibnd, iks) = L_mat1(ibnd, ibnd, 3)
  END DO
END SUBROUTINE i_simple_oam_body
SUBROUTINE i_simple_rxp_body(iks)
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: nbnd
  USE i_simple_vars, ONLY: var_nk
  IMPLICIT NONE
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd
  COMPLEX(DP)::rxp_mat(nbnd, nbnd, 3)
  !
  CALL i_rxp_psi(rxp_mat, iks)
  DO ibnd = 1, nbnd
    var_nk(ibnd, iks) = REAL(rxp_mat(ibnd, ibnd, 3), DP)
  END DO
END SUBROUTINE i_simple_rxp_body
! ================================================== !
SUBROUTINE i_simple_oam_fin()
  USE kinds, ONLY: DP
  USE klist, ONLY: nkstot
  USE io_files, ONLY: ionode
  USE e_wvfct, ONLY: nbnd, nks
  USE i_simple_vars, ONLY: var_nk, unit_factor
  IMPLICIT NONE
  INTEGER::ibnd, iks
  INTEGER, PARAMETER::iunit = 152
  REAL(DP)::oam(nbnd, nkstot)
  !
  var_nk = var_nk*unit_factor
  CALL poolcollect(nbnd, nks, var_nk, nkstot, oam)
  IF (.NOT. ionode) THEN
    DEALLOCATE (var_nk)
    RETURN
  END IF

  OPEN (unit=iunit, file='OAM.dat')
  WRITE (iunit, '(A)') '# ibnd, iks, oam'
  DO ibnd = 1, nbnd
    DO iks = 1, nkstot
      WRITE (iunit, '(I5, I5, F15.6)') ibnd, iks, oam(ibnd, iks)
    END DO
  END DO
  CLOSE (iunit)
  DEALLOCATE (var_nk)
END SUBROUTINE i_simple_oam_fin
