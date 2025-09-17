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
  USE i_ppsi, ONLY: i_compute_pmat
  USE e_wvfct, ONLY: npwx, npol, nbnd, evc
  USE i_simple_vars, ONLY: var_nk, calculation
  IMPLICIT NONE
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd
  COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
  COMPLEX(DP)::p_mat(nbnd, nbnd, 3)
  REAL(DP)::L_mat(nbnd, nbnd, 3)
  !
  CALL i_compute_pmat(evc, p_psi, p_mat, iks)
  IF (calculation == 'OAM') THEN
    CALL i_Lpsi(p_mat, L_mat, iks)
  ELSE IF (calculation == 'rxp') THEN
    CALL i_rxp_psi(L_mat, iks)
  END IF
  WRITE (*, *) 'sadfsadfsadg'
  DO ibnd = 1, nbnd
    var_nk(ibnd, iks) = L_mat(ibnd, ibnd, 3)
  END DO
  WRITE (*, *) 'hsdafsadf'
END SUBROUTINE i_simple_oam_body
! ================================================== !
SUBROUTINE i_simple_oam_fin()
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout
  USE klist, ONLY: nkstot
  USE e_wvfct, ONLY: nbnd, nks
  USE i_simple_vars, ONLY: var_nk
  IMPLICIT NONE
  INTEGER::ibnd, iks
  INTEGER, PARAMETER::iunit = 152
  REAL(DP)::oam(nbnd, nkstot)
  !
  WRITE (*, *) 'bhfdsgfsdfa'
  OPEN (unit=iunit, file='OAM.dat')
  CALL poolcollect(nbnd, nks, var_nk, nkstot, oam)
  WRITE (iunit, '(A)') '# ibnd, iks, oam'
  DO ibnd = 1, nbnd
    DO iks = 1, nkstot
      WRITE (iunit, '(I5, I5, F15.6)') ibnd, iks, oam(ibnd, iks)
    END DO
  END DO
  CLOSE (iunit)
  DEALLOCATE (var_nk)
END SUBROUTINE i_simple_oam_fin
