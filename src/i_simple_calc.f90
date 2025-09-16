SUBROUTINE i_simple_calc_init()
  USE i_simple_vars, ONLY: calculation
  IMPLICIT NONE
  IF (calculation == 'spin') THEN
    CALL i_simple_spin_init()
  ELSE IF (calculation == 'OAM') THEN
    CALL i_simple_oam_init()
  END IF
END SUBROUTINE i_simple_calc_init
! ================================================== !
SUBROUTINE i_simple_calc_body(O_psi, O_mat, iks)
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: npw, nbnd
  USE i_simple_vars, ONLY: calculation
  IMPLICIT NONE
  COMPLEX(DP), INTENT(OUT)::O_psi(npw, nbnd)
  COMPLEX(DP), INTENT(OUT)::O_mat(nbnd)
  INTEGER, INTENT(IN)::iks
  IF (calculation == 'spin') THEN
    CALL i_simple_spin_body(O_psi, O_mat, iks)
  ELSE IF (calculation == 'OAM') THEN
    CALL i_simple_oam_body(iks)
  END IF
END SUBROUTINE i_simple_calc_body
! ================================================== !
SUBROUTINE i_simple_calc_fin()
  USE i_simple_vars, ONLY: calculation
  IMPLICIT NONE
  IF (calculation == 'spin') THEN
    CALL i_simple_spin_fin()
  ELSE IF (calculation == 'OAM') THEN
    CALL i_simple_oam_fin()
  END IF
END SUBROUTINE i_simple_calc_fin
