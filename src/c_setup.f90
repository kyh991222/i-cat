SUBROUTINE c_setup()
  USE c_var, ONLY: c_var_setup
  USE e_Ef, ONLY: e_Ef_setup
  USE i_ppsi, ONLY: i_ppsi_setup
  IMPLICIT NONE
  CALL c_var_setup()
  CALL e_Ef_setup()
  CALL i_ppsi_setup()
END SUBROUTINE c_setup
