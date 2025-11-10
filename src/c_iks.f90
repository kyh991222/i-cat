SUBROUTINE c_iks_start(code)
  USE e_wvfct, ONLY: iks, e_iks_start, &
                     i_print_iks, e_get_evc
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CALL e_iks_start()
  IF (MOD(iks, 25) == 1) CALL i_print_iks(iks - 1, code)
  !
  CALL e_get_evc()
END SUBROUTINE c_iks_start
