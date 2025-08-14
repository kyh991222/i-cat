SUBROUTINE e_fin(code)
  USE environment, ONLY: environment_end
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  !
  CALL print_clock_pw()
  CALL environment_end(code)
  WRITE (stdout, *) "Compiled on: ", __DATE__, ' ', __TIME__
  CALL stop_pp()
  CALL do_stop()
END SUBROUTINE e_fin
