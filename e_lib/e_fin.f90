SUBROUTINE e_fin(code, date, time)
  USE environment, ONLY: environment_end
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CHARACTER(LEN=*), INTENT(IN) :: date
  CHARACTER(LEN=*), INTENT(IN) :: time
  !
  CALL stop_clock('calculation')
  CALL print_clock_pw()
  CALL print_clock('init')
  CALL print_clock('calculation')
  CALL environment_end(code)
  WRITE (stdout, *) "Compiled on: ", date, ' ', time
  CALL stop_pp()
  CALL do_stop()
END SUBROUTINE e_fin
