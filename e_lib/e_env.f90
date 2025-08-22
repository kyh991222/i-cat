SUBROUTINE e_env(code)
  USE mp_global, ONLY: mp_startup
  USE environment, ONLY: environment_start
  USE input_parameters, ONLY: outdir
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CALL mp_startup()
  CALL environment_start(code)
  CALL start_clock('init')
  IF (TRIM(outdir) == ' ') outdir = './'
END SUBROUTINE e_env
