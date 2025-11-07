MODULE e_var
  USE kinds, ONLY: DP
  IMPLICIT NONE
  REAL(DP)::eps = 1.0D-8 !< small value (avoid division by zero)
  REAL(DP)::eta = 0.0_DP !< small value for i*eta in denominators
CONTAINS
  SUBROUTINE e_var_setup()
    USE io_files, ONLY: stdout
    USE uspp, ONLY: okvan
    WRITE (stdout, '(5X, A, D15.6)') "eps: ", eps
  END SUBROUTINE e_var_setup
END MODULE e_var
