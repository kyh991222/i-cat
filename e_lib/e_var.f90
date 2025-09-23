MODULE e_var
  USE kinds, ONLY: DP
  IMPLICIT NONE
  REAL(DP)::eps = 1.0D-8 !< small value (avoid division by zero)
  REAL(DP)::eta = 1.0D-12 !< small value for i*eta in denominators
  LOGICAL::lUS = .TRUE. !< to force okvan
CONTAINS
  SUBROUTINE e_var_setup()
    USE io_files, ONLY: stdout
    USE uspp, ONLY: okvan
    WRITE (stdout, '(5X, A, D15.6)') "eps: ", eps
    IF ((.NOT. lUS) .AND. okvan) THEN
      WRITE (stdout, '(5X, A)') 'Force: okvan = .FALSE.'
      okvan = .FALSE.
    END IF
  END SUBROUTINE e_var_setup
END MODULE e_var
