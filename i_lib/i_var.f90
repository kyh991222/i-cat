MODULE i_var
  USE kinds, ONLY: DP
  IMPLICIT NONE
  REAL(DP)::eps = 1.0D-8 !< small value (avoid division by zero)
END MODULE i_var
