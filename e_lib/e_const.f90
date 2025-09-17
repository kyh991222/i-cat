MODULE e_const
  USE kinds, ONLY: DP
  USE constants, ONLY: e2
  IMPLICIT NONE
  COMPLEX(DP), PARAMETER::zi = (0.0_DP, 1.0_DP)
  REAL(DP), PARAMETER::m_inv = 2.0_DP !< mass of electron (inv.)
  REAL(DP), PARAMETER::e = DSQRT(e2)
  REAL(DP), PARAMETER::inf_real = HUGE(DP)
END MODULE e_const
