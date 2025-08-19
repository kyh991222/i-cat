MODULE i_const
  USE kinds, ONLY: DP
  IMPLICIT NONE
  COMPLEX(DP), PARAMETER::zi = (0.0_DP, 1.0_DP)
  REAL(DP), PARAMETER::m_inv = 2.0_DP !< mass of electron (inv.)
END MODULE i_const
