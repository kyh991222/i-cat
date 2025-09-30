MODULE e_const
  USE kinds, ONLY: DP
  USE constants, ONLY: e2, ELECTRON_SI, H_PLANCK_SI, tpi
  IMPLICIT NONE
  COMPLEX(DP), PARAMETER::zi = (0.0_DP, 1.0_DP)
  REAL(DP), PARAMETER::m_inv = 2.0_DP !< mass of electron (inv.)
  REAL(DP), PARAMETER::hbar = 1.0_DP !< hbar = 1
  REAL(DP), PARAMETER::e = DSQRT(e2)
  REAL(DP), PARAMETER::Siemens_Ry2SI &
                        = (ELECTRON_SI**2)/(H_PLANCK_SI/tpi) &
                        !< (e^2/hbar) in SI
                        /(e2/hbar) !< (e^2/hbar) in Ryd.

  REAL(DP), PARAMETER::inf_real = HUGE(DP)
END MODULE e_const
