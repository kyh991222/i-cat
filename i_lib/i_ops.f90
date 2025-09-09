!> observ_mn = \sum_G <apsi_mG | bpsi_nG>
SUBROUTINE i_observ(apsi, bpsi, observ)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE e_wvfct, ONLY: npwx, npol, nbnd
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)  :: apsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(IN)  :: bpsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT) :: observ(nbnd, nbnd)
  !
  CALL zgemm('C', 'N', nbnd, nbnd, npwx*npol, (1.D0, 0.D0), apsi(1, 1), SIZE(apsi, 1), &
             bpsi(1, 1), SIZE(bpsi, 1), &
             (0.D0, 0.D0), observ(1, 1), nbnd)
  CALL mp_sum(observ, intra_bgrp_comm)
END SUBROUTINE i_observ

!> compute canonical momentum. \
!> p_psi = (k+G) psi_
SUBROUTINE i_ppsi(psi_, p_psi, iks)
  USE kinds, ONLY: DP
  USE klist, ONLY: xk
  USE gvect, ONLY: g
  USE cell_base, ONLY: tpiba
  USE e_wvfct, ONLY: nks, ngk, igk_k, npw, npwx, nbnd, npol, noncolin
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd, 3)
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd, ipol, ipw
  COMPLEX(DP)::k_val, kg_val
  !
  DO ipol = 1, 3
    k_val = xk(ipol, iks)
    DO ipw = 1, npw
      kg_val = (k_val + g(ipol, igk_k(ipw, iks)))*tpiba
      DO ibnd = 1, nbnd
        p_psi(ipw, ibnd, ipol) = kg_val*psi_(ipw, ibnd)
        IF (noncolin) p_psi(ipw + npwx, ibnd, ipol) = kg_val*psi_(ipw + npwx, ibnd)
      END DO
    END DO
  END DO
END SUBROUTINE i_ppsi

!> s_psi = (sigma) psi_
!> Apply pauli matrices
SUBROUTINE i_spsi(psi_, s_psi, apol, iks)
  USE kinds, ONLY: DP
  USE i_const, ONLY: zi
  USE e_wvfct, ONLY: npwx, npol, nbnd, lsda, noncolin
  USE lsda_mod, ONLY: isk
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT)::s_psi(npwx*npol, nbnd)
  INTEGER, INTENT(IN)::apol
  INTEGER, INTENT(IN)::iks
  !
  IF (lsda) THEN
    IF (apol == 3) THEN !> sigma_z
      IF (isk(iks) == 1) THEN
        s_psi(1:npwx, :) = psi_(1:npwx, :)
      ELSE IF (isk(iks) == 2) THEN
        s_psi(1:npwx, :) = -psi_(1:npwx, :)
      END IF
    END IF
  ELSE IF (noncolin) THEN
    SELECT CASE (apol)
    CASE (1) !> sigma_x
      s_psi(1:npwx, :) = psi_(npwx + 1:2*npwx, :)
      s_psi(npwx + 1:2*npwx, :) = psi_(1:npwx, :)
    CASE (2) !> sigma_y
      s_psi(1:npwx, :) = zi*psi_(npwx + 1:2*npwx, :)
      s_psi(npwx + 1:2*npwx, :) = -zi*psi_(1:npwx, :)
    CASE (3) !> sigma_z
      s_psi(1:npwx, :) = psi_(1:npwx, :)
      s_psi(npwx + 1:2*npwx, :) = -psi_(npwx + 1:2*npwx, :)
    END SELECT
  ELSE
    CALL errore("i_spsi", "spinless calculation (nspin=1) is given", 1)
  END IF
END SUBROUTINE i_spsi

!> Apply Orbital Momentum Angular Operator
SUBROUTINE i_lpsi()
END SUBROUTINE i_lpsi

!> Apply Spin-Lattice Interaction field Operator
SUBROUTINE i_lambda_psi()
END SUBROUTINE i_lambda_psi
