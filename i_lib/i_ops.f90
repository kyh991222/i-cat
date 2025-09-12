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
!> O_mat = < evc | bpsi >
!> wrapper for each pol
SUBROUTINE i_observ_pol(bpsi, O_mat)
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: npwx, npol, nbnd, evc
  COMPLEX(DP), INTENT(IN) :: bpsi(npwx*npol, nbnd, 3)
  COMPLEX(DP), INTENT(OUT) :: O_mat(nbnd, nbnd, 3)
  INTEGER::ipol
  O_mat = 0.0_DP
  DO ipol = 1, 3
    CALL i_observ(evc, bpsi(:, :, ipol), O_mat(:, :, ipol))
  END DO
END SUBROUTINE i_observ_pol
SUBROUTINE i_observ_diag(apsi, bpsi, observ)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE e_wvfct, ONLY: npw, npwx, npol, nbnd, noncolin
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)  :: apsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(IN)  :: bpsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT) :: observ(nbnd)
  INTEGER::ibnd, ipw
  !
  observ = 0.0_DP
  DO ibnd = 1, nbnd
    DO ipw = 1, npw
      observ(ibnd) = observ(ibnd) + CONJG(apsi(ipw, ibnd))*bpsi(ipw, ibnd)
      IF (noncolin) THEN
        observ(ibnd) = observ(ibnd) + CONJG(apsi(ipw + npwx, ibnd))*bpsi(ipw + npwx, ibnd)
      END IF
    END DO
  END DO
  CALL mp_sum(observ, intra_bgrp_comm)
END SUBROUTINE i_observ_diag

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
      s_psi(1:npwx, :) = -zi*psi_(npwx + 1:2*npwx, :)
      s_psi(npwx + 1:2*npwx, :) = zi*psi_(1:npwx, :)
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
