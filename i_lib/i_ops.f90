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

!> Apply Orbital Momentum Angular Operator (L)
SUBROUTINE i_Lpsi(v_mat, L_mat, iks)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: et
  USE i_var, ONLY: eps
  USE e_wvfct, ONLY: nbnd
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::v_mat(nbnd, nbnd, 3)
  REAL(DP), INTENT(OUT)::L_mat(nbnd, nbnd, 3)
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd, jbnd, kbnd
  INTEGER::ipol, jpol, kpol
  REAL(DP)::dE_km, dE_kn
  L_mat = (0.0_DP, 0.0_DP)
  DO ibnd = 1, nbnd
    DO jbnd = 1, nbnd
      DO kbnd = 1, nbnd
        dE_km = et(kbnd, iks) - et(ibnd, iks)
        IF (ABS(dE_km) <= eps) CYCLE
        dE_kn = et(kbnd, iks) - et(jbnd, iks)
        IF (ABS(dE_kn) <= eps) CYCLE
        !
        DO kpol = 1, 3
          ipol = MOD(kpol, 3) + 1
          jpol = MOD(kpol + 1, 3) + 1
          !
          L_mat(ibnd, jbnd, kpol) = L_mat(ibnd, jbnd, kpol) &
                                    + AIMAG((v_mat(ibnd, kbnd, ipol)*v_mat(kbnd, jbnd, jpol) &
                                             - v_mat(ibnd, kbnd, jpol)*v_mat(kbnd, jbnd, ipol)) &
                                            *(1.D0/dE_kn + 1.D0/dE_km))
        END DO
      END DO
    END DO
  END DO
END SUBROUTINE i_Lpsi

!> Apply Spin-Lattice Interaction field Operator (Lambda)
SUBROUTINE i_Lambda_psi()
END SUBROUTINE i_Lambda_psi
