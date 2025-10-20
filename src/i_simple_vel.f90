SUBROUTINE i_simple_vel_init()
  USE i_simple_vars, ONLY: lwrite_hermite
  IMPLICIT NONE
  IF (.NOT. lwrite_hermite) THEN
    CALL errore("i_simple_vel_init", &
                "lwrite_hermite == .FALSE. is not implemented.", 1)
  END IF
END SUBROUTINE i_simple_vel_init
SUBROUTINE i_simple_vel_body(iks)
  USE kinds, ONLY: DP
  USE uspp, ONLY: okvan
  USE i_ppsi, ONLY: lMomentum, lNonlocal, i_compute_pmat
  USE e_Ef, ONLY: e_get_wg
  USE e_wvfct, ONLY: npwx, npol, nbnd, evc
  USE i_simple_vars, ONLY: var_nk, var_pol, &
                           lMix, lwrite_hermite
  IMPLICIT NONE
  LOGICAL::okvan_tmp
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd, apol
  COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
  COMPLEX(DP)::p_mat(nbnd, nbnd, 3)
  CALL i_compute_pmat(evc, p_psi, p_mat, iks)
  DO apol = 1, 3
    CALL i_write_Hermite(nbnd, p_mat(:, :, apol), iks)
  END DO
END SUBROUTINE i_simple_vel_body
SUBROUTINE i_simple_vel_fin()
  IMPLICIT NONE
  ! nothing
END SUBROUTINE i_simple_vel_fin
