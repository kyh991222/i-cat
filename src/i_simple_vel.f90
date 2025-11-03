SUBROUTINE i_simple_vel_init()
  USE i_simple_vars, ONLY: var_pol
  IMPLICIT NONE
  var_pol = 0.0D0
END SUBROUTINE i_simple_vel_init
SUBROUTINE i_simple_vel_body(iks)
  USE kinds, ONLY: DP
  USE wavefunctions, ONLY: evc
  USE uspp, ONLY: okvan
  USE i_ppsi, ONLY: lMomentum, lNonlocal, i_compute_pmat
  USE e_Ef, ONLY: e_get_wg
  USE e_wvfct, ONLY: npwx, npol, nbnd
  USE i_simple_vars, ONLY: var_nk, var_pol, &
                           lMix, lwrite_hermite
  IMPLICIT NONE
  LOGICAL::okvan_tmp
  INTEGER, INTENT(IN)::iks
  INTEGER::ibnd, apol
  COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
  COMPLEX(DP)::p_mat(nbnd, nbnd, 3)
  CALL i_compute_pmat(evc, p_psi, p_mat, iks)
  DO ibnd = 1, nbnd
    DO apol = 1, 3
      var_pol(apol) = var_pol(apol) + &
                      REAL(p_mat(ibnd, ibnd, apol), DP)*e_get_wg(ibnd, iks)
    END DO
  END DO
  IF (lwrite_hermite) THEN
    DO apol = 1, 3
      CALL i_write_Hermite(nbnd, p_mat(:, :, apol), iks)
    END DO
  END IF
END SUBROUTINE i_simple_vel_body
SUBROUTINE i_simple_vel_fin()
  USE mp, ONLY: mp_sum
  USE mp_pools, ONLY: inter_pool_comm
  USE io_files, ONLY: stdout
  USE i_simple_vars, ONLY: var_pol
  IMPLICIT NONE
  CALL mp_sum(var_pol, inter_pool_comm)
  WRITE (stdout, *) '  Simple Velocity Expectation Values (a.u.):'
  WRITE (stdout, '(A,3F15.8)') '    <P_x>       <P_y>       <P_z> : ', &
    var_pol(1), var_pol(2), var_pol(3)
END SUBROUTINE i_simple_vel_fin
