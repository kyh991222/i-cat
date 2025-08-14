PROGRAM i_berry
  USE kinds, ONLY: DP
  USE io_global, ONLY: stdout
  USE e_wvfct, ONLY: init_evc, get_evc, &
                     nbnd, nks, npwx, npol, noncolin, &
                     npw, ngk, psi_ => evc
  USE i_berry_vars, ONLY: i_berry_init, i_berry_fin, berry_kc
  USE constants, ONLY: RYTOEV
  USE ener, ONLY: ef
  IMPLICIT NONE
  INTEGER::iks, apol
  COMPLEX(DP), ALLOCATABLE::p_psi(:, :, :) !< (G,n,a) p_a|c_nk(G)>
  COMPLEX(DP), ALLOCATABLE::p_mat(:, :, :) !< (n,m,a) <nk|p_a|mk>
  COMPLEX(DP), ALLOCATABLE::A_psi(:, :) !< (G,n) A_a|c_nk(G)> (A=S,L,Lambda)
  COMPLEX(DP), ALLOCATABLE::BC_psi(:, :, :) !< (G,n,b) BC|c_nk(G)> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::BC_mat(:, :, :) !< (n,m,b) <nk|BC|mk> (BC=Ap_b or p_bA)
  !
  !> init
  CALL e_env("i_berry")
  CALL i_berry_init()
  CALL e_init()

  ALLOCATE (p_psi(npwx*npol, nbnd, 3))
  ALLOCATE (p_mat(nbnd, nbnd, 3))
  ALLOCATE (A_psi(npwx*npol, nbnd))
  ALLOCATE (BC_psi(nbnd, nbnd, 3))

  !> calc
  CALL init_evc()
  DO iks = 1, nks
    npw = ngk(iks)
    CALL get_evc(iks)

    !... charge current
    CALL i_ppsi(psi_, p_psi, iks)
    CALL i_observ_pol(p_psi, p_mat)
    CALL i_berry_calc(p_mat, berry_kc)

    !... spin current
    ! TODO
    ! DO apol = 1, 3
    !   ! <u_nk| pS |u_mk>
    !   CALL i_spsi(psi_, A_psi, apol)
    !   CALL i_ppsi(A_psi, BC_psi, iks)
    !   CALL i_observ_pol(BC_psi, BC_mat)

    !   ! <u_nk| Sp |u_mk>
    !   CALL i_spsi(p_psi, BC_psi, apol)
    !   CALL i_observ_pol(BC_psi, BC_mat)
    ! END DO
  END DO

  DEALLOCATE (p_psi, p_mat)

  !> end
  CALL i_berry_fin()
  CALL e_fin("i_berry")
  STOP
CONTAINS
  !> O_mat = < psi_ | bpsi >
  !> wrapper for each pol
  SUBROUTINE i_observ_pol(bpsi, O_mat)
    COMPLEX(DP), INTENT(in) :: bpsi(:, :, :)
    COMPLEX(DP), INTENT(out) :: O_mat(:, :, :)
    INTEGER::ipol
    DO ipol = 1, 3
      CALL i_observ(psi_, bpsi(:, :, ipol), O_mat(:, :, ipol))
    END DO
  END SUBROUTINE i_observ_pol
  !
  !> berry curvature for operator O
  SUBROUTINE i_berry_calc(j_nma, berryO_kc)
    USE i_const, ONLY: zi
    USE i_berry_vars, ONLY: eps, eta, E_fermi
    USE wvfct, ONLY: et
    USE e_wvfct, ONLY: nks
    COMPLEX(DP), INTENT(in) :: j_nma(:, :, :) !< current for operator O
    REAL(DP), INTENT(out) :: berryO_kc(nks, 3) !< Omega^O_c(k)
    INTEGER::ibnd, jbnd, ipol, jpol, kpol
    REAL(DP)::et_i, et_j
    REAL(DP)::M_val !< tmp value
    COMPLEX(DP)::QG_val !< Quantum Geometric * M_val
    COMPLEX(DP)::berryO_nkc(3) !< Omega_nc (k)
    COMPLEX(DP)::QM_nkc(3) !< d_nc(k)
    !
    DO ibnd = 1, nbnd
      !> calculate Omega_nm(k) using kubo formula
      et_i = et(ibnd, iks)
      berryO_nkc = 0.0_DP
      ! QM_nkc = 0.0_DP
      DO jbnd = 1, nbnd
        et_j = et(jbnd, iks)
        IF (ABS(et(ibnd, iks) - et(jbnd, iks)) > eps) THEN
          M_val = 2/(et_i - et_j + zi*eta)**2
          DO kpol = 1, 3
            ! fortran array index start from 1 (not 0)
            ipol = MOD(kpol, 3) + 1
            jpol = MOD(kpol + 1, 3) + 1

            QG_val = j_nma(ibnd, jbnd, ipol)*p_mat(jbnd, ibnd, jpol)
            berryO_nkc(kpol) = berryO_nkc(kpol) - AIMAG(QG_val)*M_val
            ! QM_nkc(kpol) = QM_nkc(kpol) + REAL(QG_val)*M_val
          END DO
        END IF
      END DO
      !> calculate Omega_n(k) using kubo formula
      IF (et(ibnd, iks) < E_fermi) THEN
        DO kpol = 1, 3
          berryO_kc(iks, kpol) = berryO_kc(iks, kpol) + DBLE(berryO_nkc(kpol))
        END DO
      END IF
    END DO
  END SUBROUTINE i_berry_calc
END PROGRAM i_berry
