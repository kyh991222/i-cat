PROGRAM i_berry
  USE kinds, ONLY: DP
  USE io_global, ONLY: ionode, stdout
  USE e_wvfct, ONLY: init_evc, get_evc, &
                     nbnd, nks, npwx, npol, noncolin, &
                     npw, ngk, psi_
  USE i_berry_vars, ONLY: i_berry_init, i_berry_fin, berry_kc, &
                          E_cnt, AHC
  USE constants, ONLY: RYTOEV
  USE ener, ONLY: ef
  USE buffers, ONLY: close_buffer
  USE i_omp, ONLY: i_read_mem_kb
  IMPLICIT NONE
  !$OMP THREADPRIVATE(npw)
  INTEGER::iks, apol
  COMPLEX(DP), ALLOCATABLE::p_psi(:, :, :) !< (G,n,a) p_a|c_nk(G)>
  COMPLEX(DP), ALLOCATABLE::p_mat(:, :, :) !< (n,m,a) <nk|p_a|mk>
  COMPLEX(DP), ALLOCATABLE::A_psi(:, :) !< (G,n) A_a|c_nk(G)> (A=S,L,Lambda)
  COMPLEX(DP), ALLOCATABLE::BC_psi(:, :, :) !< (G,n,b) BC|c_nk(G)> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::BC_mat(:, :, :) !< (n,m,b) <nk|BC|mk> (BC=Ap_b or p_bA)
#ifdef __OPENMP
  INTEGER, EXTERNAL::omp_get_num_threads
#endif
  !
  !> init
  CALL e_env("i_berry")
  CALL i_berry_init()
  CALL e_init()

  !> calc
  !$OMP PARALLEL PRIVATE(iks, p_psi, p_mat)
  ALLOCATE (psi_(npwx*npol, nbnd))
  ALLOCATE (p_psi(npwx*npol, nbnd, 3))
  ALLOCATE (p_mat(nbnd, nbnd, 3))
  ! ALLOCATE (A_psi(npwx*npol, nbnd))
  ! ALLOCATE (BC_psi(npwx*npol, nbnd, 3))
  ! ALLOCATE (BC_mat(nbnd, nbnd, 3))
#ifdef __OPENMP
  !$OMP MASTER
  IF (ionode) THEN
    WRITE (stdout, *)
    WRITE (stdout, '(5X, "i_berry with omp ", I4, " threads")') omp_get_num_threads()
  END IF
  !$OMP END MASTER
#else
  CALL init_evc()
#endif
  !$OMP DO REDUCTION(+:AHC,berry_kc), SCHEDULE(dynamic)
  DO iks = 1, nks
    npw = ngk(iks)
    !$OMP CRITICAL
    CALL get_evc(iks)
    !$OMP END CRITICAL

    !... charge current
    CALL i_ppsi(psi_, p_psi, iks)
    CALL i_observ_pol(psi_, p_psi, p_mat)
    CALL i_berry_calc(p_mat, p_mat, berry_kc, AHC, iks)
    !... spin current
    ! IF (lspin) THEN
    ! DO apol = 1, 3
    !   ! <u_nk| pS |u_mk>
    !   CALL i_spsi(psi_, A_psi, apol)
    !   CALL i_ppsi(A_psi, BC_psi, iks)
    !   CALL i_observ_pol(BC_psi, BC_mat)

    !   ! <u_nk| Sp |u_mk>
    !   CALL i_spsi(p_psi, BC_psi, apol)
    !   CALL i_observ_pol(BC_psi, BC_mat)
    ! END DO
    ! END IF
  END DO
  !$OMP END DO
  DEALLOCATE (psi_, p_psi, p_mat)
  !$OMP END PARALLEL

  !> end
  CALL i_read_mem_kb()
  CALL i_berry_fin()
  CALL e_fin("i_berry")
  STOP
CONTAINS
  !> O_mat = < psi_ | bpsi >
  !> wrapper for each pol
  SUBROUTINE i_observ_pol(psi_in, bpsi, O_mat)
    COMPLEX(DP), INTENT(IN)::psi_in(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(IN) :: bpsi(:, :, :)
    COMPLEX(DP), INTENT(OUT) :: O_mat(:, :, :)
    INTEGER::ipol
    O_mat = 0.0_DP
    DO ipol = 1, 3
      CALL i_observ(psi_in, bpsi(:, :, ipol), O_mat(:, :, ipol))
    END DO
  END SUBROUTINE i_observ_pol
  !
  !> berry curvature for operator O
  SUBROUTINE i_berry_calc(j_nma, p_mat_in, berryO_kc, AOHC, iks)
    USE i_const, ONLY: zi
    USE i_berry_vars, ONLY: eps, eta, E_fermi, &
                            Emin_Ry, Emax_Ry
    USE wvfct, ONLY: et
    USE klist, ONLY: nkstot
    COMPLEX(DP), INTENT(IN)::j_nma(nbnd, nbnd, 3) !< current for operator O
    COMPLEX(DP), INTENT(IN)::p_mat_in(nbnd, nbnd, 3)
    REAL(DP), INTENT(OUT) :: berryO_kc(nkstot, 3) !< Omega^O_c(k)
    REAL(DP), INTENT(OUT) :: AOHC(E_cnt, 3)
    INTEGER, INTENT(IN)::iks
    INTEGER::ibnd, jbnd, ipol, jpol, kpol, ie
    REAL(DP)::et_i, dE
    COMPLEX(DP)::M_val !< tmp value
    COMPLEX(DP)::QG_val !< Quantum Geometric
    REAL(DP)::berryO_nkc(3) !< Omega_nc (k)
    ! COMPLEX(DP)::QM_nkc(3) !< d_nc(k)
    !
    DO ibnd = 1, nbnd
      !> calculate Omega_nm(k) using kubo formula
      et_i = et(ibnd, iks)
      berryO_nkc = 0.0_DP
      ! QM_nkc = 0.0_DP
      DO jbnd = 1, nbnd
        dE = et_i - et(jbnd, iks)
        IF (ABS(dE) > eps) THEN
          M_val = 2/(dE + zi*eta)**2
          DO kpol = 1, 3
            ! fortran array index start from 1 (not 0)
            ipol = MOD(kpol, 3) + 1
            jpol = MOD(kpol + 1, 3) + 1

            QG_val = j_nma(ibnd, jbnd, ipol)*p_mat_in(jbnd, ibnd, jpol)*M_val
            berryO_nkc(kpol) = berryO_nkc(kpol) - AIMAG(QG_val)
            ! QM_nkc(kpol) = QM_nkc(kpol) + REAL(QG_val)*M_val
          END DO
        END IF
      END DO
      !> calculate Omega_n(k) using kubo formula
      IF (et_i < E_fermi) THEN
        DO kpol = 1, 3
          berryO_kc(iks, kpol) = berryO_kc(iks, kpol) + DBLE(berryO_nkc(kpol))
        END DO
      END IF
      !> calculate AHC
      IF (E_cnt /= 0) THEN
        ie = E2ie(et_i)
        IF (ie <= E_cnt) AOHC(ie, :) = AOHC(ie, :) + berryO_nkc
      END IF
    END DO
  END SUBROUTINE i_berry_calc
  FUNCTION E2ie(energy) RESULT(ie)
    USE i_berry_vars, ONLY: Emin_Ry, Emax_Ry
    REAL(DP), INTENT(IN) :: energy
    INTEGER :: ie
    IF (E_cnt == 1) THEN
      ie = 1
      RETURN
    END IF
    ie = CEILING((energy - Emin_Ry)*(E_cnt - 1)/(Emax_Ry - Emin_Ry)) + 1
    IF (ie < 1) ie = 1
    RETURN
  END FUNCTION E2ie
END PROGRAM i_berry
