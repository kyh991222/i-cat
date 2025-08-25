PROGRAM i_berry
  USE kinds, ONLY: DP
  USE io_global, ONLY: ionode, stdout
  USE klist, ONLY: nkstot
  USE e_wvfct, ONLY: init_evc, get_evc, &
                     nbnd, nks, npwx, npol, noncolin, &
                     npw, ngk, evc
  USE i_berry_vars, ONLY: i_berry_init, i_berry_fin, E_cnt, &
                          lberry, berry_kc, AHC, &
                          lspin, berryS_kc, SHC, &
                          lorb, berryL_kc, LHC, &
                          lSLI, berryR_kc, RHC
  USE constants, ONLY: RYTOEV
  USE ener, ONLY: ef
  USE buffers, ONLY: close_buffer
  USE i_omp, ONLY: i_read_mem_kb
  IMPLICIT NONE
  INTEGER::cnt = 0, iks, apol
  COMPLEX(DP), ALLOCATABLE::p_psi(:, :, :) !< (G,n,a) p_a|c_nk(G)>
  COMPLEX(DP), ALLOCATABLE::p_mat(:, :, :) !< (n,m,a) <nk|p_a|mk>
  COMPLEX(DP), ALLOCATABLE::A_psi(:, :) !< (G,n) A_a|c_nk(G)> (A=S,L,Lambda)
  COMPLEX(DP), ALLOCATABLE::BC_psi(:, :, :) !< (G,n,b) BC|c_nk(G)> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::BC_mat(:, :, :) !< (n,m,b) <nk|BC|mk> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::Anti_mat(:, :, :) !< (n,m,b) <nk|{A,p_b}|mk> (Anti-Commutator)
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
  ALLOCATE (evc(npwx*npol, nbnd))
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
  !$OMP DO REDUCTION(+:AHC, SHC, LHC, RHC), SCHEDULE(static)
  DO iks = 1, nks
    npw = ngk(iks)
    !$OMP CRITICAL
    cnt = cnt + 1
    IF (MOD(cnt, 1000) == 0 .AND. ionode) &
      WRITE (stdout, '(5X, "k-points: ", I7, " / ", I7)') cnt, nkstot
    CALL get_evc(iks)
    !$OMP END CRITICAL

    !... Ordinary
    CALL i_ppsi(evc, p_psi, iks)
    IF (lberry) THEN
      CALL i_observ_pol(p_psi, p_mat)
      CALL i_berry_calc(p_mat, p_mat, berry_kc(:, iks), AHC, iks)
    END IF
    !... Spin
    IF (lspin) THEN
      DO apol = 1, 3
        ! <u_nk| pS |u_mk>
        CALL i_spsi(evc, A_psi, apol, iks)
        CALL i_ppsi(A_psi, BC_psi, iks)
        CALL i_observ_pol(BC_psi, BC_mat)
        Anti_mat = BC_mat

        ! <u_nk| Sp |u_mk>
        CALL i_spsi(p_psi(:, :, 1), BC_psi(:, :, 1), apol, iks)
        CALL i_spsi(p_psi(:, :, 2), BC_psi(:, :, 2), apol, iks)
        CALL i_spsi(p_psi(:, :, 3), BC_psi(:, :, 3), apol, iks)
        CALL i_observ_pol(BC_psi, BC_mat)
        Anti_mat = Anti_mat + BC_mat

        CALL i_berry_calc(Anti_mat, p_mat, berryS_kc(apol, :, iks), SHC(apol, :, :), iks)
      END DO
    END IF
  END DO
  !... Orbital
  ! TODO
  !... Relativistic SLI
  ! TODO
  !$OMP END DO
  DEALLOCATE (evc, p_psi, p_mat)
  !$OMP END PARALLEL

  !> end
  ! CALL i_read_mem_kb()
  CALL i_berry_fin()
  CALL e_fin("i_berry")
  STOP
CONTAINS
  !> O_mat = < psi_ | bpsi >
  !> wrapper for each pol
  SUBROUTINE i_observ_pol(bpsi, O_mat)
    COMPLEX(DP), INTENT(IN) :: bpsi(:, :, :)
    COMPLEX(DP), INTENT(OUT) :: O_mat(:, :, :)
    INTEGER::ipol
    O_mat = 0.0_DP
    DO ipol = 1, 3
      CALL i_observ(evc, bpsi(:, :, ipol), O_mat(:, :, ipol))
    END DO
  END SUBROUTINE i_observ_pol
  !
  !> berry curvature for operator O
  SUBROUTINE i_berry_calc(j_nma, p_mat_in, berryO_kc, AOHC, iks)
    USE i_const, ONLY: zi
    USE i_berry_vars, ONLY: eps, eta, E_fermi, &
                            degauss, Emin_Ry, Emax_Ry
    USE wvfct, ONLY: et
    USE klist, ONLY: nkstot
    COMPLEX(DP), INTENT(IN)::j_nma(nbnd, nbnd, 3) !< current for operator O
    COMPLEX(DP), INTENT(IN)::p_mat_in(nbnd, nbnd, 3)
    REAL(DP), INTENT(OUT) :: berryO_kc(3) !< Omega^O_c(k)
    REAL(DP), INTENT(INOUT) :: AOHC(3, E_cnt)
    INTEGER, INTENT(IN)::iks
    REAL(DP), EXTERNAL::wgauss
    INTEGER::ibnd, jbnd, ipol, jpol, kpol, ie
    REAL(DP)::et_i, dE, wg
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
        berryO_kc(:) = berryO_kc(:) + berryO_nkc(:)
      END IF
      !> calculate AHC
      ! method 1
      DO ie = 1, E_cnt
        dE = Emin_Ry + (Emax_Ry - Emin_Ry)*(ie - 1)/(E_cnt - 1) - et_i
        wg = wgauss(dE*degauss, -99)
        AOHC(:, ie) = AOHC(:, ie) + berryO_nkc*wg
      END DO
      ! ! method 2
      ! IF (E_cnt /= 0) THEN
      !   ie = E2ie(et_i)
      !   IF (ie <= E_cnt) AOHC(:, ie) = AOHC(:, ie) + berryO_nkc
      ! END IF
      ! ! method 3
      ! IF (E_cnt /= 0) THEN
      !   IF (et_i <= Emax_Ry) THEN
      !     ie = E2ie(et_i)
      !     WRITE (*, *) et_i, ie, Emin_Ry + (Emax_Ry - Emin_Ry)*(ie - 1)/(E_cnt - 1)
      !   END IF
      !   DO ie = 1, E_cnt
      !     IF (et_i <= Emin_Ry + (Emax_Ry - Emin_Ry)*(ie - 1)/(E_cnt - 1)) THEN
      !       AOHC(:, ie) = AOHC(:, ie) + berryO_nkc
      !     END IF
      !   END DO
      ! END IF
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
