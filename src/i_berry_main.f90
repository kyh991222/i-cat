PROGRAM i_berry
  USE kinds, ONLY: DP
  USE constants, ONLY: RYTOEV
  USE i_omp, ONLY: i_read_mem_kb
  USE io_global, ONLY: ionode, stdout
  USE klist, ONLY: nkstot
  USE e_wvfct, ONLY: get_evc, &
                     nbnd, nks, npwx, npol, noncolin, &
                     npw, ngk, evc
  USE i_berry_vars, ONLY: i_berry_init, i_berry_setup, &
                          i_berry_fin, E_cnt, &
                          lberry, berry_kc, AHC, &
                          lspin, berryS_kc, SHC, &
                          lorb, berryL_kc, LHC, &
                          lSLI, berryR_kc, RHC
  USE lsda_mod, ONLY: lsda
  IMPLICIT NONE
  INTEGER::cnt = 0, iks, apol
  COMPLEX(DP), ALLOCATABLE::p_psi(:, :, :) !< (G,n,a) p_a|c_nk(G)>
  COMPLEX(DP), ALLOCATABLE::p_mat(:, :, :) !< (n,m,a) <nk|p_a|mk>
  COMPLEX(DP), ALLOCATABLE::A_psi(:, :) !< (G,n) A_a|c_nk(G)> (A=S,L,Lambda)
  COMPLEX(DP), ALLOCATABLE::BC_psi(:, :, :) !< (G,n,b) BC|c_nk(G)> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::BC_mat(:, :, :) !< (n,m,b) <nk|BC|mk> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::Anti_mat(:, :, :) !< (n,m,b) <nk|{A,p_b}|mk> (Anti-Commutator)
  REAL(DP), EXTERNAL::get_clock
#ifdef __OPENMP
  INTEGER, EXTERNAL::omp_get_num_threads
#endif
  !
  !> init
  CALL e_env("i_berry")
  CALL i_berry_init()
  CALL e_init()
  CALL i_berry_setup()
  FLUSH (stdout)

  !> calc
  !$OMP PARALLEL PRIVATE(iks, p_psi, p_mat, A_psi, BC_psi, BC_mat, Anti_mat)
  ALLOCATE (evc(npwx*npol, nbnd))
  ALLOCATE (p_psi(npwx*npol, nbnd, 3))
  ALLOCATE (p_mat(nbnd, nbnd, 3))
  IF (lspin .OR. lorb .OR. lSLI) THEN
    ALLOCATE (A_psi(npwx*npol, nbnd))
    ALLOCATE (BC_psi(npwx*npol, nbnd, 3))
    ALLOCATE (BC_mat(nbnd, nbnd, 3))
    ALLOCATE (Anti_mat(nbnd, nbnd, 3))
  END IF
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
9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed Time: ", F10.1, " secs)")
  !$OMP DO REDUCTION(+:AHC, SHC, LHC, RHC), SCHEDULE(static)
  DO iks = 1, nks
    npw = ngk(iks)
    !$OMP CRITICAL
    IF (MOD(cnt, 1000) == 0 .AND. ionode) &
      WRITE (stdout, 9999) cnt, nkstot, get_clock('i_berry')
    cnt = cnt + 1
    CALL get_evc(iks)
    ! p_psi = (0.0_DP, 0.0_DP)
    CALL e_ppsi(evc, p_psi, iks)
    ! CALL e_pmat(p_mat, iks)
    !$OMP END CRITICAL

    !... Ordinary
    ! CALL i_ppsi(evc, p_psi, iks)
    CALL i_observ_pol(p_psi, p_mat)
    IF (lberry) THEN
      CALL i_berry_calc(p_mat, p_mat, berry_kc(:, iks), AHC, iks)
    END IF
    !... Spin
    IF (lspin) THEN
      DO apol = 1, 3
        IF (lsda .AND. apol /= 3) CYCLE
        ! <u_nk| pS |u_mk>
        CALL i_spsi(evc, A_psi, apol, iks)
        ! CALL i_ppsi(A_psi, BC_psi, iks)
        !$OMP CRITICAL
        CALL e_ppsi(A_psi, BC_psi, iks)
        !$OMP END CRITICAL
        CALL i_observ_pol(BC_psi, BC_mat)
        Anti_mat = BC_mat

        ! <u_nk| Sp |u_mk>
        CALL i_spsi(p_psi(:, :, 1), BC_psi(:, :, 1), apol, iks)
        CALL i_spsi(p_psi(:, :, 2), BC_psi(:, :, 2), apol, iks)
        CALL i_spsi(p_psi(:, :, 3), BC_psi(:, :, 3), apol, iks)
        CALL i_observ_pol(BC_psi, BC_mat)
        Anti_mat = (Anti_mat + BC_mat)/2

        CALL i_berry_calc(Anti_mat, p_mat, berryS_kc(apol, :, iks), SHC(apol, :, :), iks)
      END DO
    END IF
  END DO
  !... Orbital
  ! TODO
  !... Relativistic SLI
  ! TODO
  !$OMP END DO

  IF (ionode) &
    WRITE (stdout, 9999) cnt, nkstot, get_clock('i_berry')

  DEALLOCATE (evc, p_psi, p_mat)
  IF (lspin .OR. lorb .OR. lSLI) &
    DEALLOCATE (A_psi, BC_psi, BC_mat, Anti_mat)
  !$OMP END PARALLEL

  !> end
  CALL i_read_mem_kb()
  CALL i_berry_fin()
  CALL e_fin("i_berry", __DATE__, __TIME__)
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
  !> Omega^O_c(k) = -2 Im sum_{m!=n} <nk|J^O|mk> <mk|p|nk> / (E_mk - E_nk)^2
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
          !> 2/(E_mk - E_nk)^2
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
      DO ie = 1, E_cnt
        dE = Emin_Ry + (Emax_Ry - Emin_Ry)*(ie - 1)/(E_cnt - 1) - et_i
        wg = wgauss(dE*degauss, -99)
        AOHC(:, ie) = AOHC(:, ie) + berryO_nkc*wg
      END DO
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
