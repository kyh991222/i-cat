PROGRAM i_berry
  USE kinds, ONLY: DP
  USE constants, ONLY: RYTOEV
  USE mp, ONLY: mp_bcast, mp_sum, mp_barrier
  USE mp_global, ONLY: intra_image_comm
  USE io_global, ONLY: stdout
  USE e_wvfct, ONLY: nbnd, nks, npwx, npol, evc
  USE i_ppsi, ONLY: i_compute_ppsi, i_compute_pmat
  USE i_berry_vars, ONLY: i_berry_init, i_berry_setup, &
                          i_berry_fin, i_berry_end_clock, &
                          E_cnt, apol, current_berry, &
                          lberry, berry_kc, AHC, &
                          lspin, berryS_kc, SHC, &
                          lorb, berryL_kc, LHC, &
                          lSLI, berryR_kc, RHC
  USE lsda_mod, ONLY: lsda
  USE wvfct, ONLY: et
  IMPLICIT NONE
  INTEGER:: iks
  COMPLEX(DP), ALLOCATABLE::p_psi(:, :, :) !< (G,n,a) p_a|c_nk(G)>
  COMPLEX(DP), ALLOCATABLE::p_mat(:, :, :) !< (n,m,a) <nk|p_a|mk>
  COMPLEX(DP), ALLOCATABLE::A_psi(:, :) !< (G,n) A_a|c_nk(G)> (A=S,L,Lambda)
  COMPLEX(DP), ALLOCATABLE::A_mat(:, :, :) !< (n,m,a) <nk|A_a|mk> (A=L)
  COMPLEX(DP), ALLOCATABLE::BC_psi(:, :, :) !< (G,n,b) BC|c_nk(G)> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::BC_mat(:, :, :) !< (n,m,b) <nk|BC|mk> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::Anti_mat(:, :, :) !< (n,m,b) <nk|{A,p_b}|mk> (Anti-Commutator)
  REAL(DP), ALLOCATABLE::L_mat(:, :, :) !< (n,m,a) <nk|L_a|mk>
  !
  !> init
  CALL e_env("i_berry")
  CALL i_berry_init()
  CALL e_init()
  CALL i_berry_setup()
  FLUSH (stdout)

  !> calc
  ALLOCATE (p_psi(npwx*npol, nbnd, 3))
  ALLOCATE (p_mat(nbnd, nbnd, 3))
  IF (lspin) THEN
    ALLOCATE (A_psi(npwx*npol, nbnd))
    ALLOCATE (BC_psi(npwx*npol, nbnd, 3))
    ALLOCATE (BC_mat(nbnd, nbnd, 3))
    ALLOCATE (Anti_mat(nbnd, nbnd, 3))
  END IF
  IF (lorb) THEN
    ALLOCATE (A_mat(nbnd, nbnd, 3))
    ALLOCATE (L_mat(nbnd, nbnd, 3))
    IF (.NOT. ALLOCATED(BC_mat)) &
      ALLOCATE (BC_mat(nbnd, nbnd, 3))
    IF (.NOT. ALLOCATED(Anti_mat)) &
      ALLOCATE (Anti_mat(nbnd, nbnd, 3))
  END IF

  DO iks = 1, nks
    CALL iks_start(iks, 'i_berry')
    CALL i_compute_pmat(evc, p_psi, p_mat, iks)

    !... Ordinary
    IF (lberry) THEN
      current_berry = 1
      CALL i_berry_calc(p_mat, berry_kc(:, iks), AHC, iks)
    END IF

    !... Spin
    IF (lspin) THEN
      current_berry = 2
      DO apol = 1, 3
        IF (lsda .AND. apol /= 3) CYCLE
        ! <u_nk| pS |u_mk>
        CALL i_spsi(evc, A_psi, apol, iks)
        CALL i_compute_ppsi(A_psi, BC_psi, iks)
        CALL i_observ_G_pol(BC_psi, BC_mat)
        Anti_mat = BC_mat

        ! <u_nk| Sp |u_mk>
        CALL i_spsi(p_psi(:, :, 1), BC_psi(:, :, 1), apol, iks)
        CALL i_spsi(p_psi(:, :, 2), BC_psi(:, :, 2), apol, iks)
        CALL i_spsi(p_psi(:, :, 3), BC_psi(:, :, 3), apol, iks)
        CALL i_observ_G_pol(BC_psi, BC_mat)
        Anti_mat = (Anti_mat + BC_mat)/2

        CALL i_berry_calc(Anti_mat, berryS_kc(apol, :, iks), SHC(apol, :, :), iks)
      END DO
    END IF

    !... Orbital
    IF (lorb) THEN
      current_berry = 3
      DO apol = 1, 3
        CALL i_Lpsi(p_mat, L_mat, iks)
        A_mat = DCMPLX(L_mat, 0.0_DP)
        CALL i_observ_n_pol(A_mat, p_mat, BC_mat)
        CALL i_observ_n_pol(p_mat, A_mat, Anti_mat)
        Anti_mat = (BC_mat + Anti_mat)/2
        CALL i_berry_calc(Anti_mat, berryL_kc(apol, :, iks), LHC(apol, :, :), iks)
      END DO
    END IF

    !... Relativistic SLI
    IF (lSLI) THEN
      current_berry = 4
      ! TODO
    END IF
  END DO

  CALL print_iks(nks, 'i_berry')

  DEALLOCATE (evc, p_psi, p_mat)
  IF (lspin) THEN
    DEALLOCATE (A_psi, BC_psi, BC_mat, Anti_mat)
  END IF
  IF (lorb) THEN
    DEALLOCATE (A_mat, L_mat)
    IF (.NOT. ALLOCATED(BC_mat)) &
      DEALLOCATE (BC_mat)
    IF (.NOT. ALLOCATED(Anti_mat)) &
      DEALLOCATE (Anti_mat)
  END IF

  !> end
  CALL i_berry_fin()
  CALL i_fin()
  CALL i_berry_end_clock()
  CALL e_fin("i_berry", __DATE__, __TIME__)
  STOP
9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
CONTAINS
  !
  !> berry curvature for operator O
  !> Omega^O_c(k) = -2 Im sum_{m!=n} <nk|J^O|mk> <mk|p|nk> / (E_mk - E_nk)^2
  SUBROUTINE i_berry_calc(j_nma, berryO_kc, AOHC, iks)
    USE i_const, ONLY: zi
    USE i_var, ONLY: eps
    USE i_berry_vars, ONLY: eta, spol, E_fermi, &
                            degauss, Emin_Ry, Emax_Ry, &
                            i_bcnk_write
    USE wvfct, ONLY: et
    COMPLEX(DP), INTENT(IN)::j_nma(nbnd, nbnd, 3) !< current for operator O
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
    CALL start_clock('i_berry_calc')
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

            QG_val = j_nma(ibnd, jbnd, ipol)*p_mat(jbnd, ibnd, jpol)*M_val
            berryO_nkc(kpol) = berryO_nkc(kpol) - AIMAG(QG_val)
            ! QM_nkc(kpol) = QM_nkc(kpol) + REAL(QG_val)*M_val
          END DO
        END IF
      END DO
      !> calculate Omega_n(k) using kubo formula
      CALL i_bcnk_write(berryO_nkc, iks, ibnd)
      IF (et_i < E_fermi) THEN
        berryO_kc(:) = berryO_kc(:) + berryO_nkc(:)
      END IF
      !> calculate AHC
      DO ie = 1, E_cnt
        dE = Emin_Ry + (Emax_Ry - Emin_Ry)*(ie - 1)/(E_cnt - 1) - et_i
        wg = wgauss(dE*degauss, -99)
        AOHC(spol:3, ie) = AOHC(spol:3, ie) + berryO_nkc(spol:3)*wg
      END DO
    END DO
    CALL stop_clock('i_berry_calc')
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
