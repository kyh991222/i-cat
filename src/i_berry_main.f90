PROGRAM i_berry
  USE c_version, ONLY: VERSION
  USE kinds, ONLY: DP
  USE constants, ONLY: RYTOEV
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE io_global, ONLY: stdout
  USE wavefunctions, ONLY: evc
  USE e_wvfct, ONLY: nbnd, nks, npwx, npol, iks, i_print_iks
  USE i_const, ONLY: m_inv, hbar
  USE i_ppsi, ONLY: i_compute_ppsi, i_compute_pmat
  USE i_angular, ONLY: i_Spin, i_L_mod, i_SLI
  USE i_berry_vars, ONLY: i_berry_init, i_berry_setup, &
                          i_berry_fin, i_berry_end_clock, &
                          apol, current_berry, &
                          lberry, berry_kc, AHC_cE, &
                          lspin, SBC_kc, SHC_cE, &
                          lorb, LBC_kc, LHC_cE, &
                          lSLI, RBC_kc, RHC_cE
  USE lsda_mod, ONLY: lsda
  IMPLICIT NONE
  CHARACTER(LEN=*), PARAMETER::m_ver = "v1.1.2.4"
  INTEGER:: bpol
  COMPLEX(DP), ALLOCATABLE::v_psi(:, :, :) !< (G,n,a) v_a|c_nk(G)>
  COMPLEX(DP), ALLOCATABLE::v_mat(:, :, :) !< (n,m,a) <nk|v_a|mk>
  COMPLEX(DP), ALLOCATABLE::A_psi(:, :) !< (G,n) A_a|c_nk(G)> (A=S,L,Lambda)
  COMPLEX(DP), ALLOCATABLE::BC_psi(:, :, :) !< (G,n,b) BC|c_nk(G)> (BC=Ap_b or p_bA)
  COMPLEX(DP), ALLOCATABLE::Anti_mat(:, :, :) !< (n,m,b) <nk|{A,p_b}|mk> (Anti-Commutator)
  COMPLEX(DP), ALLOCATABLE::L_mat(:, :, :) !< (n,m,a) <nk|L_a|mk>
  COMPLEX(DP), ALLOCATABLE::SLI_mat(:, :, :) !< (n,m,a) <nk|Lambda_a|mk>
  !
  !> init
  CALL e_env("i_berry", m_ver, VERSION)
  CALL i_berry_init()
  CALL e_init("ICAT berry curvature")
  CALL i_berry_setup()
  FLUSH (stdout)

  !> calc
  ALLOCATE (v_psi(npwx*npol, nbnd, 3))
  ALLOCATE (v_mat(nbnd, nbnd, 3))
  IF (lspin) THEN
    ALLOCATE (A_psi(npwx*npol, nbnd))
    ALLOCATE (BC_psi(npwx*npol, nbnd, 3))
    ALLOCATE (Anti_mat(nbnd, nbnd, 3))
  END IF
  IF (lorb) THEN
    ALLOCATE (L_mat(nbnd, nbnd, 3))
    IF (.NOT. ALLOCATED(Anti_mat)) &
      ALLOCATE (Anti_mat(nbnd, nbnd, 3))
  END IF
  IF (lSLI) THEN
    ALLOCATE (SLI_mat(nbnd, nbnd, 3))
    IF (.NOT. ALLOCATED(Anti_mat)) &
      ALLOCATE (Anti_mat(nbnd, nbnd, 3))
  END IF

  DO iks = 1, nks
    CALL c_iks_start('i_berry')
    CALL i_compute_pmat(evc, v_psi, v_mat)
    IF (lSLI) THEN
      SLI_mat = (0.0_DP, 0.0_DP)
      CALL i_SLI(v_mat, SLI_mat)
    END IF
    v_psi = v_psi*m_inv !< v=p/m
    v_mat = v_mat*m_inv !< v=p/m

    !... Ordinary
    IF (lberry) THEN
      current_berry = 1
      CALL i_berry_calc(v_mat, berry_kc(:, iks), AHC_cE)
    END IF

    !... Spin
    IF (lspin) THEN
      current_berry = 2
      DO apol = 1, 3
        IF (lsda .AND. apol /= 3) CYCLE
        Anti_mat = (0.0_DP, 0.0_DP)
        ! <u_nk| pS |u_mk>
        CALL i_Spin(evc, A_psi, apol)
        DO bpol = 1, 3
          CALL i_compute_ppsi(A_psi, BC_psi(:, :, bpol), bpol)
        END DO
        BC_psi = BC_psi*m_inv !< v=p/m
        CALL i_observ_G_pol(BC_psi, Anti_mat)

        ! <u_nk| Sp |u_mk>
        CALL i_Spin(v_psi(:, :, 1), BC_psi(:, :, 1), apol)
        CALL i_Spin(v_psi(:, :, 2), BC_psi(:, :, 2), apol)
        CALL i_Spin(v_psi(:, :, 3), BC_psi(:, :, 3), apol)
        CALL i_observ_G_pol(BC_psi, Anti_mat)
        Anti_mat = Anti_mat/2 !< 1/2{S,v}
        CALL mp_sum(Anti_mat, intra_bgrp_comm)

        CALL i_berry_calc(Anti_mat, SBC_kc(apol, :, iks), SHC_cE(apol, :, :))
      END DO
    END IF

    !... Orbital
    IF (lorb) THEN
      current_berry = 3
      CALL i_L_mod(v_mat, v_mat, L_mat)
      DO apol = 1, 3
        Anti_mat = (0.0_DP, 0.0_DP)
        DO bpol = 1, 3
          CALL i_observ_n(v_mat(:, :, bpol), L_mat(:, :, apol), Anti_mat(:, :, bpol))
          CALL i_observ_n(L_mat(:, :, apol), v_mat(:, :, bpol), Anti_mat(:, :, bpol))
        END DO
        Anti_mat = Anti_mat/2 !< 1/2{L,v}
        CALL i_berry_calc(Anti_mat, LBC_kc(apol, :, iks), LHC_cE(apol, :, :))
      END DO
    END IF

    !... Relativistic SLI
    IF (lSLI) THEN
      current_berry = 4
      DO apol = 1, 3
        Anti_mat = (0.0_DP, 0.0_DP)
        DO bpol = 1, 3
          CALL i_observ_n(v_mat(:, :, bpol), SLI_mat(:, :, apol), Anti_mat(:, :, bpol))
          CALL i_observ_n(SLI_mat(:, :, apol), v_mat(:, :, bpol), Anti_mat(:, :, bpol))
        END DO
        Anti_mat = Anti_mat/2 !< 1/2{Lambda,v}
        CALL i_berry_calc(Anti_mat, RBC_kc(apol, :, iks), RHC_cE(apol, :, :))
      END DO
    END IF
  END DO

  CALL i_print_iks(nks, 'i_berry')

  DEALLOCATE (evc, v_psi, v_mat)
  IF (lspin) THEN
    DEALLOCATE (A_psi, BC_psi, Anti_mat)
  END IF
  IF (lorb) THEN
    DEALLOCATE (L_mat)
    IF (ALLOCATED(Anti_mat)) &
      DEALLOCATE (Anti_mat)
  END IF
  IF (lSLI) THEN
    DEALLOCATE (SLI_mat)
    IF (ALLOCATED(Anti_mat)) &
      DEALLOCATE (Anti_mat)
  END IF

  !> end
  CALL i_berry_fin()
  CALL e_fin()
  CALL i_berry_end_clock()
  CALL e_stop("i_berry", __DATE__, __TIME__)
  STOP
9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
CONTAINS
  !
  SUBROUTINE i_berry_calc(j_nma, OBC_kc, OHC_cE)
    USE i_const, ONLY: zi
    USE e_Ef, ONLY: E_cnt, e_get_wg, e_get_fnk
    USE i_var, ONLY: eps_et
    USE i_berry_vars, ONLY: spol, i_bcnk_write, lAC
    USE wvfct, ONLY: et
    ! "O": Operator
    COMPLEX(DP), INTENT(IN)::j_nma(nbnd, nbnd, 3) !< current for operator O
    REAL(DP), INTENT(OUT) :: OBC_kc(3) !< Omega^O_c(k) for operator O
    REAL(DP), INTENT(INOUT) :: OHC_cE(3, E_cnt) !< sigma^O_c(E) for operator O
    INTEGER::ibnd, jbnd, ipol, jpol, kpol, ie
    REAL(DP)::et_i, dE, wg_i, wg_j
    COMPLEX(DP)::M_val !< tmp value
    COMPLEX(DP)::QG_val !< Quantum Geometric
    REAL(DP)::OBC_nkc(3) !< Omega_nc (k)
    ! COMPLEX(DP)::QM_nkc(3) !< d_nc(k)
    !
    CALL start_clock('i_berry_calc')
    DO ibnd = 1, nbnd
      !> calculate Omega_nm(k) using kubo formula
      et_i = et(ibnd, iks)
      OBC_nkc = 0.0_DP
      ! QM_nkc = 0.0_DP
      DO jbnd = 1, nbnd
        dE = et_i - et(jbnd, iks)
        IF (ABS(dE) < eps_et) CYCLE
        !> hbar^2/(E_m - E_n)^2
        M_val = (hbar**2)/(dE**2)
        DO kpol = 1, 3
          ! fortran array index start from 1 (not 0)
          ipol = MOD(kpol, 3) + 1
          jpol = MOD(kpol + 1, 3) + 1

          !> OBC_nkc(c) = 2 hbar^2 Im sum_{m!=n} <nk|j^O_a|mk> <mk|v_b|nk> / (E_m - E_n)^2
          QG_val = j_nma(ibnd, jbnd, ipol)*v_mat(jbnd, ibnd, jpol)*M_val
          OBC_nkc(kpol) = OBC_nkc(kpol) + 2*AIMAG(QG_val)
          ! QM_nkc(kpol) = QM_nkc(kpol) + REAL(QG_val)*M_val

          !> calculate AHC
          !> test formula that using (f_i - f_j) instead of f_i
          IF (lAC) THEN
            IF (kpol >= spol) THEN
              DO ie = 1, E_cnt
                wg_i = e_get_fnk(ie, ibnd, iks)
                wg_j = e_get_fnk(ie, jbnd, iks)
                OHC_cE(kpol, ie) = OHC_cE(kpol, ie) + AIMAG(QG_val)*(wg_i - wg_j)
              END DO
            END IF
          END IF
        END DO
      END DO
      CALL i_bcnk_write(OBC_nkc, iks, ibnd)
      !> calculate Omega_n(k) using kubo formula
      wg_i = e_get_fnk(ibnd, iks)
      OBC_kc(:) = OBC_kc(:) + wg_i*OBC_nkc(:)
      !> formula that using f_i
      IF (.NOT. lAC) THEN
        DO ie = 1, E_cnt
          wg_i = e_get_fnk(ie, ibnd, iks)
          OHC_cE(spol:3, ie) = OHC_cE(spol:3, ie) + wg_i*OBC_nkc(spol:3)
        END DO
      END IF
    END DO
    CALL stop_clock('i_berry_calc')
  END SUBROUTINE i_berry_calc
END PROGRAM i_berry
