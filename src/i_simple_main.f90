PROGRAM i_simple
  USE c_version, ONLY: VERSION
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout
  USE e_wvfct, ONLY: nbnd, nks, npwx, npol, iks, i_print_iks
  USE i_simple_vars, ONLY: i_simple_init, i_simple_setup, &
                           i_simple_fin, i_simple_end_clock
  IMPLICIT NONE
  CHARACTER(LEN=*), PARAMETER::m_ver = "v1.1.2.4"
  COMPLEX(DP), ALLOCATABLE::O_psi(:, :) !< (G,n) O_a|c_nk(G)> (O: Operator)
  COMPLEX(DP), ALLOCATABLE::O_mat(:) !< (n,m) <nk|O_a|mk>

  !> init
  CALL e_env("i_simple", m_ver, VERSION)
  CALL i_simple_init()
  CALL e_init("ICAT simple")
  CALL i_simple_setup()
  FLUSH (stdout)

  !> calc
  CALL i_simple_calc_init()

  DO iks = 1, nks
    CALL c_iks_start('i_simple')
    CALL i_simple_calc_body()
  END DO

  CALL i_print_iks(nks, 'i_simple')
  CALL i_simple_calc_fin()

  !> end
  CALL i_simple_fin()
  CALL e_fin()
  CALL i_simple_end_clock()
  CALL e_stop("i_simple", __DATE__, __TIME__)
  STOP

9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
CONTAINS
  SUBROUTINE i_simple_calc_init()
    USE i_simple_vars, ONLY: cal_num
    IMPLICIT NONE
    SELECT CASE (cal_num)
    CASE (0) !velocity
      CALL i_simple_vel_init()
    CASE (1) ! spin
      ALLOCATE (O_psi(npwx*npol, nbnd))
      ALLOCATE (O_mat(nbnd))
      CALL i_simple_spin_init()
    CASE (2) ! OAM
      CALL i_simple_oam_init()
    CASE (3) ! rxp
      CALL i_simple_oam_init()
    CASE (4) ! rHr
      CALL i_simple_oam_init()
    CASE (5) ! SLI
      CALL i_simple_sli_init()
    END SELECT
  END SUBROUTINE i_simple_calc_init
! ================================================== !
  SUBROUTINE i_simple_calc_body()
    USE kinds, ONLY: DP
    USE i_simple_vars, ONLY: cal_num
    IMPLICIT NONE
    SELECT CASE (cal_num)
    CASE (0) !velocity
      CALL i_simple_vel_body()
    CASE (1) ! spin
      CALL i_simple_spin_body(O_psi, O_mat)
    CASE (2) ! OAM
      CALL i_simple_oam_body()
    CASE (3) ! rxp
      CALL i_simple_rxp_body()
    CASE (4) !rHr
      CALL i_simple_rHr_body()
    CASE (5) ! SLI
      CALL i_simple_SLI_body()
    END SELECT
  END SUBROUTINE i_simple_calc_body
! ================================================== !
  SUBROUTINE i_simple_calc_fin()
    USE i_simple_vars, ONLY: cal_num
    IMPLICIT NONE
    SELECT CASE (cal_num)
    CASE (0) !velocity
      CALL i_simple_vel_fin()
    CASE (1) ! spin
      CALL i_simple_spin_fin()
    CASE (2) ! OAM
      CALL i_simple_oam_fin()
    CASE (3) ! rxp
      CALL i_simple_oam_fin()
    CASE (4) ! rHr
      CALL i_simple_oam_fin()
    CASE (5) ! SLI
      CALL i_simple_sli_fin()
    END SELECT
  END SUBROUTINE i_simple_calc_fin
END PROGRAM i_simple
